//! Exact, path-independent normal form of an algebraic connection.
//!
//! [`AlgebraicKinematicSystem::pullback`] converts every matrix entry to a
//! rational function, extracts its source domain and substitutes the path, for
//! every path anew. The conversion and the domain do not depend on the path.
//! [`ExactConnection`] performs them once per system: each entry is expanded in
//! epsilon and written as a sum of terms
//!
//! ```text
//! i^p * (product of distinct registered roots)
//!     * sum_v dx_v c_v N_v(x) prod_a F_a(x)^(d_va) / prod_a F_a(x)^(n_a)
//! ```
//!
//! with rational constants `c_v`, primitive integer polynomials `N_v` in the
//! variables, and the distinct irreducible polynomials `F_a` that occur in the
//! denominators and radicands of the whole system. Products of registered roots
//! are reduced with `r^2 = R`, and a denominator that is a sum of different root
//! monomials is inverted in the quotient ring, as by the general route.
//!
//! The restriction of this form to a straight segment is exact integer
//! arithmetic on polynomials in one variable, see [`super::segment`]. The form
//! is written to bytes and read back by [`super::stored`].
use super::{
    AlgebraicKinematicSystem, NormalizedRootEntry, SquareRoot, decoded, normalized_root_entry,
    rational, registered_domain_conditions,
};
use crate::family::{encode_complex, imaginary_parameter, scalar_symbols};
use crate::{Error, Result, RunContext};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::ops::Range;
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};
use symbolica::prelude::*;

type Poly = MultivariatePolynomial<IntegerRing, u16>;
type Fraction = RationalPolynomial<IntegerRing, u16>;

/// A polynomial in the variables of a connection with integer coefficients.
/// Its terms are ordered by total degree and then by their exponents.
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
struct IntegerPolynomial {
    variables: usize,
    exponents: Vec<u16>,
    coefficients: Vec<Integer>,
}

impl IntegerPolynomial {
    /// The terms of a polynomial in exactly the variables of the connection.
    fn new(poly: &Poly) -> Self {
        let variables = poly.nvars();
        let mut terms = poly
            .into_iter()
            .map(|term| (term.exponents.to_vec(), term.coefficient.clone()))
            .collect::<Vec<_>>();
        terms.sort_by(|(a, _), (b, _)| {
            (total_degree(a), a.as_slice()).cmp(&(total_degree(b), b.as_slice()))
        });
        let mut exponents = Vec::with_capacity(terms.len() * variables);
        let mut coefficients = Vec::with_capacity(terms.len());
        for (exponent, coefficient) in terms {
            exponents.extend_from_slice(&exponent);
            coefficients.push(coefficient);
        }
        Self {
            variables,
            exponents,
            coefficients,
        }
    }

    /// `content * primitive` with a positive coefficient of the last term of
    /// the primitive part; the content of zero is zero.
    fn primitive(poly: &Poly) -> (Integer, Self) {
        let mut result = Self::new(poly);
        let mut content = result
            .coefficients
            .iter()
            .fold(Integer::zero(), |gcd, c| gcd.gcd(c));
        if content.is_zero() {
            return (content, result);
        }
        if result.coefficients.last().is_some_and(Integer::is_negative) {
            content = -content;
        }
        if !content.is_one() {
            for coefficient in &mut result.coefficients {
                *coefficient = &*coefficient / &content;
            }
        }
        (content, result)
    }

    /// Total degree; zero for a constant.
    fn degree(&self) -> usize {
        self.terms().last().map_or(0, |(e, _)| total_degree(e))
    }

    fn len(&self) -> usize {
        self.coefficients.len()
    }

    /// The exponents and the coefficient of every term.
    fn terms(&self) -> impl DoubleEndedIterator<Item = (&[u16], &Integer)> {
        // One row of exponents per term, also for a system of no variable.
        (0..self.coefficients.len()).map(move |index| {
            (
                &self.exponents[index * self.variables..(index + 1) * self.variables],
                &self.coefficients[index],
            )
        })
    }
}

fn total_degree(exponents: &[u16]) -> usize {
    exponents.iter().map(|&e| usize::from(e)).sum()
}

/// A polynomial whose monomials are entries of a [`MonomialTable`], by
/// ascending total degree.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub(crate) struct Polynomial {
    #[serde(with = "super::stored::integer_terms")]
    pub(crate) terms: Vec<(u32, Integer)>,
    pub(crate) degree: usize,
}

/// Every monomial of the stored polynomials, by ascending total degree.
#[derive(Debug, Serialize, Deserialize)]
pub(crate) struct MonomialTable {
    /// Of every monomial but the first, which is one: a monomial of one degree
    /// less and the variable that multiplies it.
    pub(crate) products: Vec<(u32, u16)>,
    /// Total degree of every monomial.
    pub(crate) degrees: Vec<u16>,
}

impl MonomialTable {
    /// The monomials of `polynomials` with their divisors, and their indices.
    fn new<'a>(
        variables: usize,
        polynomials: impl Iterator<Item = &'a IntegerPolynomial>,
    ) -> Result<(Self, HashMap<Vec<u16>, u32>)> {
        let mut monomials = BTreeSet::from([(0_usize, vec![0_u16; variables])]);
        for polynomial in polynomials {
            for (exponents, _) in polynomial.terms() {
                let mut exponents = exponents.to_vec();
                // Every monomial divided by its first variable, and so on.
                while monomials.insert((total_degree(&exponents), exponents.clone())) {
                    let Some(first) = exponents.iter().position(|&e| e != 0) else {
                        break;
                    };
                    exponents[first] -= 1;
                }
            }
        }
        let index = monomials
            .iter()
            .enumerate()
            .map(|(index, (_, exponents))| (exponents.clone(), index as u32))
            .collect::<HashMap<_, _>>();
        let mut products = Vec::with_capacity(monomials.len());
        let mut degrees = Vec::with_capacity(monomials.len());
        for (degree, mut exponents) in monomials {
            degrees.push(
                u16::try_from(degree)
                    .map_err(|_| Error::Limit("polynomial degree exceeds 65535".into()))?,
            );
            let Some(first) = exponents.iter().position(|&e| e != 0) else {
                continue;
            };
            exponents[first] -= 1;
            products.push((index[&exponents], first as u16));
        }
        Ok((Self { products, degrees }, index))
    }
}

impl Polynomial {
    fn new(polynomial: &IntegerPolynomial, index: &HashMap<Vec<u16>, u32>) -> Self {
        Self {
            terms: polynomial
                .terms()
                .map(|(exponents, coefficient)| (index[exponents], coefficient.clone()))
                .collect(),
            degree: polynomial.degree(),
        }
    }
}

/// One registered root with its exact radicand.
#[derive(Clone, Debug)]
pub(crate) struct ExactRoot {
    pub(crate) symbol: Symbol,
    pub(crate) radicand: Radicand<Polynomial>,
}

/// A radicand, exactly.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub(crate) enum Radicand<P> {
    /// `constant * prod factor^power` with real coefficients.
    Real {
        #[serde(with = "super::stored::rational")]
        constant: Rational,
        factors: Vec<(usize, i32)>,
    },
    /// `constant * (real + i imaginary) / prod factor^power` with a nonzero
    /// imaginary part.
    Complex {
        #[serde(with = "super::stored::rational")]
        constant: Rational,
        real: P,
        imaginary: P,
        denominator: Vec<(usize, u32)>,
    },
}

/// A constant and the powers of factors, by their indices.
type Factorization = (Integer, Vec<(usize, u32)>);

/// One contribution `dx_variable * multiplier * numerator * prod
/// factor^complement` to the numerator of a [`Term`].
#[derive(Clone, Debug, Serialize, Deserialize)]
pub(crate) struct Part {
    pub(crate) variable: usize,
    #[serde(with = "super::stored::integer")]
    pub(crate) multiplier: Integer,
    /// Index into [`ExactConnection::numerators`].
    pub(crate) numerator: usize,
    pub(crate) complement: Vec<(usize, u32)>,
    /// Total degree of the numerator and the complement.
    pub(crate) degree: usize,
}

/// One term `i^imaginary * constant * monomial * sum parts / prod
/// factor^denominator` of a matrix entry.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub(crate) struct Term {
    #[serde(with = "super::stored::rational")]
    pub(crate) constant: Rational,
    /// Index into [`ExactConnection::monomials`].
    pub(crate) monomial: usize,
    pub(crate) imaginary: bool,
    pub(crate) denominator: Vec<(usize, u32)>,
    pub(crate) parts: Vec<Part>,
}

/// One nonzero position of the epsilon coefficients of the connection.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub(crate) struct Position {
    pub(crate) row: usize,
    pub(crate) order: usize,
    pub(crate) column: usize,
    /// Index range into [`ExactConnection::terms`].
    pub(crate) terms: Range<usize>,
}

/// An irreducible polynomial whose zeros are singular points of the
/// connection on some sheet: `real + i imaginary`.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub(crate) struct SingularPolynomial {
    pub(crate) real: Polynomial,
    pub(crate) imaginary: Polynomial,
    /// The lowest epsilon order that has it; zero for the retained domain.
    pub(crate) order: usize,
}

/// Exact, path-independent data of one algebraic connection through a given
/// number of epsilon orders.
#[derive(Debug)]
pub(crate) struct ExactConnection {
    pub(crate) variables: Vec<Symbol>,
    pub(crate) roots: Vec<ExactRoot>,
    pub(crate) dimension: usize,
    /// Number of epsilon orders `A_0, ..., A_(orders - 1)` that are kept.
    pub(crate) orders: usize,
    /// The monomials of all polynomials below.
    pub(crate) table: MonomialTable,
    /// Distinct irreducible primitive real polynomials. Their order does not
    /// depend on the number of epsilon orders.
    pub(crate) factors: Vec<Polynomial>,
    /// The lowest epsilon order that needs each of them; zero for those of the
    /// retained domain and of the radicands.
    pub(crate) factor_orders: Vec<usize>,
    /// Distinct primitive numerators.
    pub(crate) numerators: Vec<Polynomial>,
    /// Products of distinct registered roots; entry 0 is the empty product.
    pub(crate) monomials: Vec<Vec<usize>>,
    /// Ordered by row, epsilon order and column.
    pub(crate) positions: Vec<Position>,
    pub(crate) terms: Vec<Term>,
    /// Distinct irreducible polynomials whose zeros contain every singular
    /// point of the connection and every branch point of a registered root.
    pub(crate) singular: Vec<SingularPolynomial>,
}

/// Apply `f` to every item on up to `workers` threads. The results keep the
/// order of the items; the first error by position is returned.
fn parallel<T: Sync, R: Send>(
    workers: usize,
    items: &[T],
    context: &RunContext,
    f: impl Fn(&T) -> Result<R> + Sync,
) -> Result<Vec<R>> {
    let workers = workers.clamp(1, items.len().max(1));
    if workers == 1 {
        return items
            .iter()
            .map(|item| {
                context.cancellation.check()?;
                f(item)
            })
            .collect();
    }
    const CHUNK: usize = 32;
    let next = AtomicUsize::new(0);
    let mut results = std::thread::scope(|scope| {
        let threads = (0..workers)
            .map(|_| {
                scope.spawn(|| {
                    let mut done = Vec::new();
                    loop {
                        let start = next.fetch_add(CHUNK, Ordering::Relaxed);
                        if start >= items.len() {
                            return done;
                        }
                        let end = (start + CHUNK).min(items.len());
                        for (offset, item) in items[start..end].iter().enumerate() {
                            let result = context.cancellation.check().and_then(|()| f(item));
                            let failed = result.is_err();
                            done.push((start + offset, result));
                            if failed {
                                // Let the other threads finish their chunks.
                                next.fetch_max(items.len(), Ordering::Relaxed);
                                return done;
                            }
                        }
                    }
                })
            })
            .collect::<Vec<_>>();
        threads
            .into_iter()
            .flat_map(|thread| thread.join().expect("exact connection worker panicked"))
            .collect::<Vec<_>>()
    });
    results.sort_by_key(|(index, _)| *index);
    let mut output = Vec::with_capacity(items.len());
    for (_, result) in results {
        output.push(result?);
    }
    Ok(output)
}

/// The coefficients of the powers of `epsilon` of an expression that is
/// polynomial in it, without expanding anything that is free of it. `None`
/// when epsilon occurs in another way.
pub(crate) fn epsilon_coefficients(
    value: AtomView<'_>,
    epsilon: Symbol,
) -> Option<BTreeMap<u32, Atom>> {
    if !value.contains_symbol(epsilon) {
        return Some(BTreeMap::from([(0, value.to_owned())]));
    }
    let product = |a: &BTreeMap<u32, Atom>, b: &BTreeMap<u32, Atom>| {
        let mut result = BTreeMap::<u32, Atom>::new();
        for (i, x) in a {
            for (j, y) in b {
                *result.entry(u32::checked_add(*i, *j)?).or_default() += x * y;
            }
        }
        Some(result)
    };
    match value {
        AtomView::Var(_) => Some(BTreeMap::from([(1, Atom::one())])),
        AtomView::Add(sum) => {
            let mut result = BTreeMap::<u32, Atom>::new();
            for term in sum.iter() {
                for (power, coefficient) in epsilon_coefficients(term, epsilon)? {
                    *result.entry(power).or_default() += coefficient;
                }
            }
            Some(result)
        }
        AtomView::Mul(factors) => {
            let mut result = BTreeMap::from([(0, Atom::one())]);
            for factor in factors.iter() {
                result = product(&result, &epsilon_coefficients(factor, epsilon)?)?;
            }
            Some(result)
        }
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            let exponent = u32::try_from(Integer::try_from(exponent).ok()?).ok()?;
            if let AtomView::Var(_) = base {
                return Some(BTreeMap::from([(exponent, Atom::one())]));
            }
            if exponent > 64 {
                return None;
            }
            let base = epsilon_coefficients(base, epsilon)?;
            let mut result = BTreeMap::from([(0, Atom::one())]);
            for _ in 0..exponent {
                result = product(&result, &base)?;
            }
            Some(result)
        }
        _ => None,
    }
}

/// The largest exponent of a power in an entry or a radicand. Polynomials represent
/// degrees up to 65535, and the conversion of a product of larger powers may exceed them.
const LARGEST_EXPONENT: i64 = 16383;

fn degree_limit() -> Error {
    Error::Limit("polynomial degrees of an algebraic connection beyond 65535".into())
}

/// Refuse powers beyond [`LARGEST_EXPONENT`].
fn check_exponents(value: AtomView<'_>) -> Result<()> {
    match value {
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            // The conversion refuses exponents that are not integers.
            if Integer::try_from(exponent).is_ok_and(|n| n.abs() > LARGEST_EXPONENT) {
                return Err(degree_limit());
            }
            check_exponents(base)
        }
        AtomView::Mul(factors) => factors.iter().try_for_each(check_exponents),
        AtomView::Add(terms) => terms.iter().try_for_each(check_exponents),
        _ => Ok(()),
    }
}

/// The product of two polynomials, if its degrees can be represented.
fn product(a: &Poly, b: &Poly) -> Result<Poly> {
    let represented = |variable| a.degree(variable).checked_add(b.degree(variable));
    if (0..a.nvars()).all(|variable| represented(variable).is_some()) {
        Ok(a * b)
    } else {
        Err(degree_limit())
    }
}

/// One raw matrix entry.
struct Source<'a> {
    variable: usize,
    row: usize,
    column: usize,
    value: &'a Atom,
}

/// `(real + i imaginary) / denominator * prod root^power` of one epsilon
/// coefficient of one raw entry.
struct Group {
    order: usize,
    roots: Vec<(usize, i32)>,
    real: Poly,
    imaginary: Poly,
    /// Real and nonzero.
    denominator: Poly,
}

/// The symbols and the variable maps of the exact conversions.
struct Conversion<'a> {
    epsilon: Symbol,
    roots: &'a [SquareRoot],
    /// Number of variables; the conversions map the variables first, then the
    /// imaginary unit, the roots and epsilon.
    variables: usize,
    physical: Arc<Vec<PolyVariable>>,
    complete: Arc<Vec<PolyVariable>>,
    with_epsilon: Arc<Vec<PolyVariable>>,
    /// Symbols of the matrix entries: variables, imaginary unit and roots.
    allowed: BTreeSet<Atom>,
    allowed_with_epsilon: BTreeSet<Atom>,
}

impl<'a> Conversion<'a> {
    fn new(epsilon: Symbol, variables: &[Symbol], roots: &'a [SquareRoot]) -> Self {
        let symbols = variables
            .iter()
            .copied()
            .chain([imaginary_parameter()])
            .chain(roots.iter().map(|root| root.symbol))
            .collect::<Vec<_>>();
        let map = |symbols: &[Symbol]| {
            Arc::new(
                symbols
                    .iter()
                    .map(|&symbol| PolyVariable::Symbol(symbol))
                    .collect::<Vec<_>>(),
            )
        };
        let with_epsilon = symbols.iter().copied().chain([epsilon]).collect::<Vec<_>>();
        Self {
            epsilon,
            roots,
            variables: variables.len(),
            physical: map(variables),
            complete: map(&symbols),
            with_epsilon: map(&with_epsilon),
            allowed: symbols.iter().map(|&s| Atom::var(s)).collect(),
            allowed_with_epsilon: with_epsilon.iter().map(|&s| Atom::var(s)).collect(),
        }
    }

    fn fraction(
        &self,
        value: &Atom,
        allowed: &BTreeSet<Atom>,
        map: &Arc<Vec<PolyVariable>>,
    ) -> Result<Fraction> {
        check_exponents(value.as_view())?;
        let mut symbols = BTreeSet::new();
        scalar_symbols(value.as_view(), &mut symbols)?;
        if !symbols.is_subset(allowed) {
            return Err(Error::Unsupported(
                "algebraic coefficients contain undeclared symbols".into(),
            ));
        }
        let fraction: Fraction = encode_complex(value)
            .try_to_rational_polynomial(&Q, &Z, map.clone())
            .map_err(|e| {
                Error::Unsupported(format!(
                    "rational functions of the declared root generators are required: {e}"
                ))
            })?;
        if fraction.numerator.nvars() != map.len() {
            return Err(Error::Unsupported(
                "nonrational powers require an explicitly registered supported root".into(),
            ));
        }
        Ok(fraction)
    }

    /// The epsilon coefficients of one entry below `orders`, as rational
    /// functions of the variables, the imaginary unit and the roots.
    fn expansion(&self, value: &Atom, orders: usize) -> Result<Vec<(usize, Fraction)>> {
        if let Some(coefficients) = epsilon_coefficients(value.as_view(), self.epsilon) {
            let mut result = Vec::with_capacity(coefficients.len());
            for (power, coefficient) in coefficients {
                // Orders that are not kept are converted too: they belong to
                // the declared input.
                let fraction = self.fraction(&coefficient, &self.allowed, &self.complete)?;
                if (power as usize) < orders && !fraction.numerator.is_zero() {
                    result.push((power as usize, fraction));
                }
            }
            return Ok(result);
        }
        // Rational dependence on epsilon: the quotient of two polynomials in
        // epsilon, expanded exactly.
        let fraction = self.fraction(value, &self.allowed_with_epsilon, &self.with_epsilon)?;
        // Every order has one power of the denominator more, and sums take two of them.
        let kept = self.complete.len();
        let degree = |poly: &Poly| (0..kept).map(|v| poly.degree(v)).max().unwrap_or(0);
        let [over, under] = [&fraction.numerator, &fraction.denominator].map(degree);
        if usize::from(over) + 2 * orders * usize::from(under) > usize::from(u16::MAX) {
            return Err(degree_limit());
        }
        let numerator = self.epsilon_powers(&fraction.numerator);
        let denominator = self.epsilon_powers(&fraction.denominator);
        let field = RationalPolynomialField::<IntegerRing, u16>::new(Z);
        let zero = || Fraction::new(&Z, self.complete.clone());
        let Some(leading) = denominator.get(&0) else {
            return Err(Error::Unsupported(
                "matrix has an epsilon pole; supply an epsilon-regular basis".into(),
            ));
        };
        let mut coefficients = Vec::<Fraction>::with_capacity(orders);
        for k in 0..orders {
            let mut value = numerator.get(&k).cloned().unwrap_or_else(zero);
            for j in 1..=k {
                if let Some(d) = denominator.get(&j)
                    && !coefficients[k - j].is_zero()
                {
                    value = field.sub(&value, &field.mul(d, &coefficients[k - j]));
                }
            }
            coefficients.push(if value.is_zero() {
                value
            } else {
                field.div(&value, leading)
            });
        }
        Ok(coefficients
            .into_iter()
            .enumerate()
            .filter(|(_, c)| !c.numerator.is_zero())
            .collect())
    }

    /// The coefficients of the powers of epsilon, the last variable.
    fn epsilon_powers(&self, poly: &Poly) -> BTreeMap<usize, Fraction> {
        let mut powers = BTreeMap::<usize, BTreeMap<Vec<u16>, Integer>>::new();
        for term in poly {
            let (epsilon, exponents) = term.exponents.split_last().expect("epsilon is a variable");
            powers
                .entry(usize::from(*epsilon))
                .or_default()
                .insert(exponents.to_vec(), term.coefficient.clone());
        }
        powers
            .into_iter()
            .map(|(power, terms)| (power, polynomial(&self.complete, terms).into()))
            .collect()
    }

    /// Real and imaginary parts of the terms of a polynomial in the variables,
    /// the imaginary unit and the roots, separated by their root exponents.
    fn separated(&self, poly: &Poly) -> BTreeMap<Vec<u16>, (Poly, Poly)> {
        let mut groups = BTreeMap::<Vec<u16>, [BTreeMap<Vec<u16>, Integer>; 2]>::new();
        for term in poly {
            let (physical, rest) = term.exponents.split_at(self.variables);
            let (unit, roots) = rest
                .split_first()
                .expect("the imaginary unit is a variable");
            let parts = groups.entry(roots.to_vec()).or_default();
            let target = parts[usize::from(unit % 2)]
                .entry(physical.to_vec())
                .or_insert_with(Integer::zero);
            // i^2 = -1
            if unit % 4 >= 2 {
                *target = &*target - term.coefficient;
            } else {
                *target = &*target + term.coefficient;
            }
        }
        groups
            .into_iter()
            .map(|(roots, parts)| {
                let [real, imaginary] = parts.map(|terms| polynomial(&self.physical, terms));
                (roots, (real, imaginary))
            })
            .collect()
    }

    /// Split one coefficient by its root monomials, with a real root-free
    /// denominator.
    fn groups(&self, order: usize, fraction: &Fraction) -> Result<Vec<Group>> {
        let denominator = self.separated(&fraction.denominator);
        if denominator.len() == 1 {
            let (denominator_roots, (real, imaginary)) =
                denominator.into_iter().next().expect("one group");
            return self.divided(
                order,
                &fraction.numerator,
                &denominator_roots,
                real,
                imaginary,
            );
        }
        // A denominator with different root monomials: invert it in the
        // quotient ring, which gives root-free denominators.
        let NormalizedRootEntry { terms, .. } =
            normalized_root_entry(&fraction.to_expression(), self.roots, &self.allowed)?;
        let mut result = Vec::new();
        for (roots, coefficient) in terms {
            let fraction = self.fraction(&coefficient, &self.allowed, &self.complete)?;
            for mut group in self.groups(order, &fraction)? {
                for &root in &roots {
                    match group.roots.iter_mut().find(|(index, _)| *index == root) {
                        Some((_, power)) => *power += 1,
                        None => group.roots.push((root, 1)),
                    }
                }
                group.roots.sort_unstable();
                group.roots.retain(|(_, power)| *power != 0);
                result.push(group);
            }
        }
        Ok(result)
    }

    /// `numerator / ((real + i imaginary) * prod root^denominator_roots)`.
    fn divided(
        &self,
        order: usize,
        numerator: &Poly,
        denominator_roots: &[u16],
        real: Poly,
        imaginary: Poly,
    ) -> Result<Vec<Group>> {
        let complex = !imaginary.is_zero();
        // A complex denominator is made real by its conjugate.
        let denominator = if complex {
            &product(&real, &real)? + &product(&imaginary, &imaginary)?
        } else {
            real.clone()
        };
        if denominator.is_zero() {
            return Err(Error::InvalidInput(
                "a matrix entry has a vanishing denominator".into(),
            ));
        }
        let mut result = Vec::new();
        for (roots, (a, b)) in self.separated(numerator) {
            let (a, b) = if complex {
                (
                    &product(&a, &real)? + &product(&b, &imaginary)?,
                    &product(&b, &real)? - &product(&a, &imaginary)?,
                )
            } else {
                (a, b)
            };
            if a.is_zero() && b.is_zero() {
                continue;
            }
            result.push(Group {
                order,
                roots: roots
                    .iter()
                    .zip(denominator_roots)
                    .enumerate()
                    .map(|(index, (&n, &d))| (index, i32::from(n) - i32::from(d)))
                    .filter(|(_, power)| *power != 0)
                    .collect(),
                real: a,
                imaginary: b,
                denominator: denominator.clone(),
            });
        }
        Ok(result)
    }
}

/// The polynomial with the given terms; vanishing coefficients are dropped.
fn polynomial(variables: &Arc<Vec<PolyVariable>>, terms: BTreeMap<Vec<u16>, Integer>) -> Poly {
    let mut result = Poly::new(&Z, Some(terms.len()), variables.clone());
    for (exponents, coefficient) in terms {
        result.append_monomial(coefficient, &exponents);
    }
    result
}

/// The distinct irreducible factors met so far, with their division order.
struct Factors {
    polynomials: Vec<Poly>,
    index: HashMap<Poly, usize>,
}

impl Factors {
    /// The index of a nonconstant irreducible polynomial and its sign and
    /// content relative to the stored primitive one.
    fn insert(&mut self, factor: &Poly) -> (usize, Integer) {
        let (content, _) = IntegerPolynomial::primitive(factor);
        let primitive = if content.is_one() {
            factor.clone()
        } else {
            factor.clone().div_coeff(&content)
        };
        let index = match self.index.get(&primitive) {
            Some(&index) => index,
            None => {
                self.polynomials.push(primitive.clone());
                self.index.insert(primitive, self.polynomials.len() - 1);
                self.polynomials.len() - 1
            }
        };
        (index, content)
    }

    /// The powers of the known factors in a nonzero polynomial and what
    /// remains after exact division by them.
    fn division(&self, poly: &Poly) -> (Poly, BTreeMap<usize, u32>) {
        let mut rest = poly.clone();
        let mut powers = BTreeMap::<usize, u32>::new();
        for (index, factor) in self.polynomials.iter().enumerate() {
            if rest.is_constant() {
                break;
            }
            while divides_by_degree(factor, &rest) {
                let Some(quotient) = rest.try_div(factor) else {
                    break;
                };
                rest = quotient;
                *powers.entry(index).or_default() += 1;
            }
        }
        (rest, powers)
    }

    /// `constant * prod factor^power` of a polynomial all of whose factors
    /// are known.
    fn divided(&self, poly: &Poly) -> Result<Option<Factorization>> {
        let (rest, powers) = self.division(poly);
        if !rest.is_constant() {
            return Ok(None);
        }
        self.reconstructed(poly, rest.get_constant(), powers)
            .map(Some)
    }

    /// `constant * prod factor^power` of a nonzero polynomial: exact division
    /// by the known factors first, a factorization of what remains.
    fn factorization(&mut self, poly: &Poly) -> Result<Factorization> {
        let (rest, mut powers) = self.division(poly);
        let mut constant = Integer::one();
        if rest.is_constant() {
            constant = rest.get_constant();
        } else {
            for (factor, power) in rest.factor() {
                if factor.is_constant() {
                    constant = &constant * &factor.get_constant().pow(power as u64);
                    continue;
                }
                let (index, content) = self.insert(&factor);
                constant = &constant * &content.pow(power as u64);
                *powers.entry(index).or_default() += power as u32;
            }
        }
        self.reconstructed(poly, constant, powers)
    }

    /// The factorization, after checking that its exact product is `poly`.
    fn reconstructed(
        &self,
        poly: &Poly,
        constant: Integer,
        powers: BTreeMap<usize, u32>,
    ) -> Result<Factorization> {
        let mut product = poly.constant(constant.clone());
        for (&index, &power) in &powers {
            product = &product * &self.polynomials[index].pow(power as usize);
        }
        if product != *poly {
            return Err(Error::Numerical(
                "exact denominator factor reconstruction failed".into(),
            ));
        }
        Ok((constant, powers.into_iter().collect()))
    }
}

/// Whether the degrees of `factor` allow it to divide `poly`.
fn divides_by_degree(factor: &Poly, poly: &Poly) -> bool {
    (0..poly.nvars()).all(|variable| factor.degree(variable) <= poly.degree(variable))
}

/// Whether an exact connection can hold that many epsilon orders.
pub(crate) fn check_orders(orders: usize) -> Result<()> {
    if (1..=1024).contains(&orders) {
        Ok(())
    } else {
        Err(Error::Limit(
            "an exact connection holds 1 to 1024 epsilon orders".into(),
        ))
    }
}

impl ExactConnection {
    /// Extract the exact data of `system` through `orders` epsilon orders,
    /// `A_0, ..., A_(orders - 1)`. The conversions of the entries run on up to
    /// `workers` threads.
    ///
    /// Symbolica's exact algebra runs on every thread: more than one worker
    /// requires a Symbolica licence.
    pub(crate) fn new(
        system: &AlgebraicKinematicSystem,
        orders: usize,
        workers: usize,
        context: &RunContext,
    ) -> Result<Self> {
        let _stage = crate::stage_timing::stage(crate::stage_timing::Stage::ExactPreparation);
        check_orders(orders)?;
        for root in &system.roots {
            check_exponents(root.radicand.as_view())?;
        }
        system.validate_structure()?;
        let variables = system.derivatives.keys().copied().collect::<Vec<_>>();
        let dimension = system.derivatives.values().next().map_or(0, Vec::len);
        let conversion = Conversion::new(system.epsilon, &variables, &system.roots);
        let sources = system
            .derivatives
            .values()
            .enumerate()
            .flat_map(|(variable, matrix)| {
                matrix.iter().enumerate().flat_map(move |(row, values)| {
                    values
                        .iter()
                        .enumerate()
                        .filter(|(_, value)| !value.is_zero())
                        .map(move |(column, value)| Source {
                            variable,
                            row,
                            column,
                            value,
                        })
                })
            })
            .collect::<Vec<_>>();
        let groups = parallel(workers, &sources, context, |source| {
            let mut groups = Vec::new();
            for (order, fraction) in conversion.expansion(source.value, orders)? {
                groups.extend(conversion.groups(order, &fraction)?);
            }
            Ok(groups)
        })?;
        context.cancellation.check()?;

        // The exact source domain, as the general route retains it, gives the
        // singular polynomials; their irreducible factors are the candidates
        // for the denominators of the entries.
        let mut factors = Factors {
            polynomials: Vec::new(),
            index: HashMap::new(),
        };
        let mut singular = BTreeMap::new();
        let values = sources
            .iter()
            .map(|source| source.value.clone())
            .collect::<Vec<_>>();
        conversion.domain(&values, &variables, &mut factors, &mut singular)?;
        let roots = system
            .roots
            .iter()
            .map(|root| conversion.root(root, &mut factors))
            .collect::<Result<Vec<_>>>()?;
        // What the domain and the radicands contain belongs to the system; other
        // factors belong to the epsilon orders that have them.
        let known = factors.polynomials.len();
        let mut factor_orders = vec![0; known];
        context.cancellation.check()?;

        // The factorization of every distinct denominator: exact division by
        // the known factors on several threads, and a factorization, one
        // after another, of those that contain others.
        let mut distinct = Vec::<&Poly>::new();
        let mut denominator_index = HashMap::<&Poly, usize>::new();
        for group in groups.iter().flatten() {
            denominator_index
                .entry(&group.denominator)
                .or_insert_with(|| {
                    distinct.push(&group.denominator);
                    distinct.len() - 1
                });
        }
        let divided = parallel(workers, &distinct, context, |poly| factors.divided(poly))?;
        let mut factorizations = Vec::with_capacity(distinct.len());
        for (poly, factorization) in distinct.iter().zip(divided) {
            factorizations.push(match factorization {
                Some(factorization) => factorization,
                None => {
                    context.cancellation.check()?;
                    factors.factorization(poly)?
                }
            });
        }

        // The terms of every position.
        type Key = (usize, usize, usize, Vec<usize>, bool);
        struct Piece {
            variable: usize,
            constant: Rational,
            numerator: usize,
            /// Net powers of the factors, positive in the denominator.
            powers: BTreeMap<usize, i32>,
        }
        let mut numerators = Vec::<IntegerPolynomial>::new();
        let mut numerator_index = HashMap::<IntegerPolynomial, usize>::new();
        let mut collected = BTreeMap::<Key, Vec<Piece>>::new();
        for (source, groups) in sources.iter().zip(&groups) {
            context.cancellation.check()?;
            for group in groups {
                let (content, denominator) = &factorizations[denominator_index[&group.denominator]];
                let mut powers = denominator
                    .iter()
                    .map(|&(factor, power)| (factor, power as i32))
                    .collect::<BTreeMap<_, _>>();
                let mut constant = Rational::from((Integer::one(), content.clone()));
                let mut real = group.real.clone();
                let mut imaginary = group.imaginary.clone();
                let mut monomial = Vec::new();
                for &(root, power) in &group.roots {
                    if power.rem_euclid(2) == 1 {
                        monomial.push(root);
                    }
                    conversion.reduce(
                        &roots[root],
                        power.div_euclid(2),
                        &mut constant,
                        &mut powers,
                        &mut real,
                        &mut imaginary,
                        &mut factors,
                    )?;
                }
                factor_orders.resize(factors.polynomials.len(), usize::MAX);
                for (factor, _) in denominator {
                    factor_orders[*factor] = factor_orders[*factor].min(group.order);
                }
                for &factor in powers.keys() {
                    factor_orders[factor] = factor_orders[factor].min(group.order);
                }
                for (poly, is_imaginary) in [(&real, false), (&imaginary, true)] {
                    if poly.is_zero() {
                        continue;
                    }
                    let (content, primitive) = IntegerPolynomial::primitive(poly);
                    let numerator = match numerator_index.get(&primitive) {
                        Some(&index) => index,
                        None => {
                            numerators.push(primitive.clone());
                            numerator_index.insert(primitive, numerators.len() - 1);
                            numerators.len() - 1
                        }
                    };
                    collected
                        .entry((
                            source.row,
                            group.order,
                            source.column,
                            monomial.clone(),
                            is_imaginary,
                        ))
                        .or_default()
                        .push(Piece {
                            variable: source.variable,
                            constant: &constant * &Rational::from(content),
                            numerator,
                            powers: powers.clone(),
                        });
                }
            }
        }
        // The factors beyond the domain are met in an order that depends on the
        // epsilon orders that are kept: they are sorted.
        let polynomials = factors
            .polynomials
            .iter()
            .map(IntegerPolynomial::new)
            .collect::<Vec<_>>();
        factor_orders.resize(polynomials.len(), usize::MAX);
        let mut order = (0..polynomials.len()).collect::<Vec<_>>();
        order[known..].sort_by(|&a, &b| polynomials[a].cmp(&polynomials[b]));
        let mut place = vec![0; order.len()];
        for (new, &old) in order.iter().enumerate() {
            place[old] = new;
        }
        let factor_polynomials = order
            .iter()
            .map(|&old| polynomials[old].clone())
            .collect::<Vec<_>>();
        let factor_orders = order
            .iter()
            .map(|&old| factor_orders[old])
            .collect::<Vec<_>>();
        let factor_degrees = factor_polynomials
            .iter()
            .map(IntegerPolynomial::degree)
            .collect::<Vec<_>>();
        let mut monomials = vec![Vec::new()];
        let mut monomial_index = HashMap::from([(Vec::new(), 0_usize)]);
        let mut positions = Vec::<Position>::new();
        let mut terms = Vec::with_capacity(collected.len());
        for ((row, order, column, monomial, imaginary), mut pieces) in collected {
            for piece in &mut pieces {
                piece.powers = std::mem::take(&mut piece.powers)
                    .into_iter()
                    .map(|(factor, power)| (place[factor], power))
                    .collect();
            }
            let monomial = *monomial_index.entry(monomial.clone()).or_insert_with(|| {
                monomials.push(monomial);
                monomials.len() - 1
            });
            // The largest power of every factor over the parts of this term.
            let mut denominator = BTreeMap::<usize, i32>::new();
            for piece in &pieces {
                for (&factor, &power) in &piece.powers {
                    let largest = denominator.entry(factor).or_insert(0);
                    *largest = (*largest).max(power);
                }
            }
            // The parts' constants as integer multiples of one rational.
            let common = pieces.iter().fold(Integer::one(), |lcm, piece| {
                lcm.lcm(piece.constant.denominator_ref())
            });
            let multipliers = pieces
                .iter()
                .map(|piece| {
                    piece.constant.numerator_ref() * &(&common / piece.constant.denominator_ref())
                })
                .collect::<Vec<_>>();
            let content = multipliers
                .iter()
                .fold(Integer::zero(), |gcd, multiplier| gcd.gcd(multiplier));
            let parts = pieces
                .into_iter()
                .zip(multipliers)
                .map(|(piece, multiplier)| {
                    let complement = denominator
                        .iter()
                        .map(|(&factor, &power)| {
                            (
                                factor,
                                (power - piece.powers.get(&factor).copied().unwrap_or(0)) as u32,
                            )
                        })
                        .filter(|(_, power)| *power != 0)
                        .collect::<Vec<_>>();
                    Part {
                        variable: piece.variable,
                        multiplier: &multiplier / &content,
                        numerator: piece.numerator,
                        degree: numerators[piece.numerator].degree()
                            + complement
                                .iter()
                                .map(|&(factor, power)| factor_degrees[factor] * power as usize)
                                .sum::<usize>(),
                        complement,
                    }
                })
                .collect();
            let term = Term {
                constant: Rational::from((content, common)),
                monomial,
                imaginary,
                denominator: denominator
                    .into_iter()
                    .filter(|(_, power)| *power != 0)
                    .map(|(factor, power)| (factor, power as u32))
                    .collect(),
                parts,
            };
            match positions.last_mut() {
                Some(last) if last.row == row && last.order == order && last.column == column => {
                    last.terms.end += 1;
                }
                _ => positions.push(Position {
                    row,
                    order,
                    column,
                    terms: terms.len()..terms.len() + 1,
                }),
            }
            terms.push(term);
        }
        // Every factor of a denominator or a radicand is singular. They are
        // all contained in the retained domain; a factor that a conversion
        // introduced beyond it is excluded as well.
        let zero = IntegerPolynomial::new(&Poly::new(&Z, None, conversion.physical.clone()));
        for (polynomial, &order) in factor_polynomials.iter().zip(&factor_orders) {
            singular.insert((polynomial.clone(), zero.clone()), order);
        }
        let (table, index) = MonomialTable::new(
            variables.len(),
            factor_polynomials
                .iter()
                .chain(&numerators)
                .chain(singular.keys().flat_map(|(a, b)| [a, b]))
                .chain(roots.iter().flat_map(|radicand| match radicand {
                    Radicand::Real { .. } => Vec::new(),
                    Radicand::Complex {
                        real, imaginary, ..
                    } => vec![real, imaginary],
                })),
        )?;
        let indexed = |polynomial: &IntegerPolynomial| Polynomial::new(polynomial, &index);
        let roots = system
            .roots
            .iter()
            .zip(&roots)
            .map(|(root, radicand)| ExactRoot {
                symbol: root.symbol,
                radicand: match radicand {
                    // Their factors are known and keep their places.
                    Radicand::Real { constant, factors } => Radicand::Real {
                        constant: constant.clone(),
                        factors: factors.clone(),
                    },
                    Radicand::Complex {
                        constant,
                        real,
                        imaginary,
                        denominator,
                    } => Radicand::Complex {
                        constant: constant.clone(),
                        real: indexed(real),
                        imaginary: indexed(imaginary),
                        denominator: denominator.clone(),
                    },
                },
            })
            .collect();
        Ok(Self {
            factors: factor_polynomials.iter().map(indexed).collect(),
            factor_orders,
            numerators: numerators.iter().map(indexed).collect(),
            singular: singular
                .iter()
                .map(|((real, imaginary), &order)| SingularPolynomial {
                    real: indexed(real),
                    imaginary: indexed(imaginary),
                    order,
                })
                .collect(),
            variables,
            roots,
            dimension,
            orders,
            table,
            monomials,
            positions,
            terms,
        })
    }

    /// Number of terms of all distinct numerators.
    pub(crate) fn numerator_terms(&self) -> usize {
        self.numerators.iter().map(|p| p.terms.len()).sum()
    }
}

impl Conversion<'_> {
    /// The retained nonzero conditions of the system (see
    /// [`AlgebraicKinematicSystem::nonzero_conditions`]), with their leading
    /// epsilon coefficients as a pullback takes them, as irreducible
    /// polynomials.
    fn domain(
        &self,
        values: &[Atom],
        variables: &[Symbol],
        factors: &mut Factors,
        singular: &mut BTreeMap<(IntegerPolynomial, IntegerPolynomial), usize>,
    ) -> Result<()> {
        let physical = variables
            .iter()
            .copied()
            .chain([self.epsilon])
            .collect::<BTreeSet<_>>();
        for condition in registered_domain_conditions(values, self.roots, &physical)? {
            let fraction = rational(&condition, &self.allowed_with_epsilon)?;
            for part in [
                fraction.numerator.to_expression(),
                fraction.denominator.to_expression(),
            ] {
                let coefficient = crate::physical_conditions::epsilon_leading_coefficient(
                    &decoded(&part),
                    self.epsilon,
                )?;
                let coefficient = self.fraction(&coefficient, &self.allowed, &self.complete)?;
                for poly in [&coefficient.numerator, &coefficient.denominator] {
                    self.add_singular(poly, factors, singular)?;
                }
            }
        }
        Ok(())
    }

    /// Register the irreducible factors of a root-free polynomial.
    fn add_singular(
        &self,
        poly: &Poly,
        factors: &mut Factors,
        singular: &mut BTreeMap<(IntegerPolynomial, IntegerPolynomial), usize>,
    ) -> Result<()> {
        if poly.is_zero() {
            return Err(Error::InvalidInput(
                "algebraic domain contains an identically zero condition".into(),
            ));
        }
        for (factor, _) in poly.factor() {
            if factor.is_constant() {
                continue;
            }
            let mut separated = self.separated(&factor).into_iter();
            let (Some((roots, (real, imaginary))), None) = (separated.next(), separated.next())
            else {
                return Err(Error::InvalidInput(
                    "algebraic domain conditions must not contain root generators".into(),
                ));
            };
            if roots.iter().any(|&power| power != 0) {
                return Err(Error::InvalidInput(
                    "algebraic domain conditions must not contain root generators".into(),
                ));
            }
            match (real.is_zero(), imaginary.is_zero()) {
                (true, true) => {
                    return Err(Error::InvalidInput(
                        "algebraic domain contains an identically zero condition".into(),
                    ));
                }
                (false, true) | (true, false) => {
                    let poly = if real.is_zero() { &imaginary } else { &real };
                    // The imaginary unit is a variable of the factorization:
                    // its real part alone may factor further.
                    factors.factorization(poly)?;
                }
                (false, false) => {
                    if real.is_constant() && imaginary.is_constant() {
                        continue;
                    }
                    let polynomial = (
                        IntegerPolynomial::new(&real),
                        IntegerPolynomial::new(&imaginary),
                    );
                    singular.insert(polynomial, 0);
                }
            }
        }
        Ok(())
    }

    fn root(
        &self,
        root: &SquareRoot,
        factors: &mut Factors,
    ) -> Result<Radicand<IntegerPolynomial>> {
        let fraction = self.fraction(&root.radicand, &self.allowed, &self.complete)?;
        let mut groups = self.groups(0, &fraction)?.into_iter();
        let (Some(group), None) = (groups.next(), groups.next()) else {
            return Err(Error::InvalidInput(
                "a square-root radicand is identically zero or contains a registered root".into(),
            ));
        };
        if !group.roots.is_empty() {
            return Err(Error::InvalidInput(
                "a square-root radicand contains a registered root".into(),
            ));
        }
        let (content, denominator) = factors.factorization(&group.denominator)?;
        let constant = Rational::from((Integer::one(), content));
        Ok(if group.imaginary.is_zero() {
            let (content, numerator) = factors.factorization(&group.real)?;
            let mut powers = numerator
                .into_iter()
                .map(|(factor, power)| (factor, power as i32))
                .collect::<BTreeMap<_, _>>();
            for (factor, power) in denominator {
                *powers.entry(factor).or_default() -= power as i32;
            }
            powers.retain(|_, power| *power != 0);
            Radicand::Real {
                constant: &constant * &Rational::from(content),
                factors: powers.into_iter().collect(),
            }
        } else {
            Radicand::Complex {
                constant,
                real: IntegerPolynomial::new(&group.real),
                imaginary: IntegerPolynomial::new(&group.imaginary),
                denominator,
            }
        })
    }

    /// Multiply a coefficient by the integer power `radicand^power`, the even
    /// part of a power of a registered root.
    #[allow(clippy::too_many_arguments)]
    fn reduce(
        &self,
        radicand: &Radicand<IntegerPolynomial>,
        power: i32,
        constant: &mut Rational,
        powers: &mut BTreeMap<usize, i32>,
        real: &mut Poly,
        imaginary: &mut Poly,
        factors: &mut Factors,
    ) -> Result<()> {
        if power == 0 {
            return Ok(());
        }
        let count = u64::from(power.unsigned_abs());
        // Powers that denominators and numerators can have.
        let mut add = |factor: usize, change: i64| {
            let entry = powers.entry(factor).or_default();
            *entry = i32::try_from(i64::from(*entry) + change)
                .ok()
                .filter(|power| power.unsigned_abs() <= u32::from(u16::MAX))
                .ok_or_else(degree_limit)?;
            Ok::<_, Error>(())
        };
        match radicand {
            Radicand::Real {
                constant: c,
                factors: exponents,
            } => {
                let scale = c.pow(count);
                *constant = if power > 0 {
                    &*constant * &scale
                } else {
                    &*constant / &scale
                };
                for &(factor, exponent) in exponents {
                    add(factor, -i64::from(power) * i64::from(exponent))?;
                }
            }
            Radicand::Complex {
                constant: c,
                real: a,
                imaginary: b,
                denominator,
            } => {
                let scale = c.pow(count);
                *constant = if power > 0 {
                    &*constant * &scale
                } else {
                    &*constant / &scale
                };
                for &(factor, exponent) in denominator {
                    add(factor, i64::from(power) * i64::from(exponent))?;
                }
                let (a, b) = (self.physical_poly(a), self.physical_poly(b));
                // 1 / (a + i b) = (a - i b) / (a^2 + b^2)
                let b = if power > 0 {
                    b
                } else {
                    let norm = &product(&a, &a)? + &product(&b, &b)?;
                    let (content, norm) = factors.factorization(&norm)?;
                    *constant = &*constant / &Rational::from(content).pow(count);
                    for (factor, exponent) in norm {
                        add(factor, count as i64 * i64::from(exponent))?;
                    }
                    -b
                };
                for _ in 0..count {
                    let next = &product(real, &a)? - &product(imaginary, &b)?;
                    *imaginary = &product(real, &b)? + &product(imaginary, &a)?;
                    *real = next;
                }
            }
        }
        powers.retain(|_, power| *power != 0);
        Ok(())
    }

    fn physical_poly(&self, polynomial: &IntegerPolynomial) -> Poly {
        let mut result = Poly::new(&Z, Some(polynomial.len()), self.physical.clone());
        for (exponents, coefficient) in polynomial.terms() {
            result.append_monomial(coefficient.clone(), exponents);
        }
        result
    }
}
