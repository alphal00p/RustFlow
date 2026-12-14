//! Path-independent numerical kernel of a canonical d-log connection.
//!
//! [`CanonicalAlgebraicSystem::pullback`] restricts the exact connection to one
//! path; exact preparation and numerical compilation of that restriction then
//! precede every series, and all of it is repeated for the next path. For
//! `dY = epsilon sum_a M_a dlog(L_a) Y` none of that algebra is needed to
//! *evaluate* the connection. On a straight line `x(l) = x0 + l (x1 - x0)` the
//! letters `L_a` are polynomials in `l` and the registered roots, so the Taylor
//! series of every `dlog(L_a)/dl` at a chart center follows from finite
//! arithmetic on short series. The exact letters, radicands, constant matrices
//! and singular polynomials are extracted once per system by
//! [`CanonicalKernel::new`]; afterwards each transport is numerical, except
//! that the root-free radicands and letter parts are restricted exactly to the
//! segment and Taylor-shifted exactly to each chart center before they are
//! rounded, which removes their cancellation near the surfaces where they
//! vanish. Each chart is expanded in its own step as unit, so its
//! coefficients stay in range however close a singular point is.
//!
//! One integration is performed, in double-double or MPFR arithmetic chosen
//! from the requested digits. Its error estimate does not come from a second
//! profile. For the Taylor polynomial `P` of one chart the differential defect
//! `D = P' - A P` determines the error `e = P - Y` through `e' = A e + D`,
//! `e(center) = 0`. The kernel bounds `D` over the whole step by moduli: the
//! products that the recurrence leaves out, and the tails of the letters'
//! series beyond the order, which a letter that is a polynomial along the
//! segment bounds through its exact remainder and its zeros. As further checks
//! it evaluates `D` at the end and the middle of each step with the connection
//! recomputed from the exact letters at those exact points, and estimates the
//! Taylor tail of the solution from the known distance to the nearest singular
//! point; the largest of the three counts. It adds the rounding of the series
//! arithmetic and of the letter evaluation. Everything is propagated, together
//! with the uncertainty inherited from the boundary, by the weighted Dyson
//! bound of the checked interface and by a componentwise bound that follows the
//! sparse connection; the smaller of the two is reported. These are estimates in
//! finite arithmetic, not interval proofs; `docs/canonical-kernel.md` records
//! their scope and tests.
use super::{CanonicalAlgebraicSystem, decoded, principal_sqrt, rational};
use crate::family::imaginary_parameter;
use crate::stage_timing::{Stage, stage};
use crate::transport_cache::{RootGerm, RootSheet};
use crate::{ComplexFloat as C, Error, FlowOptions, Precision, Result, RunContext};
use std::collections::{BTreeMap, BTreeSet};
use std::ops::Range;
use std::sync::OnceLock;
use symbolica::domains::float::{DoubleFloat, Real, RealLike};
use symbolica::prelude::*;

mod arithmetic;
mod chart;
mod connection;
mod general;
mod series;
mod singular;
#[cfg(test)]
mod tests;

use arithmetic::*;
// The kernel's own `Ring`, not the one of Symbolica's prelude.
use arithmetic::Ring;
use chart::*;
use connection::*;
pub use general::{
    AlgebraicKernel, ImaginaryDirection, LaurentEndpoint, MAX_LAURENT_POLE_ORDER, PathPrescription,
    PlannedCrossing, PlannedPath, RegularEndpoint, SideRule,
};
use series::*;
use singular::*;

/// Largest fraction of the distance to the nearest singular point covered by
/// one chart. Smaller steps need fewer Taylor orders; one quarter is close to
/// the minimum of the total work along a long path.
const STEP_FRACTION: f64 = 0.25;
/// Halvings of a rejected step inside one chart before the chart is abandoned.
const MAX_HALVINGS: usize = 8;
/// Decimal digits of double-double arithmetic that a request may consume
/// before the multiprecision arithmetic is selected from the start.
const DOUBLE_DOUBLE_DIGITS: u32 = 27;
/// Decimal digits kept between the local error budget and the rounding unit
/// of the multiprecision arithmetic.
const ARITHMETIC_RESERVE_DIGITS: u32 = 8;
/// Largest `digits + guard_digits`: error estimates are kept in binary64.
const MAX_LOCAL_DIGITS: u32 = 280;
/// Double-double runs repeated with a relaxed local budget, after rounding
/// exceeded the requested one, before the arithmetic is escalated.
const MAX_BUDGET_RELAXATIONS: usize = 3;
/// Share of a chart's local budget that the rounding estimate of one letter
/// part of the shape `P + Q m` may take in the working arithmetic. Beyond it,
/// the part is evaluated from exact restrictions instead.
const CONJUGATE_SHARE: f64 = 1e-3;
/// Beginning of the provenance of every boundary the kernel returns through
/// [`crate::RustFlow::transport_from`]. Text for people only: the evidence
/// kind is the typed [`crate::transport_cache::EvidenceKind`].
pub(crate) const KERNEL_PROVENANCE: &str = "single numerical pass of the canonical kernel";
/// The same for the [`AlgebraicKernel`].
pub(crate) const ALGEBRAIC_KERNEL_PROVENANCE: &str =
    "single numerical pass of the algebraic kernel";

// ---------------------------------------------------------------------------
// Exact data
// ---------------------------------------------------------------------------

/// One monomial `(re + i im) * prod_j x_j^exponents[j]` in the variables.
#[derive(Clone, Debug)]
struct Term {
    re: Rational,
    im: Rational,
    exponents: Vec<u16>,
}

/// The terms that multiply one monomial of registered roots.
#[derive(Clone, Debug)]
struct Group {
    /// Index into [`CanonicalKernel::patterns`].
    pattern: usize,
    terms: Vec<Term>,
}

/// A polynomial in the variables and the registered roots.
#[derive(Clone, Debug, Default)]
struct Polynomial {
    groups: Vec<Group>,
}

/// A quotient of polynomials.
///
/// A letter enters the connection only through its logarithmic derivative,
/// which a constant factor does not change, so a letter's integer constant
/// denominator is not stored. A radicand's constant factor changes its root,
/// so a radicand keeps it: a denominator constant in the variables divides
/// the numerator's coefficients exactly, and a radicand stored without a
/// denominator equals the registered one (see [`Converter::radicand`]).
#[derive(Clone, Debug)]
struct Fraction {
    numerator: Polynomial,
    denominator: Option<Polynomial>,
}

/// One nonzero position of the summed constant matrices.
#[derive(Clone, Debug)]
struct Entry {
    column: usize,
    /// Letters contributing to this position with their exact constants.
    letters: Vec<(usize, Rational, Rational)>,
}

/// Exact, path-independent data of one canonical system.
///
/// Construction costs a few exact conversions per letter and one exact
/// factorization of the singular polynomials. The result is immutable and can
/// be shared by reference between threads; every transport allocates only its
/// own numerical workspace.
#[derive(Debug)]
pub struct CanonicalKernel {
    variables: Vec<Symbol>,
    roots: Vec<Symbol>,
    dimension: usize,
    /// Root monomials `prod_i r_i^power` that occur in any letter. Entry 0 is
    /// the empty monomial.
    patterns: Vec<Vec<(usize, u16)>>,
    radicands: Vec<Fraction>,
    /// Only letters with a nonzero constant matrix are kept.
    letters: Vec<Fraction>,
    entries: Vec<Entry>,
    /// Column of every entry, in entry order.
    columns: Vec<usize>,
    /// `entries[rows[i]]` are the nonzero positions of row `i`.
    rows: Vec<Range<usize>>,
    /// Distinct irreducible polynomials in the variables whose zeros contain
    /// every singular point of the connection on any sheet.
    singular: Vec<Polynomial>,
    /// Highest power of each variable in any stored polynomial.
    max_exponents: Vec<u16>,
    /// Highest power of each variable in a letter part with registered
    /// roots: the powers that a transport evaluates numerically.
    numerical_exponents: Vec<u16>,
    /// Whether each component of every constant of the connection and of
    /// every coefficient of a letter part with registered roots (the numbers
    /// of the system that double-double arithmetic imports) is zero or lies
    /// in the double-double domain `[2^-400, 2^400]`. Otherwise every
    /// transport starts in MPFR arithmetic.
    double_double_domain: bool,
    double_tables: OnceLock<Tables<DoubleDouble>>,
}

fn gaussian(value: &Atom) -> Result<(Rational, Rational)> {
    let value = decoded(value);
    if let AtomView::Num(n) = value.as_view()
        && let symbolica::coefficient::Coefficient::Complex(c) = n.get_coeff_view().to_owned()
    {
        return Ok((c.re, c.im));
    }
    Err(Error::InvalidInput(
        "canonical kernel requires exact Gaussian rational constants".into(),
    ))
}

fn real_rational(value: &Atom) -> Result<Rational> {
    let (re, im) = gaussian(&value.together().cancel())?;
    if !im.is_zero() {
        return Err(Error::Unsupported(
            "the canonical kernel transports along real straight lines only".into(),
        ));
    }
    Ok(re)
}

struct Converter<'a> {
    variables: &'a [Symbol],
    roots: &'a [Symbol],
    patterns: Vec<Vec<(usize, u16)>>,
    max_exponents: Vec<u16>,
}

impl Converter<'_> {
    fn pattern(&mut self, pattern: Vec<(usize, u16)>) -> usize {
        if let Some(index) = self.patterns.iter().position(|known| *known == pattern) {
            return index;
        }
        self.patterns.push(pattern);
        self.patterns.len() - 1
    }

    fn polynomial(
        &mut self,
        source: &MultivariatePolynomial<IntegerRing, u16>,
    ) -> Result<Polynomial> {
        #[derive(Clone, Copy)]
        enum Slot {
            Imaginary,
            Variable(usize),
            Root(usize),
        }
        let slots = source
            .get_vars_ref()
            .iter()
            .map(|variable| {
                let PolyVariable::Symbol(symbol) = variable else {
                    return Err(Error::Unsupported(
                        "canonical kernel letters must be polynomial in declared symbols".into(),
                    ));
                };
                if *symbol == imaginary_parameter() {
                    Ok(Slot::Imaginary)
                } else if let Some(index) = self.variables.iter().position(|v| v == symbol) {
                    Ok(Slot::Variable(index))
                } else if let Some(index) = self.roots.iter().position(|r| r == symbol) {
                    Ok(Slot::Root(index))
                } else {
                    Err(Error::Unsupported(
                        "canonical kernel letter contains an undeclared symbol".into(),
                    ))
                }
            })
            .collect::<Result<Vec<_>>>()?;
        let mut groups = BTreeMap::<usize, Vec<Term>>::new();
        for monomial in source {
            let mut exponents = vec![0_u16; self.variables.len()];
            let mut pattern = Vec::new();
            let mut imaginary = 0_u32;
            for (slot, &exponent) in slots.iter().zip(monomial.exponents) {
                if exponent == 0 {
                    continue;
                }
                match *slot {
                    Slot::Imaginary => imaginary += u32::from(exponent),
                    Slot::Variable(index) => {
                        exponents[index] = exponent;
                        self.max_exponents[index] = self.max_exponents[index].max(exponent);
                    }
                    Slot::Root(index) => pattern.push((index, exponent)),
                }
            }
            pattern.sort_unstable();
            let coefficient = Rational::from(monomial.coefficient);
            let zero = Rational::zero();
            // The imaginary unit was encoded as a symbol: restore i^n.
            let (re, im) = match imaginary % 4 {
                0 => (coefficient, zero),
                1 => (zero, coefficient),
                2 => (-coefficient, zero),
                _ => (zero, -coefficient),
            };
            let pattern = self.pattern(pattern);
            groups
                .entry(pattern)
                .or_default()
                .push(Term { re, im, exponents });
        }
        Ok(Polynomial {
            groups: groups
                .into_iter()
                .map(|(pattern, terms)| Group { pattern, terms })
                .collect(),
        })
    }

    /// A letter, up to a constant factor: an integer constant denominator is
    /// dropped, since the letter enters only through its logarithmic
    /// derivative.
    fn letter(&mut self, value: &Atom, allowed: &BTreeSet<Atom>) -> Result<Fraction> {
        let fraction = rational(value, allowed)?;
        let numerator = self.polynomial(&fraction.numerator)?;
        if numerator.groups.is_empty() {
            return Err(Error::InvalidInput(
                "a canonical letter vanishes identically".into(),
            ));
        }
        let denominator = if fraction.denominator.is_constant() {
            None
        } else {
            Some(self.polynomial(&fraction.denominator)?)
        };
        Ok(Fraction {
            numerator,
            denominator,
        })
    }

    /// A radicand, exactly. Its root depends on its constant factor: for
    /// `r^2 = x + 1/4` the exact conversion is the integer quotient
    /// `(4 x + 1) / 4`, and dropping the constant denominator would give
    /// `r = sqrt(4 x + 1) = 2 sqrt(x + 1/4)`. A denominator that is constant
    /// in the variables (an integer, or a Gaussian constant because the
    /// imaginary unit is a variable of the conversion) therefore divides
    /// the numerator's Gaussian rational coefficients exactly. Every other
    /// denominator is kept.
    fn radicand(&mut self, value: &Atom, allowed: &BTreeSet<Atom>) -> Result<Fraction> {
        let fraction = rational(value, allowed)?;
        let mut numerator = self.polynomial(&fraction.numerator)?;
        if numerator.groups.is_empty() {
            return Err(Error::InvalidInput(
                "a canonical radicand vanishes identically".into(),
            ));
        }
        let denominator = self.polynomial(&fraction.denominator)?;
        let Some((c, d)) = constant_value(&denominator) else {
            return Ok(Fraction {
                numerator,
                denominator: Some(denominator),
            });
        };
        let norm = &(&c * &c) + &(&d * &d);
        if norm.is_zero() {
            return Err(Error::InvalidInput(
                "a canonical radicand has a vanishing denominator".into(),
            ));
        }
        if !(c.is_one() && d.is_zero()) {
            // (a + i b) / (c + i d) = ((a c + b d) + i (b c - a d)) / (c^2 + d^2)
            for term in numerator
                .groups
                .iter_mut()
                .flat_map(|group| &mut group.terms)
            {
                let (a, b) = (&term.re, &term.im);
                let re = &(&(a * &c) + &(b * &d)) / &norm;
                let im = &(&(b * &c) - &(a * &d)) / &norm;
                term.re = re;
                term.im = im;
            }
        }
        Ok(Fraction {
            numerator,
            denominator: None,
        })
    }
}

/// The value of a polynomial that is constant in the variables and the roots.
fn constant_value(polynomial: &Polynomial) -> Option<(Rational, Rational)> {
    let mut value = (Rational::zero(), Rational::zero());
    for group in &polynomial.groups {
        if group.pattern != 0 {
            return None;
        }
        for term in &group.terms {
            if term.exponents.iter().any(|&e| e != 0) {
                return None;
            }
            value = (&value.0 + &term.re, &value.1 + &term.im);
        }
    }
    Some(value)
}

impl CanonicalKernel {
    /// Extract the exact data of `system`. Use
    /// [`CanonicalAlgebraicSystem::kernel`] to build it once per system.
    pub fn new(system: &CanonicalAlgebraicSystem) -> Result<Self> {
        let _stage = stage(Stage::ExactPreparation);
        let variables = system.variables().to_vec();
        let roots = system.roots().iter().map(|r| r.symbol).collect::<Vec<_>>();
        let dimension = system.dimension();
        let physical = variables
            .iter()
            .copied()
            .chain([imaginary_parameter()])
            .map(Atom::var)
            .collect::<BTreeSet<_>>();
        let mut allowed = physical.clone();
        allowed.extend(roots.iter().map(|&r| Atom::var(r)));
        let mut converter = Converter {
            variables: &variables,
            roots: &roots,
            patterns: vec![Vec::new()],
            max_exponents: vec![0; variables.len()],
        };
        let radicands = system
            .roots()
            .iter()
            .map(|root| converter.radicand(&root.radicand, &physical))
            .collect::<Result<Vec<_>>>()?;
        // Sum the constant matrices position by position, keeping only letters
        // that occur with a nonzero coefficient.
        let mut letter_index = BTreeMap::<usize, usize>::new();
        let mut letters = Vec::new();
        let mut positions = BTreeMap::<(usize, usize), Vec<(usize, Rational, Rational)>>::new();
        for (index, (letter, matrix)) in system
            .letters()
            .iter()
            .zip(system.constant_matrices())
            .enumerate()
        {
            for (row, values) in matrix.iter().enumerate() {
                for (column, value) in values.iter().enumerate() {
                    if value.is_zero() {
                        continue;
                    }
                    let (re, im) = gaussian(value)?;
                    if re.is_zero() && im.is_zero() {
                        continue;
                    }
                    let kept = match letter_index.get(&index) {
                        Some(&kept) => kept,
                        None => {
                            letters.push(converter.letter(letter, &allowed)?);
                            letter_index.insert(index, letters.len() - 1);
                            letters.len() - 1
                        }
                    };
                    positions
                        .entry((row, column))
                        .or_default()
                        .push((kept, re, im));
                }
            }
        }
        let mut entries = Vec::with_capacity(positions.len());
        let mut rows = Vec::with_capacity(dimension);
        let mut positions = positions.into_iter().peekable();
        for row in 0..dimension {
            let start = entries.len();
            while let Some(((_, column), letters)) =
                positions.next_if(|((entry_row, _), _)| *entry_row == row)
            {
                entries.push(Entry { column, letters });
            }
            rows.push(start..entries.len());
        }
        // Every singular point on any sheet is a zero of one of the system's
        // retained nonzero conditions. Keep their distinct irreducible factors.
        let mut seen = BTreeSet::new();
        let mut singular = Vec::new();
        for condition in system.nonzero_conditions() {
            let fraction = rational(condition, &physical)?;
            for part in [&fraction.numerator, &fraction.denominator] {
                for (factor, _) in part.factor() {
                    if factor.is_constant() || !seen.insert(factor.to_expression()) {
                        continue;
                    }
                    let polynomial = converter.polynomial(&factor)?;
                    // The imaginary unit is a variable of the factorization,
                    // so a Gaussian constant such as 1 + I is not constant
                    // there; it has no zeros either.
                    let constant = polynomial
                        .groups
                        .iter()
                        .flat_map(|group| &group.terms)
                        .all(|term| term.exponents.iter().all(|&e| e == 0));
                    if !constant {
                        singular.push(polynomial);
                    }
                }
            }
        }
        if singular
            .iter()
            .any(|polynomial| polynomial.groups.iter().any(|group| group.pattern != 0))
        {
            return Err(Error::InvalidInput(
                "canonical domain conditions must not contain root generators".into(),
            ));
        }
        let Converter {
            patterns,
            max_exponents,
            ..
        } = converter;
        // The constants and the coefficients of letter parts with roots are
        // imported into double-double arithmetic once per system; the
        // coefficients of root-free parts and of radicands are not, they
        // are restricted exactly to each segment. Outside the double-double
        // domain (see `in_domain`) such a number is held without its
        // relative precision, or a product with it leaves the range where
        // double-double numbers keep it, unseen by the estimates and by the
        // differential defect, which is recomputed from the same numbers.
        let mut numerical_exponents = vec![0_u16; variables.len()];
        for term in letters
            .iter()
            .flat_map(|letter| std::iter::once(&letter.numerator).chain(&letter.denominator))
            .filter(|polynomial| polynomial.groups.iter().any(|group| group.pattern != 0))
            .flat_map(|polynomial| &polynomial.groups)
            .flat_map(|group| &group.terms)
        {
            for (highest, &exponent) in numerical_exponents.iter_mut().zip(&term.exponents) {
                *highest = (*highest).max(exponent);
            }
        }
        let double_double_domain = entries
            .iter()
            .flat_map(|entry| &entry.letters)
            .all(|(_, re, im)| exact_in_domain(re, im))
            && letters
                .iter()
                .flat_map(|letter| std::iter::once(&letter.numerator).chain(&letter.denominator))
                .filter(|polynomial| polynomial.groups.iter().any(|group| group.pattern != 0))
                .flat_map(|polynomial| &polynomial.groups)
                .flat_map(|group| &group.terms)
                .all(|term| exact_in_domain(&term.re, &term.im));
        Ok(Self {
            variables,
            roots,
            dimension,
            patterns,
            max_exponents,
            numerical_exponents,
            radicands,
            letters,
            columns: entries.iter().map(|entry| entry.column).collect(),
            entries,
            rows,
            singular,
            double_double_domain,
            double_tables: OnceLock::new(),
        })
    }

    /// Number of master integrals.
    pub fn dimension(&self) -> usize {
        self.dimension
    }

    /// Number of letters that enter the connection with a nonzero matrix.
    pub fn letter_count(&self) -> usize {
        self.letters.len()
    }

    /// Number of nonzero positions of the summed constant matrices.
    pub fn nonzero_entries(&self) -> usize {
        self.entries.len()
    }

    /// Number of distinct irreducible singular polynomials.
    pub fn singular_polynomials(&self) -> usize {
        self.singular.len()
    }

    /// Total degree of every singular polynomial in the variables.
    pub fn singular_degrees(&self) -> Vec<usize> {
        self.singular
            .iter()
            .map(|polynomial| {
                polynomial
                    .groups
                    .iter()
                    .flat_map(|group| &group.terms)
                    .map(|term| term.exponents.iter().map(|&e| usize::from(e)).sum())
                    .max()
                    .unwrap_or(0)
            })
            .collect()
    }

    /// Number of monomials of all kept letters, numerators and denominators.
    pub fn letter_terms(&self) -> usize {
        self.letters
            .iter()
            .flat_map(|letter| std::iter::once(&letter.numerator).chain(&letter.denominator))
            .flat_map(|polynomial| &polynomial.groups)
            .map(|group| group.terms.len())
            .sum()
    }
}

// ---------------------------------------------------------------------------
// Transport
// ---------------------------------------------------------------------------

/// One transport request of the numerical kernel.
///
/// Build it with [`KernelRequest::new`]; more fields may be added.
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct KernelRequest<'a> {
    /// Exact rational coordinates of the boundary point: real for the canonical
    /// kernel, real or Gaussian for the algebraic kernel.
    pub source: &'a BTreeMap<Symbol, Atom>,
    /// Exact rational coordinates of the destination, as for the source.
    pub destination: &'a BTreeMap<Symbol, Atom>,
    /// Sheet of every registered root at the boundary point; `None` exactly
    /// when the system registers no roots.
    pub germ: Option<&'a RootGerm>,
    /// Boundary coefficients, indexed by epsilon order and then by component.
    pub coefficients: &'a [Vec<C>],
    /// Absolute error estimates of the boundary coefficients, same layout.
    pub errors: &'a [Vec<Float>],
    /// Accuracy claimed for the boundary on the scale `max(1, |coefficient|)`.
    pub verified_digits: u32,
    /// Whether `errors` bound the error of every coefficient on their own, as
    /// the estimates of a previous kernel transport do. When `false`, the
    /// uniform floor `10^-verified_digits max(1, |coefficient|)` is added to
    /// every inherited error, as the checked interface does; that floor keeps
    /// the claimed digits, not the per-coefficient errors, as the measure of
    /// the boundary.
    pub errors_are_complete: bool,
}

impl<'a> KernelRequest<'a> {
    /// A request whose `errors` receive the uniform floor of the checked
    /// interface (`errors_are_complete` is `false`).
    pub fn new(
        source: &'a BTreeMap<Symbol, Atom>,
        destination: &'a BTreeMap<Symbol, Atom>,
        germ: Option<&'a RootGerm>,
        coefficients: &'a [Vec<C>],
        errors: &'a [Vec<Float>],
        verified_digits: u32,
    ) -> Self {
        Self {
            source,
            destination,
            germ,
            coefficients,
            errors,
            verified_digits,
            errors_are_complete: false,
        }
    }

    /// Declare whether `errors` bound every coefficient's error on their own,
    /// as the estimates of a previous kernel transport do.
    pub fn with_complete_errors(mut self, complete: bool) -> Self {
        self.errors_are_complete = complete;
        self
    }

    /// The floor of every coefficient's relative error: none for complete
    /// errors, and `10^-verified_digits` otherwise.
    fn relative_floor(&self) -> f64 {
        if self.errors_are_complete {
            0.0
        } else {
            decimal_floor(self.verified_digits)
        }
    }
}

/// What one kernel transport did and how its error estimate is composed.
#[derive(Clone, Debug, Default)]
#[non_exhaustive]
pub struct KernelDiagnostics {
    /// Accepted charts.
    pub steps: usize,
    /// Step proposals that failed the local error budget.
    pub rejected_steps: usize,
    /// Working precision of the accepted run, in bits per real component:
    /// 106 for double-double arithmetic (two binary64 significands). The
    /// returned numbers carry at least 107 bits, see
    /// [`KernelSolution::working_bits`].
    pub working_bits: u32,
    /// Decimal digits of the local error budget of the accepted run:
    /// `digits + guard_digits`, or fewer after a double-double run was
    /// repeated with a relaxed budget. The algebraic kernel takes more for a path
    /// that amplifies local errors by more than the guard digits.
    pub budget_digits: u32,
    /// Largest Taylor order of any chart.
    pub series_order: usize,
    /// Largest ratio of a step to the distance of the nearest singular point.
    pub largest_step_ratio: f64,
    /// Upper bound of the integral along the path of the weighted operator
    /// norm `max_{e,i} sum_j |A_ij| w_{e-1,j} / w_{e,i}` of the connection,
    /// with `w = max(1, |boundary|)`, from the suprema of the connection
    /// entries on quarters of every chart. For the algebraic kernel, the
    /// logarithm of `amplification`.
    pub integrated_norm: f64,
    /// Weighted bound on the growth of an error along the path, from that
    /// norm: `sum_{k < orders} integrated_norm^k / k!`. The reported errors
    /// use the componentwise bound where it is smaller. For the algebraic
    /// kernel, the product over the charts of the largest growth bound of a
    /// strongly connected block of `A_0`, a measure of the conditioning that
    /// its reported errors do not use.
    pub amplification: f64,
    /// Inherited boundary error on the weighted scale, before amplification.
    pub inherited_error: f64,
    /// Sum of the local truncation and differential-defect estimates.
    pub truncation_error: f64,
    /// Sum of the local rounding estimates.
    pub rounding_error: f64,
    /// Arithmetics abandoned for insufficient precision before this run.
    pub precision_escalations: usize,
    /// Double-double runs repeated with a relaxed local budget, because
    /// rounding alone exceeded the requested budget, before this run. The
    /// algebraic kernel continues a run with the relaxed budget.
    pub budget_relaxations: usize,
    /// Chart expansions of the algebraic kernel whose solution series came from
    /// the row form of the connection (multiprecision arithmetic beyond 508
    /// bits, rational connections).
    pub row_form_expansions: usize,
    /// Chart expansions beyond 508 bits that kept the dense recurrence because
    /// the row form's sums cancelled beyond its guard bits, also after a second
    /// run with more guard bits.
    pub row_form_fallbacks: usize,
    /// Row-form expansions that ran a second time with more guard bits because
    /// the sums cancelled beyond the first ones.
    pub row_form_widened: usize,
}

/// Retries that preceded one run of [`CanonicalKernel::transport`].
#[derive(Clone, Copy, Debug, Default)]
struct Attempts {
    escalations: usize,
    relaxations: usize,
}

/// What one run tells [`CanonicalKernel::transport`] about a retry.
#[derive(Debug, Default)]
struct Feedback {
    /// Largest local rounding estimate, relative to the budget's scale, of a
    /// chart that rounding alone kept from its budget.
    rounding_floor: std::cell::Cell<f64>,
    /// Largest error estimate of a coefficient, on the scale
    /// `max(1, |coefficient|)`, from the inherited boundary error alone,
    /// propagated along the whole path. Set by a run that reached the end.
    inherited: std::cell::Cell<f64>,
}

fn nonfinite_account() -> Error {
    Error::Numerical("nonfinite error account in a canonical kernel chart".into())
}

/// Result of [`CanonicalKernel::transport`].
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct KernelSolution {
    /// Coefficients at the destination, same layout as the request.
    pub coefficients: Vec<Vec<C>>,
    /// Absolute error estimates including the inherited boundary error.
    pub errors: Vec<Vec<Float>>,
    /// The same estimates without the inherited boundary error. Two transports
    /// of identical boundary values should differ by no more than the sum of
    /// these estimates.
    pub transport_errors: Vec<Vec<Float>>,
    /// Sheet of every registered root at the destination.
    pub germ: Option<RootGerm>,
    /// Largest `d` with every error below `10^-d max(1, |coefficient|)`,
    /// capped by the boundary and by the working precision.
    pub verified_digits: u32,
    /// Precision of the returned numbers in bits: the working precision, but
    /// at least 107, the smallest MPFR precision that holds every
    /// double-double number exactly.
    pub working_bits: u32,
    /// Steps, orders and the composition of the error estimate.
    pub diagnostics: KernelDiagnostics,
}

/// Round a step down to 24 significant bits so that exact chart centers keep
/// short binary expansions. A step below the binary64 normal range is
/// returned unchanged, and so is a nonfinite one; the callers refuse both.
fn round_step(step: f64) -> f64 {
    if !(step >= f64::MIN_POSITIVE) || !step.is_finite() {
        return step;
    }
    let unit = power_of_two(step.log2().floor() as i32 - 23);
    (step / unit).floor() * unit
}

/// Factor by which the binary64 error estimates are widened when exported, to
/// cover the rounding of their own evaluation.
const WIDENING: f64 = 1.0 + 4.0 * f64::EPSILON;

/// Whether a largest exported error `worst`, relative to `max(1, |value|)`
/// in binary64, meets `digits` also in the multiprecision test of
/// [`crate::transport_cache::CachedBoundary`]: the margin covers the binary64
/// rounding of `10^-digits`, of the modulus and of the quotient.
fn meets_digits(worst: f64, digits: u32) -> bool {
    worst * (1.0 + 64.0 * f64::EPSILON) <= 10.0_f64.powi(-(digits as i32))
}

fn exact_f64(value: f64) -> Result<Rational> {
    Rational::try_from(value).map_err(|message| Error::Numerical(message.into()))
}

/// `weight * amplification * error` of the weighted bound: zero for a zero
/// error also when the product of weight and amplification overflows, and
/// otherwise finite or infinite, never NaN.
fn grown(weight: f64, amplification: f64, error: f64) -> f64 {
    if error == 0.0 {
        0.0
    } else {
        weight * amplification * error
    }
}

/// `sum_{n < count} x^n / n!`: growth bound of a connection whose products of
/// `count` factors vanish, as in the checked interface. Terms below the
/// binary64 range are negligible next to the leading one.
fn dyson(integral: f64, count: usize) -> f64 {
    let mut term = 1.0;
    let mut sum = 1.0;
    for n in 1..count {
        term *= integral / n as f64;
        sum += term;
    }
    sum
}

/// Whether the numbers of a request that a double-double run imports at its
/// start lie in the double-double domain (see [`in_domain`]), or are exactly
/// zero: each component of every boundary coefficient, every error, and the
/// coordinates of both ends of the segment and of its direction when some
/// letter part with roots is evaluated from the rounded points. A component
/// of a coefficient below the domain is admitted when the coefficient's own
/// error, with the floor of supplied evidence, lies in the domain (see
/// [`below_its_error`]). The weights `max(1, |coefficient|)` then lie in the
/// domain too.
fn request_in_domain(
    request: &KernelRequest<'_>,
    exact: &ExactLine<'_>,
    start: &[Rational],
    end: &[Rational],
    direction: &[Rational],
) -> bool {
    let floor = request.relative_floor();
    let value = |(value, error): (&C, &Float)| {
        let bound = account_f64(error) + floor;
        let component = |x: &Float| {
            let modulus = x.to_f64().abs();
            x.is_zero() || in_domain(modulus) || below_its_error(modulus, bound)
        };
        component(&value.re) && component(&value.im)
    };
    let error = |error: &Float| error.is_zero() || in_domain(error.to_f64().abs());
    let coordinate = |x: &Rational| x.is_zero() || in_domain(x.to_f64().abs());
    request
        .coefficients
        .iter()
        .flatten()
        .zip(request.errors.iter().flatten())
        .all(value)
        && request.errors.iter().flatten().all(error)
        && (!exact.numerical || start.iter().chain(end).chain(direction).all(coordinate))
}

impl CanonicalKernel {
    /// Carry componentwise error bounds across one step. An error of epsilon
    /// order `e` obeys `err_e' = A err_{e-1} + defect_e`, so with the lower
    /// order already bounded at the end of the step, where it is largest,
    /// `bound_e(end) <= bound_e(start) + local_e + (integral |A|) bound_{e-1}(end)`.
    fn propagate(&self, bound: &mut [f64], local: &[f64], entry_integrals: &[f64]) {
        let n = self.dimension;
        for e in 0..bound.len() / n {
            for row in 0..n {
                let mut value = bound[e * n + row] + local[e * n + row];
                if e > 0 {
                    for index in self.rows[row].clone() {
                        value += mul_up(
                            entry_integrals[index],
                            bound[(e - 1) * n + self.columns[index]],
                        );
                    }
                }
                bound[e * n + row] = value;
            }
        }
    }

    fn coordinates(&self, point: &BTreeMap<Symbol, Atom>) -> Result<Vec<Rational>> {
        if point.len() != self.variables.len() {
            return Err(Error::InvalidInput(
                "canonical kernel point must give exactly the system variables".into(),
            ));
        }
        self.variables
            .iter()
            .map(|variable| {
                real_rational(point.get(variable).ok_or_else(|| {
                    Error::InvalidInput("canonical kernel point misses a variable".into())
                })?)
            })
            .collect()
    }

    fn tables<'a, A: Arithmetic>(
        &'a self,
        ar: A,
        cache: Option<&'a OnceLock<Tables<A>>>,
        owned: &'a mut Option<Tables<A>>,
    ) -> &'a Tables<A> {
        match cache {
            Some(cache) => cache.get_or_init(|| Tables::new(ar, self)),
            None => owned.insert(Tables::new(ar, self)),
        }
    }

    /// Transport boundary coefficients along the straight line from
    /// `request.source` to `request.destination`.
    ///
    /// `options.digits` is the accuracy to reach on the scale
    /// `max(1, |coefficient|)`, `options.guard_digits` the additional digits of
    /// the local error budget of each chart, and `options.series_order` the
    /// largest Taylor order of a chart; the order actually used follows from
    /// the step length. Double-double arithmetic is used when
    /// `digits + guard_digits + arithmetic_guard_digits` fits it and every
    /// number it imports lies in its domain: each component zero, or of a
    /// modulus in `[2^-400, 2^400]` (the constants, the coefficients of letter
    /// parts with roots, the boundary coefficients and their errors, and, for
    /// letter parts with roots, the coordinates of the segment); MPFR
    /// arithmetic is used otherwise. A component of a boundary coefficient
    /// below the domain is also admitted when the coefficient's own error,
    /// with the floor of supplied evidence, lies in the domain. A
    /// double-double run that forms a number outside the domain at a chart
    /// center (a coordinate or a power of it, a partial product of a letter
    /// term, a radicand, root or root product, a letter value, its derivative
    /// or logarithmic derivative, a constant times that, a coefficient of the
    /// solution, unless it lies below the domain and its error bound in it) is
    /// repeated in MPFR arithmetic, whose exponent range holds every such
    /// number. The sheets of the roots at both ends of the segment, those of
    /// `request.germ` and of the returned germ, are decided from the exact
    /// values of the radicands there. When rounding alone exceeds the local
    /// budget of a chart, the run is first repeated in double-double
    /// arithmetic with a budget one digit above the rounding estimate, as
    /// long as that budget keeps at least one guard digit beyond `digits`, and
    /// only then escalated to MPFR. A relaxed run whose estimate misses
    /// `digits` is escalated too, unless the inherited boundary error alone,
    /// propagated along the path, already misses them: a multiprecision run
    /// propagates the same error and differs only through its partition into
    /// charts, so the call fails at once. The call fails with
    /// [`Error::Accuracy`] if
    /// the error estimate including the inherited boundary error misses the
    /// requested digits, with [`Error::Unsupported`] if the segment meets a
    /// singular point, and with [`Error::Numerical`] if a value or an error
    /// account is not finite.
    pub fn transport(
        &self,
        request: &KernelRequest<'_>,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<KernelSolution> {
        options.validate()?;
        context.cancellation.check()?;
        let count = request.coefficients.len();
        if count == 0
            || request
                .coefficients
                .iter()
                .any(|row| row.len() != self.dimension)
            || request.errors.len() != count
            || request.errors.iter().any(|row| row.len() != self.dimension)
        {
            return Err(Error::InvalidInput(
                "canonical kernel boundary dimensions".into(),
            ));
        }
        if request.verified_digits < options.digits {
            return Err(Error::Accuracy(
                "boundary accuracy is below the requested digits".into(),
            ));
        }
        match (self.roots.is_empty(), request.germ) {
            (true, None) => {}
            (false, Some(germ))
                if germ.sheets.len() == self.roots.len()
                    && self.roots.iter().all(|root| germ.sheets.contains_key(root)) => {}
            _ => {
                return Err(Error::InvalidInput(
                    "canonical root germ must name exactly the registered roots".into(),
                ));
            }
        }
        let start = self.coordinates(request.source)?;
        let end = self.coordinates(request.destination)?;
        let direction = start
            .iter()
            .zip(&end)
            .map(|(a, b)| b - a)
            .collect::<Vec<_>>();
        let singularities = {
            let _stage = stage(Stage::Compilation);
            self.singularities(&start, &direction, context)?
        };
        let local_digits = options
            .digits
            .checked_add(options.guard_digits)
            .ok_or_else(|| Error::Limit("working precision overflow".into()))?;
        if local_digits > MAX_LOCAL_DIGITS {
            return Err(Error::Unsupported(format!(
                "the canonical kernel keeps its error accounts in binary64 and supports at most {MAX_LOCAL_DIGITS} digits plus guard digits; use the checked interface"
            )));
        }
        let arithmetic_digits = local_digits
            .checked_add(options.arithmetic_guard_digits)
            .and_then(|digits| digits.checked_add(ARITHMETIC_RESERVE_DIGITS))
            .ok_or_else(|| Error::Limit("working precision overflow".into()))?;
        // Exact restrictions of every root-free radicand and letter part to
        // this segment, shared by all arithmetics and retries.
        let exact = {
            let _stage = stage(Stage::Compilation);
            let gaussian = |values: &[Rational]| {
                values
                    .iter()
                    .map(|x| (x.clone(), Rational::zero()))
                    .collect::<Vec<_>>()
            };
            let powers = linear_powers(
                Exact,
                &gaussian(&start),
                &gaussian(&direction),
                &self.max_exponents,
                usize::MAX - 1,
            );
            ExactLine::new(self, powers)
        };
        let mut attempts = Attempts::default();
        let mut last = None;
        if local_digits.saturating_add(options.arithmetic_guard_digits) <= DOUBLE_DOUBLE_DIGITS
            && self.double_double_domain
            && request_in_domain(request, &exact, &start, &end, &direction)
        {
            let mut owned = None;
            let tables = self.tables(DoubleDouble, Some(&self.double_tables), &mut owned);
            let mut budget_digits = local_digits;
            loop {
                let feedback = Feedback::default();
                match self.run(
                    DoubleDouble,
                    tables,
                    &exact,
                    request,
                    &start,
                    &direction,
                    &singularities,
                    options,
                    context,
                    budget_digits,
                    &feedback,
                    attempts,
                ) {
                    Err(Error::InsufficientPrecision {
                        minimum_bits,
                        context,
                    }) => {
                        // Rounding alone exceeded the local budget. While the
                        // requested digits remain reachable with at least one
                        // guard digit, repeat in double-double arithmetic with
                        // a budget one digit above the largest rounding
                        // estimate before paying for multiprecision.
                        let floor = feedback.rounding_floor.get();
                        let relaxed = (-(10.0 * floor).log10()).floor();
                        if attempts.relaxations < MAX_BUDGET_RELAXATIONS
                            && floor > 0.0
                            && relaxed.is_finite()
                            && relaxed >= f64::from(options.digits + 1)
                            && relaxed < f64::from(budget_digits)
                        {
                            attempts.relaxations += 1;
                            budget_digits = relaxed as u32;
                            continue;
                        }
                        attempts.escalations += 1;
                        last = Some((minimum_bits, context));
                    }
                    // The inherited boundary error alone, amplified along the
                    // path, already misses the requested digits. A
                    // multiprecision run propagates the same error and differs
                    // only through its partition into charts, so none is tried.
                    Err(Error::Accuracy(message))
                        if attempts.relaxations > 0
                            && feedback.inherited.get()
                                > 10.0_f64.powi(-(options.digits as i32)) =>
                    {
                        return Err(Error::Accuracy(format!(
                            "{message}; the inherited boundary error alone gives {:.3e}, so multiprecision arithmetic was not tried",
                            feedback.inherited.get()
                        )));
                    }
                    // Otherwise a relaxed budget that misses the requested
                    // digits does not decide the request: the full budget in
                    // multiprecision arithmetic may still meet it.
                    Err(Error::Accuracy(message)) if attempts.relaxations > 0 => {
                        attempts.escalations += 1;
                        last = Some((
                            2 * DoubleDouble.bits(),
                            format!(
                                "double-double arithmetic with a relaxed local budget of {budget_digits} digits: {message}"
                            ),
                        ));
                    }
                    other => return other,
                }
                break;
            }
        }
        let mut digits = arithmetic_digits.max(40);
        for _ in 0..=options.max_precision_attempts {
            context.cancellation.check()?;
            let p = Precision::decimal(digits)?;
            let mut owned = None;
            let tables = {
                let _stage = stage(Stage::Compilation);
                self.tables(p, None, &mut owned)
            };
            match self.run(
                p,
                tables,
                &exact,
                request,
                &start,
                &direction,
                &singularities,
                options,
                context,
                local_digits,
                &Feedback::default(),
                attempts,
            ) {
                Err(Error::InsufficientPrecision {
                    minimum_bits,
                    context,
                }) => {
                    attempts.escalations += 1;
                    digits = Precision::refinement_digits(digits, minimum_bits)?;
                    last = Some((minimum_bits, context));
                }
                other => return other,
            }
        }
        let (minimum_bits, context) = last.expect("at least one precision attempt");
        Err(Error::InsufficientPrecision {
            minimum_bits,
            context: format!("precision retry budget exhausted; last diagnostic: {context}"),
        })
    }

    /// One integration in arithmetic `ar` with the local budget
    /// `10^-budget_digits`. A chart whose rounding alone exceeds the budget
    /// raises `feedback.rounding_floor` to its relative rounding estimate and
    /// ends the run with [`Error::InsufficientPrecision`]. A completed run
    /// records the share of its error estimate that the inherited boundary
    /// error alone accounts for in `feedback.inherited`.
    #[allow(clippy::too_many_arguments)]
    fn run<A: Arithmetic>(
        &self,
        ar: A,
        tables: &Tables<A>,
        exact: &ExactLine<'_>,
        request: &KernelRequest<'_>,
        start: &[Rational],
        direction: &[Rational],
        singularities: &Singularities,
        options: &FlowOptions,
        context: &RunContext,
        budget_digits: u32,
        feedback: &Feedback,
        attempts: Attempts,
    ) -> Result<KernelSolution> {
        let n = self.dimension;
        let count = request.coefficients.len();
        let size = n * count;
        let zero = Rational::zero();
        let mut values = request
            .coefficients
            .iter()
            .flatten()
            .map(|value| ar.import(value))
            .collect::<Vec<_>>();
        // The weighted scale of the checked interface: max(1, |boundary|).
        // Finiteness is tested before the maximum with one, which would
        // turn a NaN into one.
        let mut weights = Vec::with_capacity(values.len());
        for value in &values {
            let magnitude = ar.magnitude(value);
            if !magnitude.is_finite() {
                return Err(Error::InvalidInput(
                    "nonfinite canonical kernel boundary".into(),
                ));
            }
            weights.push(magnitude.max(1.0));
        }
        // Every error is tested on its own: a maximum would drop a NaN and
        // hide a negative error, which would then shrink the componentwise
        // bound below zero. The sign is tested before the conversion, which
        // rounds a tiny negative error to -0. A positive error below the
        // binary64 range is kept as `f64::MIN_POSITIVE`, and so is its
        // quotient by a large weight: both bounds then keep it.
        let mut errors = Vec::with_capacity(weights.len());
        let mut inherited = 0.0_f64;
        for (error, weight) in request.errors.iter().flatten().zip(&weights) {
            let converted = account_f64(error);
            if error.is_negative() || !(converted >= 0.0) || !converted.is_finite() {
                return Err(Error::InvalidInput(
                    "canonical kernel boundary errors must be finite and nonnegative".into(),
                ));
            }
            inherited = inherited.max(div_up(converted, *weight));
            errors.push(converted);
        }
        // Unless the boundary's errors are complete per coefficient, as the
        // kernel's own are, no coefficient is taken to be better known than
        // the boundary's claimed digits: the checked interface adds the same
        // floor to inherited errors. Beyond 307 digits the relative floor is
        // `f64::MIN_POSITIVE`, and the absolute floor of each coefficient is
        // its weight times `10^-digits`, rounded upward.
        let complete = request.errors_are_complete;
        let digits = request.verified_digits;
        inherited += request.relative_floor();
        // Componentwise bounds, with and without the inherited error, with
        // the same floor as the weighted bound.
        let mut componentwise = errors
            .iter()
            .zip(&weights)
            .map(|(error, &weight)| {
                error
                    + if complete {
                        0.0
                    } else {
                        scaled_decimal_floor(weight, digits)
                    }
            })
            .collect::<Vec<_>>();
        let mut componentwise_transport = vec![0.0; size];
        let mut diagnostics = KernelDiagnostics {
            working_bits: ar.bits(),
            budget_digits,
            inherited_error: inherited,
            precision_escalations: attempts.escalations,
            budget_relaxations: attempts.relaxations,
            ..Default::default()
        };
        let run = Run {
            kernel: self,
            ar,
            tables,
            exact,
            count,
            start,
            direction,
            weights: &weights,
            singularities,
            // At most 280 digits: a normal number. Not a floor, so `powi`
            // as before, without the correction of `decimal_floor`.
            budget: 10.0_f64.powi(-(budget_digits as i32)),
            max_order: options.series_order,
            rounding_floor: &feedback.rounding_floor,
        };
        let one = Rational::one();
        // Roots on the requested sheets at the boundary point, whose sheets
        // the exact radicand values there decide.
        let mut signs = Vec::with_capacity(self.roots.len());
        if let Some(germ) = request.germ {
            for (root, principal) in self
                .roots
                .iter()
                .zip(self.principal_roots(ar, exact, &zero)?)
            {
                signs.push(match germ.sheets[root] {
                    RootSheet::Principal => principal,
                    RootSheet::Opposite => ar.neg(&principal),
                });
            }
        }
        let mut center = Rational::zero();
        let mut evaluation = vec![0.0; size];
        while center < one {
            context.cancellation.check()?;
            if diagnostics.steps + diagnostics.rejected_steps >= options.max_steps {
                return Err(Error::Limit(format!(
                    "canonical kernel step budget exhausted ({} accepted, {} rejected) at parameter {}",
                    diagnostics.steps,
                    diagnostics.rejected_steps,
                    center.to_f64()
                )));
            }
            let (next, accepted) = run.step(&center, &values, &signs, &mut diagnostics, context)?;
            diagnostics.steps += 1;
            diagnostics.truncation_error += accepted.truncation;
            diagnostics.rounding_error += accepted.rounding;
            diagnostics.integrated_norm += accepted.integrated_norm;
            self.propagate(
                &mut componentwise,
                &accepted.local,
                &accepted.entry_integrals,
            );
            self.propagate(
                &mut componentwise_transport,
                &accepted.local,
                &accepted.entry_integrals,
            );
            // The values at the end of the chart start the next one, as the
            // boundary coefficients start the first: in double-double
            // arithmetic each is zero with a zero series, or each of its
            // components lies in the domain, is zero next to a nonzero one, or
            // lies below the domain with the coefficient's error bound in it.
            if ar.bounded() {
                for ((value, &scale), &bound) in accepted
                    .values
                    .iter()
                    .zip(&accepted.scales)
                    .zip(&componentwise)
                {
                    if scale != 0.0 && !coefficient_in_domain(ar, value, bound) {
                        return Err(outside_double_double("a coefficient at the end of a chart"));
                    }
                }
            }
            values = accepted.values;
            signs = accepted.roots;
            evaluation = accepted.evaluation;
            center = next;
        }
        // Two bounds on the growth of the local and inherited errors. The
        // weighted one is the Dyson bound of the checked interface for the
        // whole path: with `I` an upper bound of the integral of the weighted
        // operator norm of the connection along the path (summed over the
        // charts), every propagator between two points of the path has
        // weighted norm at most `sum_{k < count} I^k / k!`, because products
        // of `count` connection factors vanish. The componentwise one follows
        // the sparse connection, chart by chart, and is usually much smaller
        // on long paths. Both bound the propagated local estimates; the
        // smaller one is reported for each coefficient. The evaluation
        // rounding of the last chart is part of its local estimate and is
        // added once more, unpropagated, to the weighted bound, which is
        // conservative. When the weights of two epsilon orders differ by
        // hundreds of decimal orders, the weighted bound overflows; it is
        // then no bound, and the componentwise one is reported.
        let amplification = dyson(diagnostics.integrated_norm, count);
        diagnostics.amplification = amplification;
        let local = diagnostics.truncation_error + diagnostics.rounding_error;
        let germ = if self.roots.is_empty() {
            None
        } else {
            // Compare the continued roots with the principal roots of the
            // exact radicand values at the destination.
            let mut sheets = BTreeMap::new();
            for ((root, principal), value) in self
                .roots
                .iter()
                .zip(self.principal_roots(ar, exact, &one)?)
                .zip(&signs)
            {
                let scale = ar.magnitude(&principal);
                let plus = ar.magnitude(&ar.sub(value, &principal));
                let minus = ar.magnitude(&ar.add(value, &principal));
                let sheet = if plus * 4.0 < scale {
                    RootSheet::Principal
                } else if minus * 4.0 < scale {
                    RootSheet::Opposite
                } else {
                    return Err(Error::Accuracy(
                        "transported root sheet is ambiguous".into(),
                    ));
                };
                sheets.insert(*root, sheet);
            }
            Some(RootGerm { sheets })
        };
        let bits = ar.bits().max(107);
        let mut coefficients = Vec::with_capacity(count);
        let mut errors = Vec::with_capacity(count);
        let mut transport_errors = Vec::with_capacity(count);
        let mut worst = 0.0_f64;
        let mut worst_inherited = 0.0_f64;
        for e in 0..count {
            let mut row = Vec::with_capacity(n);
            let mut error_row = Vec::with_capacity(n);
            let mut transport_row = Vec::with_capacity(n);
            for i in 0..n {
                let index = e * n + i;
                let value = &values[index];
                let weighted = grown(weights[index], amplification, local) + evaluation[index];
                let weighted_total = weighted + grown(weights[index], amplification, inherited);
                // Test every bound before `min`, which would drop a NaN. An
                // infinite weighted bound loses the minimum.
                if weighted_total.is_nan()
                    || !componentwise[index].is_finite()
                    || !componentwise_transport[index].is_finite()
                {
                    return Err(nonfinite_account());
                }
                let transport = weighted.min(componentwise_transport[index]);
                let total = weighted_total.min(componentwise[index]);
                let magnitude = ar.magnitude(value);
                if !magnitude.is_finite() {
                    return Err(Error::Numerical(
                        "nonfinite value in canonical kernel transport".into(),
                    ));
                }
                let scale = magnitude.max(1.0);
                // The exported error is widened by four rounding units; the
                // accuracy is judged on that widened value.
                worst = worst.max(div_up(total * WIDENING, scale));
                // The part of `total` that the inherited error alone accounts
                // for: the componentwise propagation is linear, so its share
                // is the difference of the bounds with and without it.
                let inherited_part = grown(weights[index], amplification, inherited)
                    .min(componentwise[index] - componentwise_transport[index]);
                worst_inherited = worst_inherited.max(div_up(inherited_part, scale));
                row.push(ar.export(value, bits));
                // Round the binary64 estimates upward when widening them.
                error_row.push(Float::with_val(bits, total * WIDENING));
                transport_row.push(Float::with_val(bits, transport * WIDENING));
            }
            coefficients.push(row);
            errors.push(error_row);
            transport_errors.push(transport_row);
        }
        feedback.inherited.set(worst_inherited);
        if !meets_digits(worst, options.digits) {
            return Err(Error::Accuracy(format!(
                "canonical kernel error estimate {worst:.3e} misses the requested {} digits (inherited {:.3e}, truncation {:.3e}, rounding {:.3e}, amplification {:.3e}); provide a more accurate or closer boundary, or more guard digits",
                options.digits,
                inherited,
                diagnostics.truncation_error,
                diagnostics.rounding_error,
                amplification,
            )));
        }
        // Largest advertised accuracy that the estimates, the boundary and the
        // arithmetic support. As in the checked interface, two decimal digits
        // are kept beyond what is advertised.
        let arithmetic_cap = ((f64::from(ar.bits()) * 0.30103) as u32).saturating_sub(4);
        let mut cap = request.verified_digits.min(arithmetic_cap).max(1);
        while cap > 1 && Precision::decimal(cap)?.bits > bits {
            cap -= 1;
        }
        let supported = if worst > 0.0 {
            (-(worst * (1.0 + 1e-9)).log10()).floor().clamp(0.0, 1e6) as u32
        } else {
            u32::MAX
        };
        let verified_digits = supported
            .saturating_sub(2)
            .min(cap.saturating_sub(2))
            .max(options.digits.min(cap));
        Ok(KernelSolution {
            coefficients,
            errors,
            transport_errors,
            germ,
            verified_digits,
            working_bits: bits,
            diagnostics,
        })
    }
}
