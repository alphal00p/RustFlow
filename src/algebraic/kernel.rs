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
//! `e(center) = 0`. The kernel evaluates `D` at the end and the middle of each
//! step with the connection recomputed from the exact letters at those exact
//! points, adds a geometric bound on the Taylor tail from the known distance to
//! the nearest singular point, the rounding of the series arithmetic and of
//! the letter evaluation. Everything is propagated, together with the
//! uncertainty inherited from the boundary, by the weighted Dyson bound of
//! the checked interface and by a componentwise bound that follows the sparse
//! connection; the smaller of the two is reported. These are estimates in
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

/// A quotient of polynomials. A constant denominator is folded into the
/// numerator's logarithmic derivative and therefore not stored.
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

    fn fraction(&mut self, value: &Atom, allowed: &BTreeSet<Atom>) -> Result<Fraction> {
        let fraction = rational(value, allowed)?;
        let numerator = self.polynomial(&fraction.numerator)?;
        if numerator.groups.is_empty() {
            return Err(Error::InvalidInput(
                "a canonical letter or radicand vanishes identically".into(),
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
            .map(|root| {
                let fraction = converter.fraction(&root.radicand, &physical)?;
                Ok(fraction)
            })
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
                            letters.push(converter.fraction(letter, &allowed)?);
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
                    singular.push(converter.polynomial(&factor)?);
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
        Ok(Self {
            variables,
            roots,
            dimension,
            patterns,
            max_exponents,
            radicands,
            letters,
            columns: entries.iter().map(|entry| entry.column).collect(),
            entries,
            rows,
            singular,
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
// Arithmetic
// ---------------------------------------------------------------------------

/// The ring operations shared by exact and floating evaluation on a line.
trait Ring: Copy {
    type Number: Clone;
    fn rational(self, re: &Rational, im: &Rational) -> Self::Number;
    fn add(self, a: &Self::Number, b: &Self::Number) -> Self::Number;
    fn mul(self, a: &Self::Number, b: &Self::Number) -> Self::Number;
    fn is_zero(self, a: &Self::Number) -> bool;
    fn zero(self) -> Self::Number {
        self.rational(&Rational::zero(), &Rational::zero())
    }
    fn one(self) -> Self::Number {
        self.rational(&Rational::one(), &Rational::zero())
    }
}

/// Fixed-precision complex arithmetic of one transport.
trait Arithmetic: Ring {
    /// Binary digits of one real component.
    fn bits(self) -> u32;
    fn import(self, value: &C) -> Self::Number;
    /// Exact image of a number at `bits` binary digits or more.
    fn export(self, value: &Self::Number, bits: u32) -> C;
    fn sub(self, a: &Self::Number, b: &Self::Number) -> Self::Number;
    fn div(self, a: &Self::Number, b: &Self::Number) -> Self::Number;
    fn neg(self, a: &Self::Number) -> Self::Number;
    fn times_integer(self, a: &Self::Number, n: usize) -> Self::Number;
    fn over_integer(self, a: &Self::Number, n: usize) -> Self::Number;
    /// Principal square root with a negative real axis mapped to `+i sqrt|a|`.
    fn principal_sqrt(self, a: &Self::Number) -> Result<Self::Number>;
    fn magnitude(self, a: &Self::Number) -> f64;
    /// Whether every coefficient of a series is real or imaginary.
    fn shape(self, _series: &[Self::Number]) -> Shape {
        Shape::Complex
    }
    /// `sum_{l = first}^{k} a[l] * b[k - l]`, with `shape` describing `a`.
    fn convolution(
        self,
        a: &[Self::Number],
        _shape: Shape,
        b: &[Self::Number],
        k: usize,
        first: usize,
    ) -> Self::Number {
        let mut sum = self.zero();
        for l in first..=k {
            sum = self.add(&sum, &self.mul(&a[l], &b[k - l]));
        }
        sum
    }
    /// One row of the recurrence: the sum over `entries` of the convolutions
    /// of `matrix[entry]` with `solution[offset + columns[entry]]`.
    #[allow(clippy::too_many_arguments)]
    fn row_convolution(
        self,
        entries: Range<usize>,
        columns: &[usize],
        offset: usize,
        matrix: &[Vec<Self::Number>],
        shapes: &[Shape],
        solution: &[Vec<Self::Number>],
        k: usize,
        first: usize,
    ) -> Self::Number {
        let mut sum = self.zero();
        for index in entries {
            sum = self.add(
                &sum,
                &self.convolution(
                    &matrix[index],
                    shapes[index],
                    &solution[offset + columns[index]],
                    k,
                    first,
                ),
            );
        }
        sum
    }
    /// Relative rounding unit of one operation.
    fn epsilon(self) -> f64 {
        2.0_f64.powi(1 - self.bits() as i32)
    }
}

/// Exact structure of a connection series on a real line: letters of real
/// roots are real, phases of imaginary roots are imaginary.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Shape {
    Real,
    Imaginary,
    Complex,
}

/// Exact Gaussian rationals, used for chart centers and singular points.
#[derive(Clone, Copy)]
struct Exact;

impl Ring for Exact {
    type Number = (Rational, Rational);
    fn rational(self, re: &Rational, im: &Rational) -> Self::Number {
        (re.clone(), im.clone())
    }
    fn add(self, a: &Self::Number, b: &Self::Number) -> Self::Number {
        (&a.0 + &b.0, &a.1 + &b.1)
    }
    fn mul(self, a: &Self::Number, b: &Self::Number) -> Self::Number {
        if a.1.is_zero() && b.1.is_zero() {
            return (&a.0 * &b.0, Rational::zero());
        }
        (
            &(&a.0 * &b.0) - &(&a.1 * &b.1),
            &(&a.0 * &b.1) + &(&a.1 * &b.0),
        )
    }
    fn is_zero(self, a: &Self::Number) -> bool {
        a.0.is_zero() && a.1.is_zero()
    }
}

impl Ring for Precision {
    type Number = C;
    fn rational(self, re: &Rational, im: &Rational) -> C {
        C::new(
            re.to_multi_prec_float(self.bits),
            im.to_multi_prec_float(self.bits),
        )
    }
    fn add(self, a: &C, b: &C) -> C {
        Precision::add(&self, a, b)
    }
    fn mul(self, a: &C, b: &C) -> C {
        Precision::mul(&self, a, b)
    }
    fn is_zero(self, a: &C) -> bool {
        a.re.is_zero() && a.im.is_zero()
    }
}

impl Arithmetic for Precision {
    fn bits(self) -> u32 {
        self.bits
    }
    fn import(self, value: &C) -> C {
        self.round(value)
    }
    fn export(self, value: &C, bits: u32) -> C {
        Precision {
            bits: bits.max(self.bits),
        }
        .round(value)
    }
    fn sub(self, a: &C, b: &C) -> C {
        Precision::sub(&self, a, b)
    }
    fn div(self, a: &C, b: &C) -> C {
        Precision::div(&self, a, b)
    }
    fn neg(self, a: &C) -> C {
        Precision::neg(&self, a)
    }
    fn times_integer(self, a: &C, n: usize) -> C {
        Precision::mul(&self, a, &self.i(n as i64))
    }
    fn over_integer(self, a: &C, n: usize) -> C {
        Precision::div(&self, a, &self.i(n as i64))
    }
    fn principal_sqrt(self, a: &C) -> Result<C> {
        principal_sqrt(self, a)
    }
    fn magnitude(self, a: &C) -> f64 {
        self.norm(a).to_f64()
    }
}

/// Symbolica's 106-bit `DoubleFloat` in both components.
#[derive(Clone, Copy, Debug)]
struct DoubleDouble;

#[derive(Clone, Copy, Debug)]
struct DoubleComplex {
    re: DoubleFloat,
    im: DoubleFloat,
}

impl DoubleComplex {
    fn real_only(&self) -> bool {
        self.im.to_f64() == 0.0
    }
}

impl Ring for DoubleDouble {
    type Number = DoubleComplex;
    fn rational(self, re: &Rational, im: &Rational) -> DoubleComplex {
        DoubleComplex {
            re: DoubleFloat::from(re),
            im: DoubleFloat::from(im),
        }
    }
    fn add(self, a: &DoubleComplex, b: &DoubleComplex) -> DoubleComplex {
        DoubleComplex {
            re: a.re + b.re,
            im: a.im + b.im,
        }
    }
    fn mul(self, a: &DoubleComplex, b: &DoubleComplex) -> DoubleComplex {
        // Real factors are frequent on a real line; their zero imaginary
        // parts would only add exact zeros.
        if b.real_only() {
            return DoubleComplex {
                re: a.re * b.re,
                im: if a.real_only() { a.im } else { a.im * b.re },
            };
        }
        if a.real_only() {
            return DoubleComplex {
                re: a.re * b.re,
                im: a.re * b.im,
            };
        }
        DoubleComplex {
            re: a.re * b.re - a.im * b.im,
            im: a.re * b.im + a.im * b.re,
        }
    }
    fn is_zero(self, a: &DoubleComplex) -> bool {
        a.re.to_f64() == 0.0 && a.im.to_f64() == 0.0
    }
}

impl Arithmetic for DoubleDouble {
    fn bits(self) -> u32 {
        106
    }
    fn import(self, value: &C) -> DoubleComplex {
        DoubleComplex {
            re: value.re.to_double_float(),
            im: value.im.to_double_float(),
        }
    }
    fn export(self, value: &DoubleComplex, bits: u32) -> C {
        let bits = bits.max(107);
        C::new(
            Float::with_val(bits, Float::from(value.re).as_raw()),
            Float::with_val(bits, Float::from(value.im).as_raw()),
        )
    }
    fn sub(self, a: &DoubleComplex, b: &DoubleComplex) -> DoubleComplex {
        DoubleComplex {
            re: a.re - b.re,
            im: a.im - b.im,
        }
    }
    fn div(self, a: &DoubleComplex, b: &DoubleComplex) -> DoubleComplex {
        if b.real_only() {
            return DoubleComplex {
                re: a.re / b.re,
                im: a.im / b.re,
            };
        }
        let norm = b.re * b.re + b.im * b.im;
        DoubleComplex {
            re: (a.re * b.re + a.im * b.im) / norm,
            im: (a.im * b.re - a.re * b.im) / norm,
        }
    }
    fn neg(self, a: &DoubleComplex) -> DoubleComplex {
        DoubleComplex {
            re: -a.re,
            im: -a.im,
        }
    }
    fn times_integer(self, a: &DoubleComplex, n: usize) -> DoubleComplex {
        let n = DoubleFloat::from(n as f64);
        DoubleComplex {
            re: a.re * n,
            im: a.im * n,
        }
    }
    fn over_integer(self, a: &DoubleComplex, n: usize) -> DoubleComplex {
        let n = DoubleFloat::from(n as f64);
        DoubleComplex {
            re: a.re / n,
            im: a.im / n,
        }
    }
    fn principal_sqrt(self, a: &DoubleComplex) -> Result<DoubleComplex> {
        let (re, im) = (a.re.to_f64(), a.im.to_f64());
        if !re.is_finite() || !im.is_finite() || (re == 0.0 && im == 0.0) {
            return Err(Error::Numerical(
                "square-root branch point or nonfinite radicand".into(),
            ));
        }
        let zero = DoubleFloat::from(0.0);
        if im == 0.0 {
            return Ok(if re > 0.0 {
                DoubleComplex {
                    re: a.re.sqrt(),
                    im: zero,
                }
            } else {
                DoubleComplex {
                    re: zero,
                    im: (-a.re).sqrt(),
                }
            });
        }
        // sqrt(z) = u + i v with u >= 0, from the larger of the two real parts
        // to avoid cancellation.
        let two = DoubleFloat::from(2.0);
        let norm = (a.re * a.re + a.im * a.im).sqrt();
        let (u, v) = if re >= 0.0 {
            let u = ((norm + a.re) / two).sqrt();
            (u, a.im / (two * u))
        } else {
            let v = ((norm - a.re) / two).sqrt();
            let v = if im < 0.0 { -v } else { v };
            (a.im / (two * v), v)
        };
        Ok(DoubleComplex { re: u, im: v })
    }
    fn magnitude(self, a: &DoubleComplex) -> f64 {
        a.re.to_f64().hypot(a.im.to_f64())
    }
    fn shape(self, series: &[DoubleComplex]) -> Shape {
        if series.iter().all(DoubleComplex::real_only) {
            Shape::Real
        } else if series.iter().all(|a| a.re.to_f64() == 0.0) {
            Shape::Imaginary
        } else {
            Shape::Complex
        }
    }
    fn convolution(
        self,
        a: &[DoubleComplex],
        shape: Shape,
        b: &[DoubleComplex],
        k: usize,
        first: usize,
    ) -> DoubleComplex {
        double_row(0..1, &[0], 0, &[a], &[shape], &[b], k, first)
    }
    fn row_convolution(
        self,
        entries: Range<usize>,
        columns: &[usize],
        offset: usize,
        matrix: &[Vec<DoubleComplex>],
        shapes: &[Shape],
        solution: &[Vec<DoubleComplex>],
        k: usize,
        first: usize,
    ) -> DoubleComplex {
        double_row(entries, columns, offset, matrix, shapes, solution, k, first)
    }
    fn epsilon(self) -> f64 {
        // The dot products accumulate their low parts in binary64, which
        // costs a few of the 106 bits on long sums.
        2.0_f64.powi(-100)
    }
}

/// Rounding error of the binary64 product `a * b`, exactly.
#[inline(always)]
fn product_error<const FMA: bool>(a: f64, b: f64, product: f64) -> f64 {
    if FMA {
        a.mul_add(b, -product)
    } else {
        // Dekker's product with Veltkamp splitting.
        let split = |x: f64| {
            let t = 134_217_729.0 * x;
            let hi = t - (t - x);
            (hi, x - hi)
        };
        let (a_hi, a_lo) = split(a);
        let (b_hi, b_lo) = split(b);
        ((a_hi * b_hi - product) + a_hi * b_lo + a_lo * b_hi) + a_lo * b_lo
    }
}

/// A double-double accumulator of products.
#[derive(Clone, Copy)]
struct Accumulator {
    hi: f64,
    lo: f64,
}

impl Accumulator {
    const ZERO: Self = Self { hi: 0.0, lo: 0.0 };

    /// Add `(a_hi + a_lo) * (b_hi + b_lo)`. The leading product and its sum
    /// with the accumulator are error-free transformations; the terms of
    /// relative size 2^-53 are collected in binary64.
    #[inline(always)]
    fn add_product<const FMA: bool>(&mut self, a: (f64, f64), b: (f64, f64)) {
        let product = a.0 * b.0;
        let error = product_error::<FMA>(a.0, b.0, product);
        let sum = self.hi + product;
        let virtual_product = sum - self.hi;
        let rounding = (self.hi - (sum - virtual_product)) + (product - virtual_product);
        self.hi = sum;
        self.lo += rounding + (error + (a.0 * b.1 + a.1 * b.0));
    }

    fn finish(self, other: Self) -> DoubleFloat {
        DoubleFloat::from_compensated_sum(self.hi, self.lo)
            + DoubleFloat::from_compensated_sum(other.hi, other.lo)
    }
}

#[inline(always)]
fn parts(value: DoubleFloat) -> (f64, f64) {
    let inner = value.into_inner();
    (inner.hi(), inner.lo())
}

/// The row sum of [`Arithmetic::row_convolution`] in one set of accumulators.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn double_row_with<const FMA: bool, M: AsRef<[DoubleComplex]>, S: AsRef<[DoubleComplex]>>(
    entries: Range<usize>,
    columns: &[usize],
    offset: usize,
    matrix: &[M],
    shapes: &[Shape],
    solution: &[S],
    k: usize,
    first: usize,
) -> DoubleComplex {
    // Two accumulators per component shorten the dependency chains.
    let mut re = [Accumulator::ZERO; 2];
    let mut im = [Accumulator::ZERO; 2];
    for index in entries {
        let a = &matrix[index].as_ref()[first..=k];
        let b = &solution[offset + columns[index]].as_ref()[..=k - first];
        let shape = shapes[index];
        for (x, y) in a.iter().zip(b.iter().rev()) {
            let (y_re, y_im) = (parts(y.re), parts(y.im));
            if shape != Shape::Imaginary {
                let x_re = parts(x.re);
                re[0].add_product::<FMA>(x_re, y_re);
                im[0].add_product::<FMA>(x_re, y_im);
            }
            if shape != Shape::Real {
                let x_im = parts(x.im);
                re[1].add_product::<FMA>((-x_im.0, -x_im.1), y_im);
                im[1].add_product::<FMA>(x_im, y_re);
            }
        }
    }
    DoubleComplex {
        re: re[0].finish(re[1]),
        im: im[0].finish(im[1]),
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "fma")]
#[allow(clippy::too_many_arguments)]
fn double_row_fma<M: AsRef<[DoubleComplex]>, S: AsRef<[DoubleComplex]>>(
    entries: Range<usize>,
    columns: &[usize],
    offset: usize,
    matrix: &[M],
    shapes: &[Shape],
    solution: &[S],
    k: usize,
    first: usize,
) -> DoubleComplex {
    double_row_with::<true, M, S>(entries, columns, offset, matrix, shapes, solution, k, first)
}

/// Dispatch on the fused multiply-add of the running processor. Calling
/// `f64::mul_add` without it would fall back to a slow library routine.
#[allow(clippy::too_many_arguments)]
fn double_row<M: AsRef<[DoubleComplex]>, S: AsRef<[DoubleComplex]>>(
    entries: Range<usize>,
    columns: &[usize],
    offset: usize,
    matrix: &[M],
    shapes: &[Shape],
    solution: &[S],
    k: usize,
    first: usize,
) -> DoubleComplex {
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("fma") {
        // SAFETY: the processor supports FMA, as detected on this line.
        return unsafe {
            double_row_fma(entries, columns, offset, matrix, shapes, solution, k, first)
        };
    }
    double_row_with::<{ cfg!(target_feature = "fma") || cfg!(target_arch = "aarch64") }, M, S>(
        entries, columns, offset, matrix, shapes, solution, k, first,
    )
}

// ---------------------------------------------------------------------------
// Numerical images of the exact data
// ---------------------------------------------------------------------------

struct NumericTerm<N> {
    coefficient: N,
    magnitude: f64,
    exponents: Vec<u16>,
}
struct NumericGroup<N> {
    pattern: usize,
    terms: Vec<NumericTerm<N>>,
}
struct NumericPolynomial<N> {
    groups: Vec<NumericGroup<N>>,
}
struct NumericFraction<N> {
    numerator: NumericPolynomial<N>,
    denominator: Option<NumericPolynomial<N>>,
}

/// Exact constants rounded once to one arithmetic. Radicands and root-free
/// letter parts are not needed here: they are restricted exactly to each
/// segment.
struct Tables<A: Arithmetic> {
    letters: Vec<NumericFraction<A::Number>>,
    /// For every entry: its letters with their rounded constants and moduli.
    constants: Vec<Vec<(usize, A::Number, f64)>>,
}

// The cached double-double tables hold plain `f64` pairs.
impl std::fmt::Debug for Tables<DoubleDouble> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Tables")
            .field("letters", &self.letters.len())
            .finish()
    }
}

fn modulus(re: &Rational, im: &Rational) -> f64 {
    re.to_f64().hypot(im.to_f64())
}

impl<A: Arithmetic> Tables<A> {
    fn polynomial(ar: A, source: &Polynomial) -> NumericPolynomial<A::Number> {
        NumericPolynomial {
            groups: source
                .groups
                .iter()
                .map(|group| NumericGroup {
                    pattern: group.pattern,
                    terms: group
                        .terms
                        .iter()
                        .map(|term| NumericTerm {
                            coefficient: ar.rational(&term.re, &term.im),
                            magnitude: modulus(&term.re, &term.im),
                            exponents: term.exponents.clone(),
                        })
                        .collect(),
                })
                .collect(),
        }
    }
    fn fraction(ar: A, source: &Fraction) -> NumericFraction<A::Number> {
        NumericFraction {
            numerator: Self::polynomial(ar, &source.numerator),
            denominator: source
                .denominator
                .as_ref()
                .map(|denominator| Self::polynomial(ar, denominator)),
        }
    }
    fn new(ar: A, kernel: &CanonicalKernel) -> Self {
        Self {
            letters: kernel
                .letters
                .iter()
                .map(|f| Self::fraction(ar, f))
                .collect(),
            constants: kernel
                .entries
                .iter()
                .map(|entry| {
                    entry
                        .letters
                        .iter()
                        .map(|(letter, re, im)| (*letter, ar.rational(re, im), modulus(re, im)))
                        .collect()
                })
                .collect(),
        }
    }
}

// ---------------------------------------------------------------------------
// Series on a line
// ---------------------------------------------------------------------------

/// Coefficients of `(center_j + l direction_j)^e` for every variable and every
/// power that occurs, truncated after `order`.
fn linear_powers<R: Ring>(
    ring: R,
    center: &[R::Number],
    direction: &[R::Number],
    max_exponents: &[u16],
    order: usize,
) -> Vec<Vec<Vec<R::Number>>> {
    center
        .iter()
        .zip(direction)
        .zip(max_exponents)
        .map(|((c, d), &max)| {
            let stationary = ring.is_zero(d);
            let mut powers = vec![vec![ring.one()]];
            for e in 1..=usize::from(max) {
                let previous = &powers[e - 1];
                let length = if stationary {
                    1
                } else {
                    (e + 1).min(order + 1)
                };
                let mut next = Vec::with_capacity(length);
                for k in 0..length {
                    let mut value = if k < previous.len() {
                        ring.mul(&previous[k], c)
                    } else {
                        ring.zero()
                    };
                    if k > 0 && k - 1 < previous.len() && !stationary {
                        value = ring.add(&value, &ring.mul(&previous[k - 1], d));
                    }
                    next.push(value);
                }
                powers.push(next);
            }
            powers
        })
        .collect()
}

/// `sum_terms coefficient * prod_j (center_j + l direction_j)^exponent_j`,
/// truncated after `order`. The result has at least one coefficient.
fn line_polynomial<'a, R: Ring>(
    ring: R,
    terms: impl Iterator<Item = (&'a R::Number, &'a [u16])>,
    powers: &[Vec<Vec<R::Number>>],
    order: usize,
) -> Vec<R::Number>
where
    R::Number: 'a,
{
    let mut result = vec![ring.zero()];
    let mut product: Vec<R::Number> = Vec::new();
    let mut scratch: Vec<R::Number> = Vec::new();
    for (coefficient, exponents) in terms {
        product.clear();
        product.push(coefficient.clone());
        for (variable, &exponent) in exponents.iter().enumerate() {
            if exponent == 0 {
                continue;
            }
            let factor = &powers[variable][usize::from(exponent)];
            if factor.len() == 1 {
                for value in &mut product {
                    *value = ring.mul(value, &factor[0]);
                }
                continue;
            }
            let length = (product.len() + factor.len() - 1).min(order + 1);
            scratch.clear();
            scratch.resize(length, ring.zero());
            for (i, a) in product.iter().enumerate() {
                for (j, b) in factor.iter().enumerate() {
                    if i + j >= length {
                        break;
                    }
                    scratch[i + j] = ring.add(&scratch[i + j], &ring.mul(a, b));
                }
            }
            std::mem::swap(&mut product, &mut scratch);
        }
        if result.len() < product.len() {
            result.resize(product.len(), ring.zero());
        }
        for (total, value) in result.iter_mut().zip(&product) {
            *total = ring.add(total, value);
        }
    }
    result
}

/// Product of two series, truncated to `length` coefficients.
fn series_product<A: Arithmetic>(
    ar: A,
    a: &[A::Number],
    b: &[A::Number],
    length: usize,
) -> Vec<A::Number> {
    let mut result = vec![ar.zero(); length];
    for (i, x) in a.iter().enumerate().take(length) {
        if ar.is_zero(x) {
            continue;
        }
        for (j, y) in b.iter().enumerate().take(length - i) {
            result[i + j] = ar.add(&result[i + j], &ar.mul(x, y));
        }
    }
    result
}

/// `numerator / denominator` to `length` coefficients; `denominator[0] != 0`.
fn series_quotient<A: Arithmetic>(
    ar: A,
    numerator: &[A::Number],
    denominator: &[A::Number],
    length: usize,
) -> Vec<A::Number> {
    let mut result = Vec::with_capacity(length);
    for n in 0..length {
        let mut value = numerator.get(n).cloned().unwrap_or_else(|| ar.zero());
        for j in 1..=n.min(denominator.len() - 1) {
            value = ar.sub(&value, &ar.mul(&denominator[j], &result[n - j]));
        }
        result.push(ar.div(&value, &denominator[0]));
    }
    result
}

/// The series `r` with `r^2 = radicand` and the given leading coefficient.
fn series_sqrt<A: Arithmetic>(
    ar: A,
    radicand: &[A::Number],
    leading: &A::Number,
    length: usize,
) -> Vec<A::Number> {
    let mut result = Vec::with_capacity(length);
    result.push(leading.clone());
    let twice = ar.times_integer(leading, 2);
    for k in 1..length {
        let mut value = radicand.get(k).cloned().unwrap_or_else(|| ar.zero());
        for j in 1..k {
            value = ar.sub(&value, &ar.mul(&result[j], &result[k - j]));
        }
        result.push(ar.div(&value, &twice));
    }
    result
}

/// Logarithmic derivative `f'/f` to `length` coefficients from `length + 1`
/// coefficients of `f`.
fn logarithmic_derivative<A: Arithmetic>(ar: A, f: &[A::Number], length: usize) -> Vec<A::Number> {
    let mut result: Vec<A::Number> = Vec::with_capacity(length);
    for k in 0..length {
        let mut value = match f.get(k + 1) {
            Some(next) => ar.times_integer(next, k + 1),
            None => ar.zero(),
        };
        for j in 1..=k.min(f.len() - 1) {
            value = ar.sub(&value, &ar.mul(&f[j], &result[k - j]));
        }
        result.push(ar.div(&value, &f[0]));
    }
    result
}

// ---------------------------------------------------------------------------
// Exact restrictions to one segment
// ---------------------------------------------------------------------------

/// Exact restriction of a polynomial in the variables alone to the segment
/// `x(l) = start + l direction`: its coefficients of `l^k`, `k = 0..=degree`.
#[derive(Clone, Debug)]
struct LinePolynomial(Vec<(Rational, Rational)>);

impl LinePolynomial {
    /// Coefficients of `p(center + unit m)` in `m`, the first `length` of them,
    /// in exact arithmetic. Both `center` and `unit` are exact rationals, so the
    /// value and every derivative at the chart center are exact before they are
    /// rounded once; differences such as `b - s - t` at a point close to the
    /// surface where they vanish lose nothing to cancellation.
    fn shifted(
        &self,
        center: &Rational,
        unit: &Rational,
        length: usize,
    ) -> Vec<(Rational, Rational)> {
        // Taylor shift by repeated synthetic division: afterwards
        // b_k = sum_{j >= k} binomial(j, k) a_j center^(j - k).
        let mut b = self.0.clone();
        let degree = b.len() - 1;
        if !center.is_zero() {
            for i in 0..degree {
                for j in (i..degree).rev() {
                    let (re, im) = (&b[j + 1].0 * center, &b[j + 1].1 * center);
                    b[j].0 = &b[j].0 + &re;
                    b[j].1 = &b[j].1 + &im;
                }
            }
        }
        b.truncate(length);
        let mut power = Rational::one();
        for coefficient in b.iter_mut().skip(1) {
            power = &power * unit;
            coefficient.0 = &coefficient.0 * &power;
            coefficient.1 = &coefficient.1 * &power;
        }
        b
    }

    /// Exact product.
    fn product(&self, other: &Self) -> Self {
        let zero = || (Rational::zero(), Rational::zero());
        let mut result = vec![zero(); self.0.len() + other.0.len() - 1];
        for (i, (a_re, a_im)) in self.0.iter().enumerate() {
            for (j, (b_re, b_im)) in other.0.iter().enumerate() {
                let target = &mut result[i + j];
                target.0 = &target.0 + &(&(a_re * b_re) - &(a_im * b_im));
                target.1 = &target.1 + &(&(a_re * b_im) + &(a_im * b_re));
            }
        }
        Self(result).trimmed()
    }

    /// Exact difference.
    fn difference(&self, other: &Self) -> Self {
        let zero = (Rational::zero(), Rational::zero());
        Self(
            (0..self.0.len().max(other.0.len()))
                .map(|k| {
                    let a = self.0.get(k).unwrap_or(&zero);
                    let b = other.0.get(k).unwrap_or(&zero);
                    (&a.0 - &b.0, &a.1 - &b.1)
                })
                .collect(),
        )
        .trimmed()
    }

    /// Without vanishing coefficients beyond the degree.
    fn trimmed(mut self) -> Self {
        while self.0.len() > 1 && Exact.is_zero(self.0.last().unwrap()) {
            self.0.pop();
        }
        self
    }
}

/// Exact restriction of `sum_terms coefficient * monomial` to a segment.
fn restrict_terms<'a>(
    terms: impl Iterator<Item = &'a Term>,
    powers: &[Vec<Vec<(Rational, Rational)>>],
) -> LinePolynomial {
    let terms = terms
        .map(|term| {
            (
                (term.re.clone(), term.im.clone()),
                term.exponents.as_slice(),
            )
        })
        .collect::<Vec<_>>();
    LinePolynomial(line_polynomial(
        Exact,
        terms.iter().map(|(c, e)| (c, *e)),
        powers,
        usize::MAX - 1,
    ))
    .trimmed()
}

/// Exact restrictions of the parts of a conjugate-shaped letter part.
#[derive(Debug)]
struct ConjugateLines {
    p: LinePolynomial,
    q: LinePolynomial,
    /// `P^2 - Q^2 m^2`.
    norm: LinePolynomial,
}

/// One numerator or denominator of a letter on one segment.
#[derive(Debug)]
enum LinePart<'a> {
    /// Without registered roots: its exact restriction.
    Exact(LinePolynomial),
    /// `P + Q m` with `P` and `Q` free of roots and `m` a product of distinct
    /// registered roots whose radicands are polynomials, so that the norm
    /// `N = (P + Q m)(P - Q m) = P^2 - Q^2 m^2` is free of roots. Evaluated
    /// numerically unless `P` and `Q m` cancel; then from the exact
    /// restrictions of `P`, `Q` and `N`, built on first use.
    Conjugate {
        p: &'a [Term],
        q: &'a [Term],
        /// Index of `m` in the kernel's root monomials.
        pattern: usize,
        lines: std::cell::OnceCell<ConjugateLines>,
    },
    /// Any other polynomial with registered roots: evaluated numerically.
    Numerical,
}

/// Exact restrictions to one segment of every polynomial without root
/// generators: all radicands, and the numerators and denominators of the
/// root-free letters; and, on first use, of the parts of conjugate-shaped
/// letter parts.
#[derive(Debug)]
struct ExactLine<'a> {
    powers: Vec<Vec<Vec<(Rational, Rational)>>>,
    radicands: Vec<(LinePolynomial, Option<LinePolynomial>)>,
    letters: Vec<(LinePart<'a>, Option<LinePart<'a>>)>,
}

impl<'a> ExactLine<'a> {
    fn new(kernel: &'a CanonicalKernel, powers: Vec<Vec<Vec<(Rational, Rational)>>>) -> Self {
        let restrict = |polynomial: &Polynomial| {
            restrict_terms(
                polynomial.groups.iter().flat_map(|group| &group.terms),
                &powers,
            )
        };
        let part = |polynomial: &'a Polynomial| -> LinePart<'a> {
            if polynomial.groups.iter().all(|group| group.pattern == 0) {
                return LinePart::Exact(restrict(polynomial));
            }
            if let [p, q] = &polynomial.groups[..]
                && p.pattern == 0
                && kernel.patterns[q.pattern].iter().all(|&(root, power)| {
                    power == 1 && kernel.radicands[root].denominator.is_none()
                })
            {
                return LinePart::Conjugate {
                    p: &p.terms,
                    q: &q.terms,
                    pattern: q.pattern,
                    lines: std::cell::OnceCell::new(),
                };
            }
            LinePart::Numerical
        };
        let radicands = kernel
            .radicands
            .iter()
            .map(|radicand| {
                (
                    restrict(&radicand.numerator),
                    radicand.denominator.as_ref().map(restrict),
                )
            })
            .collect();
        let letters = kernel
            .letters
            .iter()
            .map(|letter| {
                (
                    part(&letter.numerator),
                    letter.denominator.as_ref().map(part),
                )
            })
            .collect();
        Self {
            powers,
            radicands,
            letters,
        }
    }

    /// The exact restrictions of `P`, `Q` and `P^2 - Q^2 m^2` of a
    /// conjugate-shaped part.
    fn conjugate<'s>(
        &'s self,
        kernel: &CanonicalKernel,
        p: &[Term],
        q: &[Term],
        pattern: usize,
        lines: &'s std::cell::OnceCell<ConjugateLines>,
    ) -> &'s ConjugateLines {
        lines.get_or_init(|| {
            let p = restrict_terms(p.iter(), &self.powers);
            let q = restrict_terms(q.iter(), &self.powers);
            let mut square = q.product(&q);
            for &(root, _) in &kernel.patterns[pattern] {
                square = square.product(&self.radicands[root].0);
            }
            let norm = p.product(&p).difference(&square);
            ConjugateLines { p, q, norm }
        })
    }
}

/// Series of the registered roots and of every `dlog(letter)/dl` at one center.
struct Connection<A: Arithmetic> {
    /// Root series with `order + 1` coefficients each.
    roots: Vec<Vec<A::Number>>,
    /// `dlog(letter)/dl` with `order` coefficients for every kept letter.
    letters: Vec<Vec<A::Number>>,
    /// Estimated absolute rounding error of each letter's leading coefficient.
    letter_errors: Vec<f64>,
}

impl CanonicalKernel {
    /// Evaluate one polynomial in variables and roots as a series in `l`.
    /// Returns the series and the sum of the moduli of its leading terms.
    fn polynomial_series<A: Arithmetic>(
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
                    term.exponents
                        .iter()
                        .zip(center_moduli)
                        .fold(term.magnitude, |product, (&e, modulus)| {
                            product * modulus.powi(i32::from(e))
                        })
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
                scale += leading * ar.magnitude(&roots[0]);
            }
        }
        (result, scale)
    }

    /// Series of every radicand at the exact chart center `parameter` in the
    /// chart variable `m = (l - parameter) / unit`, from its exact restriction
    /// to the segment, rounded once.
    fn radicand_series<A: Arithmetic>(
        &self,
        ar: A,
        exact: &ExactLine<'_>,
        parameter: &Rational,
        unit: &Rational,
        order: usize,
    ) -> Result<Vec<Vec<A::Number>>> {
        let round = |polynomial: &LinePolynomial| -> Vec<A::Number> {
            let mut series = polynomial
                .shifted(parameter, unit, order + 1)
                .iter()
                .map(|(re, im)| ar.rational(re, im))
                .collect::<Vec<_>>();
            series.resize(order + 1, ar.zero());
            series
        };
        exact
            .radicands
            .iter()
            .map(|(numerator, denominator)| {
                let numerator = round(numerator);
                let Some(denominator) = denominator else {
                    return Ok(numerator);
                };
                let denominator = round(denominator);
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
    fn connection<A: Arithmetic>(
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
        let numerical = exact
            .letters
            .iter()
            .flat_map(|(numerator, denominator)| std::iter::once(numerator).chain(denominator))
            .any(|part| !matches!(part, LinePart::Exact(_)));
        let (powers, center_moduli) = if numerical {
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
        let epsilon = ar.epsilon();
        let round = |polynomial: &LinePolynomial| -> Vec<A::Number> {
            let mut series = polynomial
                .shifted(parameter, unit, order + 1)
                .iter()
                .map(|(re, im)| ar.rational(re, im))
                .collect::<Vec<_>>();
            series.resize(order + 1, ar.zero());
            series
        };
        // `dlog` of one letter part and its rounding estimate, from its series
        // and the sum `scale` of the moduli of the terms of its value.
        let logarithm = |series: Vec<A::Number>, scale: f64| -> Result<(Vec<A::Number>, f64)> {
            let leading = ar.magnitude(&series[0]);
            if !(leading > 0.0) || !leading.is_finite() {
                return Err(Error::Numerical(
                    "chart center lies on a singular point of a canonical letter".into(),
                ));
            }
            let derivative = logarithmic_derivative(ar, &series, order);
            // Cancellation in the letter value limits both it and its
            // derivative to `scale / leading` rounding units.
            let slope = series.get(1).map_or(0.0, |next| ar.magnitude(next)) / leading;
            let error = 4.0 * epsilon * (scale / leading) * slope.max(ar.magnitude(&derivative[0]));
            Ok((derivative, error))
        };
        let part = |polynomial: &NumericPolynomial<A::Number>,
                    line: &LinePart<'_>|
         -> Result<(Vec<A::Number>, f64)> {
            let (p, q, pattern, lines) = match line {
                LinePart::Exact(line) => {
                    // Correctly rounded: no cancellation to account for.
                    let series = round(line);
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
            if let Ok((derivative, error)) = logarithm(series, scale)
                && error <= rounding_limit
            {
                return Ok((derivative, error));
            }
            // The terms cancel beyond what the budget allows, or the value
            // rounds to zero. Round P and Q from their exact restrictions,
            // and if P and Q m still cancel, use
            // dlog(P + Q m) = dlog(P^2 - Q^2 m^2) - dlog(P - Q m)
            // with the norm exact and P - Q m free of cancellation.
            let lines = exact.conjugate(self, p, q, pattern, lines);
            let p = round(&lines.p);
            let q_m = series_product(ar, &round(&lines.q), &patterns[pattern], order + 1);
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
            let norm = round(&lines.norm);
            let norm_scale = ar.magnitude(&norm[0]);
            let (mut derivative, norm_error) = logarithm(norm, norm_scale)?;
            let (conjugate, conjugate_error) = logarithm(difference, scale)?;
            for (value, subtrahend) in derivative.iter_mut().zip(&conjugate) {
                *value = ar.sub(value, subtrahend);
            }
            Ok((derivative, norm_error + conjugate_error))
        };
        let mut letters = Vec::with_capacity(tables.letters.len());
        let mut letter_errors = Vec::with_capacity(tables.letters.len());
        for (letter, parts) in tables.letters.iter().zip(&exact.letters) {
            let (mut series, mut error) = part(&letter.numerator, &parts.0)?;
            if let (Some(denominator), Some(line)) = (&letter.denominator, &parts.1) {
                let (other, other_error) = part(denominator, line)?;
                for (value, subtrahend) in series.iter_mut().zip(&other) {
                    *value = ar.sub(value, subtrahend);
                }
                error += other_error;
            }
            letters.push(series);
            letter_errors.push(error);
        }
        Ok(Connection {
            roots,
            letters,
            letter_errors,
        })
    }
}

/// `sum_k series[k] * h^k` and the same for the derivative, by Horner's rule.
fn horner<A: Arithmetic>(ar: A, series: &[A::Number], h: &A::Number) -> (A::Number, A::Number) {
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

// ---------------------------------------------------------------------------
// Singular points
// ---------------------------------------------------------------------------

/// Singular parameters of one line, as binary64 pairs for step selection.
struct Singularities {
    points: Vec<(f64, f64)>,
}

impl Singularities {
    fn radius(&self, center: f64) -> f64 {
        self.points
            .iter()
            .map(|&(re, im)| (re - center).hypot(im))
            .fold(f64::INFINITY, f64::min)
    }
}

impl CanonicalKernel {
    /// Zeros in the line parameter of every singular polynomial. A zero on the
    /// closed segment rejects the path.
    fn singularities(
        &self,
        start: &[Rational],
        direction: &[Rational],
        digits: u32,
        context: &RunContext,
    ) -> Result<Singularities> {
        let exact_start = start
            .iter()
            .map(|x| (x.clone(), Rational::zero()))
            .collect::<Vec<_>>();
        let exact_direction = direction
            .iter()
            .map(|x| (x.clone(), Rational::zero()))
            .collect::<Vec<_>>();
        let powers = linear_powers(
            Exact,
            &exact_start,
            &exact_direction,
            &self.max_exponents,
            usize::MAX - 1,
        );
        let variable = symbol!("symbolica_amflow::canonical_kernel_parameter");
        let on_path = || {
            Error::Unsupported(
                "straight path meets a singular point of the canonical connection; use explicit prescribed physical transport".into(),
            )
        };
        let mut points = Vec::new();
        for polynomial in &self.singular {
            context.cancellation.check()?;
            let coefficients = polynomial
                .groups
                .iter()
                .flat_map(|group| &group.terms)
                .map(|term| {
                    (
                        (term.re.clone(), term.im.clone()),
                        term.exponents.as_slice(),
                    )
                })
                .collect::<Vec<_>>();
            let mut line = line_polynomial(
                Exact,
                coefficients.iter().map(|(c, e)| (c, *e)),
                &powers,
                usize::MAX - 1,
            );
            while line.len() > 1 && Exact.is_zero(line.last().unwrap()) {
                line.pop();
            }
            if Exact.is_zero(&line[0]) && line.len() == 1 {
                return Err(Error::InvalidInput(
                    "straight path lies identically on a singular surface of the canonical connection".into(),
                ));
            }
            // Both ends are tested exactly: the start is the constant term and
            // the destination the sum of all coefficients.
            let at_destination = line.iter().fold(Exact.zero(), |sum, coefficient| {
                Exact.add(&sum, coefficient)
            });
            if Exact.is_zero(&line[0]) || Exact.is_zero(&at_destination) {
                return Err(on_path());
            }
            match line.len() {
                1 => {}
                2 if line.iter().all(|c| c.1.is_zero()) => {
                    // Exact rational zero: decide the segment test exactly.
                    let zero = -(&line[0].0 / &line[1].0);
                    if !zero.is_negative() && zero <= Rational::one() {
                        return Err(on_path());
                    }
                    points.push((zero.to_f64(), 0.0));
                }
                3 if line.iter().all(|c| c.1.is_zero()) => {
                    // Real quadratic: its discriminant and its values at both
                    // ends decide the segment test exactly.
                    let (c, b, a) = (&line[0].0, &line[1].0, &line[2].0);
                    let discriminant = &(b * b) - &(&Rational::from(4) * &(a * c));
                    let (a_value, b_value) = (a.to_f64(), b.to_f64());
                    if discriminant.is_negative() {
                        let re = -b_value / (2.0 * a_value);
                        let im = (-discriminant.to_f64()).sqrt() / (2.0 * a_value.abs());
                        points.push((re, im));
                        points.push((re, -im));
                    } else {
                        // The ends are nonzero. A sign change brackets one
                        // zero; otherwise both zeros lie inside exactly when
                        // the vertex does and the ends have the sign of `a`.
                        let vertex = -(b / &(&Rational::from(2) * a));
                        let vertex_inside = !vertex.is_negative() && vertex <= Rational::one();
                        if c.is_negative() != at_destination.0.is_negative()
                            || (vertex_inside && c.is_negative() == a.is_negative())
                        {
                            return Err(on_path());
                        }
                        // Stable binary64 zeros for the step selection.
                        let root = discriminant.to_f64().sqrt();
                        let q = -0.5 * (b_value + root.copysign(b_value));
                        points.push((q / a_value, 0.0));
                        if q != 0.0 {
                            points.push((c.to_f64() / q, 0.0));
                        }
                    }
                }
                _ => {
                    let mut found = None;
                    let mut last = None;
                    for bits in [128_u32, 256, 512] {
                        let p = Precision { bits };
                        let numeric = line
                            .iter()
                            .map(|(re, im)| Ring::rational(p, re, im))
                            .collect::<Vec<_>>();
                        match crate::ode::polynomial_roots(p, &numeric, variable) {
                            Ok(zeros) => {
                                found = Some((p, zeros));
                                break;
                            }
                            Err(error) => last = Some(error),
                        }
                    }
                    let Some((p, zeros)) = found else {
                        return Err(last.unwrap_or_else(|| {
                            Error::Numerical("singular points of the path are unresolved".into())
                        }));
                    };
                    let tolerance = p.tolerance(digits.saturating_add(8).min(p.bits / 4));
                    for zero in zeros {
                        if zero.re >= p.real(0)
                            && zero.re <= p.real(1)
                            && p.norm(&C::new(p.real(0), zero.im.clone())) <= tolerance
                        {
                            return Err(on_path());
                        }
                        points.push((zero.re.to_f64(), zero.im.to_f64()));
                    }
                }
            }
        }
        Ok(Singularities { points })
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
    /// Exact real rational coordinates of the boundary point.
    pub source: &'a BTreeMap<Symbol, Atom>,
    /// Exact real rational coordinates of the destination.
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
}

/// What one kernel transport did and how its error estimate is composed.
#[derive(Clone, Debug, Default)]
#[non_exhaustive]
pub struct KernelDiagnostics {
    /// Accepted charts.
    pub steps: usize,
    /// Step proposals that failed the local error budget.
    pub rejected_steps: usize,
    /// Working precision of the accepted run, in bits per real component.
    pub working_bits: u32,
    /// Decimal digits of the local error budget of the accepted run:
    /// `digits + guard_digits`, or fewer after a double-double run was
    /// repeated with a relaxed budget.
    pub budget_digits: u32,
    /// Largest Taylor order of any chart.
    pub series_order: usize,
    /// Largest ratio of a step to the distance of the nearest singular point.
    pub largest_step_ratio: f64,
    /// Weighted integrated norm of the connection along the path.
    pub integrated_norm: f64,
    /// Weighted bound on the growth of an error along the path, from that
    /// norm. The reported errors use the componentwise bound where it is
    /// smaller.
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
    /// rounding alone exceeded the requested budget, before this run.
    pub budget_relaxations: usize,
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
    /// Precision of the returned numbers in bits.
    pub working_bits: u32,
    /// Steps, orders and the composition of the error estimate.
    pub diagnostics: KernelDiagnostics,
}

/// Round a step down to 24 significant bits so that exact chart centers keep
/// short binary expansions.
fn round_step(step: f64) -> f64 {
    if !(step > 0.0) || !step.is_finite() {
        return step;
    }
    let unit = 2.0_f64.powi(step.log2().floor() as i32 - 23);
    (step / unit).floor() * unit
}

fn exact_f64(value: f64) -> Result<Rational> {
    Rational::try_from(value).map_err(|message| Error::Numerical(message.into()))
}

/// `sum_{n < count} x^n / n!`: growth bound of a connection whose products of
/// `count` factors vanish, as in the checked interface.
fn dyson(integral: f64, count: usize) -> f64 {
    let mut term = 1.0;
    let mut sum = 1.0;
    for n in 1..count {
        term *= integral / n as f64;
        sum += term;
    }
    sum
}

struct Accepted<A: Arithmetic> {
    values: Vec<A::Number>,
    roots: Vec<A::Number>,
    truncation: f64,
    rounding: f64,
    integrated_norm: f64,
    /// Rounding of the final polynomial evaluation, per component.
    evaluation: Vec<f64>,
    /// Local error estimate of this step, per component.
    local: Vec<f64>,
    /// Integral over the step of the modulus of every connection entry.
    entry_integrals: Vec<f64>,
}

struct Run<'a, A: Arithmetic> {
    kernel: &'a CanonicalKernel,
    ar: A,
    tables: &'a Tables<A>,
    exact: &'a ExactLine<'a>,
    count: usize,
    start: &'a [Rational],
    direction: &'a [Rational],
    weights: &'a [f64],
    singularities: &'a Singularities,
    /// Local error budget on the scale `max(1, |value|)`.
    budget: f64,
    max_order: usize,
    /// Largest local rounding estimate, relative to the budget's scale, of a
    /// chart that rounding alone kept from its budget.
    rounding_floor: &'a std::cell::Cell<f64>,
}

/// Maximum of two error accounts that keeps a NaN instead of dropping it.
fn nan_max(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else {
        a.max(b)
    }
}

impl<A: Arithmetic> Run<'_, A> {
    fn point(&self, parameter: &Rational) -> Vec<A::Number> {
        let zero = Rational::zero();
        self.start
            .iter()
            .zip(self.direction)
            .map(|(x, d)| self.ar.rational(&(x + &(parameter * d)), &zero))
            .collect()
    }

    /// The segment direction times the chart unit, rounded once.
    fn scaled_direction(&self, unit: &Rational) -> Vec<A::Number> {
        let zero = Rational::zero();
        self.direction
            .iter()
            .map(|d| self.ar.rational(&(d * unit), &zero))
            .collect()
    }

    /// Connection matrix entries at one exact point, from the exact letters,
    /// in the chart variable of `unit`.
    fn matrix_at(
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
    fn step(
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
                        value += entry_integrals[index] * bound[(e - 1) * n + self.columns[index]];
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
    /// `digits + guard_digits + arithmetic_guard_digits` fits it and replaced
    /// by MPFR arithmetic otherwise. When rounding alone exceeds the local
    /// budget of a chart, the run is first repeated in double-double
    /// arithmetic with a budget one digit above the rounding estimate, as
    /// long as that budget keeps at least one guard digit beyond `digits`, and
    /// only then escalated to MPFR. A relaxed run whose estimate misses
    /// `digits` is escalated too, unless the inherited boundary error alone,
    /// propagated along the path, already misses them: no working precision
    /// changes that share, so the call fails at once. The call fails with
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
            self.singularities(&start, &direction, options.digits, context)?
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
        if local_digits.saturating_add(options.arithmetic_guard_digits) <= DOUBLE_DOUBLE_DIGITS {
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
                    // path, already misses the requested digits: no working
                    // precision can meet them, so none is tried.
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
        let weights = values
            .iter()
            .map(|value| ar.magnitude(value).max(1.0))
            .collect::<Vec<_>>();
        if weights.iter().any(|weight| !weight.is_finite()) {
            return Err(Error::InvalidInput(
                "nonfinite canonical kernel boundary".into(),
            ));
        }
        let mut inherited = request
            .errors
            .iter()
            .flatten()
            .zip(&weights)
            .map(|(error, weight)| error.to_f64() / weight)
            .fold(0.0_f64, f64::max);
        if !(inherited >= 0.0) || !inherited.is_finite() {
            return Err(Error::InvalidInput(
                "canonical kernel boundary errors must be finite and nonnegative".into(),
            ));
        }
        // Unless the boundary's errors are complete per coefficient, as the
        // kernel's own are, no coefficient is taken to be better known than
        // the boundary's claimed digits: the checked interface adds the same
        // floor to inherited errors.
        let floor = if request.errors_are_complete {
            0.0
        } else {
            10.0_f64.powi(-(request.verified_digits as i32))
        };
        inherited += floor;
        // Componentwise bounds, with and without the inherited error, with
        // the same floor as the weighted bound.
        let mut componentwise = request
            .errors
            .iter()
            .flatten()
            .zip(&weights)
            .map(|(error, weight)| error.to_f64() + floor * weight)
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
            budget: 10.0_f64.powi(-(budget_digits as i32)),
            max_order: options.series_order,
            rounding_floor: &feedback.rounding_floor,
        };
        let one = Rational::one();
        // Roots on the requested sheets at the boundary point.
        let mut signs = Vec::with_capacity(self.roots.len());
        if let Some(germ) = request.germ {
            for (root, radicand) in self
                .roots
                .iter()
                .zip(self.radicand_series(ar, exact, &zero, &one, 0)?)
            {
                let principal = ar.principal_sqrt(&radicand[0])?;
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
            values = accepted.values;
            signs = accepted.roots;
            evaluation = accepted.evaluation;
            center = next;
        }
        // Two bounds on the growth of the local and inherited errors. The
        // weighted one is the scalar Dyson bound of the checked interface for
        // the whole path; the last evaluation rounding is not propagated any
        // further. The componentwise one follows the sparse connection and is
        // usually much smaller on long paths. The smaller of the two is
        // reported for each coefficient.
        let amplification = dyson(diagnostics.integrated_norm, count);
        diagnostics.amplification = amplification;
        let local = diagnostics.truncation_error + diagnostics.rounding_error;
        let germ = if self.roots.is_empty() {
            None
        } else {
            // Compare the continued roots with the principal roots at the
            // exact destination.
            let mut sheets = BTreeMap::new();
            for ((root, radicand), value) in self
                .roots
                .iter()
                .zip(self.radicand_series(ar, exact, &one, &one, 0)?)
                .zip(&signs)
            {
                let principal = ar.principal_sqrt(&radicand[0])?;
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
                let weighted = weights[index] * amplification * local + evaluation[index];
                let transport = weighted.min(componentwise_transport[index]);
                let total = (weighted + weights[index] * amplification * inherited)
                    .min(componentwise[index]);
                if !total.is_finite() {
                    return Err(nonfinite_account());
                }
                let scale = ar.magnitude(value).max(1.0);
                worst = worst.max(total / scale);
                // The part of `total` that the inherited error alone accounts
                // for: the componentwise propagation is linear, so its share
                // is the difference of the bounds with and without it.
                let inherited_part = (weights[index] * amplification * inherited)
                    .min(componentwise[index] - componentwise_transport[index]);
                worst_inherited = worst_inherited.max(inherited_part / scale);
                row.push(ar.export(value, bits));
                // Round the binary64 estimates upward when widening them.
                error_row.push(Float::with_val(bits, total * (1.0 + 4.0 * f64::EPSILON)));
                transport_row.push(Float::with_val(
                    bits,
                    transport * (1.0 + 4.0 * f64::EPSILON),
                ));
            }
            coefficients.push(row);
            errors.push(error_row);
            transport_errors.push(transport_row);
        }
        feedback.inherited.set(worst_inherited);
        if !(worst <= 10.0_f64.powi(-(options.digits as i32))) {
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::algebraic::SquareRoot;

    fn atom(text: &str) -> Atom {
        Atom::parse(text, "canonical_kernel_tests", Default::default()).unwrap()
    }
    fn symbol(text: &str) -> Symbol {
        match atom(text).as_view() {
            AtomView::Var(v) => v.get_symbol(),
            _ => unreachable!(),
        }
    }

    #[test]
    fn series_helpers_match_closed_forms() {
        for bits in [0_u32, 200] {
            fn check<A: Arithmetic>(ar: A, tolerance: f64) {
                let r = |n: i64, d: i64| ar.rational(&Rational::from((n, d)), &Rational::zero());
                // sqrt(1 + x) = 1 + x/2 - x^2/8 + x^3/16 - 5 x^4/128
                let root = series_sqrt(ar, &[r(1, 1), r(1, 1)], &r(1, 1), 5);
                for (value, expected) in
                    root.iter()
                        .zip([r(1, 1), r(1, 2), r(-1, 8), r(1, 16), r(-5, 128)])
                {
                    assert!(ar.magnitude(&ar.sub(value, &expected)) < tolerance);
                }
                // d/dx log(1 + 2 x) = 2 - 4 x + 8 x^2 - 16 x^3
                let dlog = logarithmic_derivative(ar, &[r(1, 1), r(2, 1)], 4);
                for (value, expected) in dlog.iter().zip([r(2, 1), r(-4, 1), r(8, 1), r(-16, 1)]) {
                    assert!(ar.magnitude(&ar.sub(value, &expected)) < tolerance);
                }
                // (1 + x) / (1 - x) = 1 + 2 x + 2 x^2 + ...
                let quotient = series_quotient(ar, &[r(1, 1), r(1, 1)], &[r(1, 1), r(-1, 1)], 4);
                for (value, expected) in quotient.iter().zip([r(1, 1), r(2, 1), r(2, 1), r(2, 1)]) {
                    assert!(ar.magnitude(&ar.sub(value, &expected)) < tolerance);
                }
                let (value, derivative) = horner(ar, &[r(1, 1), r(2, 1), r(3, 1)], &r(1, 2));
                assert!(ar.magnitude(&ar.sub(&value, &r(11, 4))) < tolerance);
                assert!(ar.magnitude(&ar.sub(&derivative, &r(5, 1))) < tolerance);
                let a = [r(1, 1), r(2, 1), r(3, 1)];
                let b = [r(4, 1), r(5, 1), r(6, 1)];
                let shape = ar.shape(&a);
                assert!(
                    ar.magnitude(&ar.sub(&ar.convolution(&a, shape, &b, 2, 0), &r(28, 1)))
                        < tolerance
                );
                assert!(
                    ar.magnitude(&ar.sub(&ar.convolution(&a, shape, &b, 2, 1), &r(22, 1)))
                        < tolerance
                );
            }
            if bits == 0 {
                check(DoubleDouble, 1e-30);
            } else {
                check(Precision { bits }, 1e-55);
            }
        }
    }

    #[test]
    fn double_double_square_root_follows_the_principal_convention() {
        let ar = DoubleDouble;
        let value = |re: f64, im: f64| DoubleComplex {
            re: DoubleFloat::from(re),
            im: DoubleFloat::from(im),
        };
        let root = ar.principal_sqrt(&value(-4.0, 0.0)).unwrap();
        assert_eq!((root.re.to_f64(), root.im.to_f64()), (0.0, 2.0));
        for (re, im) in [(3.0, 4.0), (-3.0, 4.0), (-3.0, -4.0), (3.0, -4.0)] {
            let root = ar.principal_sqrt(&value(re, im)).unwrap();
            assert!(root.re.to_f64() > 0.0);
            let square = ar.mul(&root, &root);
            assert!(ar.magnitude(&ar.sub(&square, &value(re, im))) < 1e-30);
        }
        assert!(ar.principal_sqrt(&value(0.0, 0.0)).is_err());
    }

    #[test]
    fn double_double_dot_products_match_multiprecision_for_every_shape() {
        let p = Precision { bits: 400 };
        let ar = DoubleDouble;
        // Deterministic values with full 106-bit mantissas and mixed signs.
        let value = |seed: u64, zero: bool| {
            if zero {
                return DoubleFloat::from(0.0);
            }
            let x = (seed as f64 * 0.618_033_988_749_894_9).fract() - 0.5;
            DoubleFloat::from(x) / DoubleFloat::from(3.0) + DoubleFloat::from(x * 1e-17)
        };
        for (shape, real_zero, imaginary_zero) in [
            (Shape::Real, false, true),
            (Shape::Imaginary, true, false),
            (Shape::Complex, false, false),
        ] {
            let a = (0..37)
                .map(|i| DoubleComplex {
                    re: value(3 * i + 1, real_zero),
                    im: value(5 * i + 2, imaginary_zero),
                })
                .collect::<Vec<_>>();
            let b = (0..37)
                .map(|i| DoubleComplex {
                    re: value(7 * i + 3, false),
                    im: value(11 * i + 4, false),
                })
                .collect::<Vec<_>>();
            assert_eq!(ar.shape(&a), shape);
            let mut expected = Ring::zero(p);
            let mut scale = 0.0;
            for l in 0..a.len() {
                let x = ar.export(&a[l], 400);
                let y = ar.export(&b[a.len() - 1 - l], 400);
                expected = Ring::add(p, &expected, &Ring::mul(p, &x, &y));
                scale += ar.magnitude(&a[l]) * ar.magnitude(&b[a.len() - 1 - l]);
            }
            // Dispatched, portable and fused variants agree with MPFR.
            let k = a.len() - 1;
            let (matrix, shapes, solution) = ([a.as_slice()], [shape], [b.as_slice()]);
            let mut results = vec![
                ar.convolution(&a, shape, &b, k, 0),
                double_row_with::<false, _, _>(0..1, &[0], 0, &matrix, &shapes, &solution, k, 0),
            ];
            #[cfg(target_arch = "x86_64")]
            if std::arch::is_x86_feature_detected!("fma") {
                // SAFETY: guarded by the runtime detection above.
                results.push(unsafe {
                    double_row_fma(0..1, &[0], 0, &matrix, &shapes, &solution, k, 0)
                });
            }
            for result in results {
                let error = p.norm(&p.sub(&ar.export(&result, 400), &expected)).to_f64();
                assert!(error <= 64.0 * ar.epsilon() * scale, "{shape:?}: {error:e}");
                assert!(error <= 1e-29 * scale, "{shape:?}: {error:e}");
            }
        }
    }

    #[test]
    fn singular_points_of_a_line_are_decided_exactly_at_low_degree() {
        let kernel_of = |letter: &str| {
            CanonicalKernel::new(
                &CanonicalAlgebraicSystem::new(
                    symbol("eps"),
                    &[symbol("x"), symbol("y")],
                    &[atom(letter)],
                    &[vec![vec![Atom::one()]]],
                    vec![],
                )
                .unwrap(),
            )
            .unwrap()
        };
        let line = |kernel: &CanonicalKernel, from: [(i64, i64); 2], to: [(i64, i64); 2]| {
            let start = from.map(Rational::from);
            let direction = [0, 1].map(|i| &Rational::from(to[i]) - &start[i]);
            kernel.singularities(&start, &direction, 20, &RunContext::default())
        };
        let has = |points: &Singularities, re: f64, im: f64| {
            points
                .points
                .iter()
                .any(|&(a, b)| (a - re).abs() < 1e-12 && (b - im).abs() < 1e-12)
        };
        // A circle of radius sqrt(2): real zeros of a quadratic.
        let circle = kernel_of("x^2 + y^2 - 2");
        let inside = line(&circle, [(1, 2), (1, 2)], [(3, 4), (1, 2)]).unwrap();
        // 1/2 + l/4 = +-sqrt(7)/2
        assert!(has(&inside, 2.0 * 7.0_f64.sqrt() - 2.0, 0.0));
        assert!(has(&inside, -2.0 * 7.0_f64.sqrt() - 2.0, 0.0));
        assert!((inside.radius(0.0) - (2.0 * 7.0_f64.sqrt() - 2.0)).abs() < 1e-12);
        // One zero between the ends: the end values change sign.
        assert!(matches!(
            line(&circle, [(1, 2), (1, 2)], [(2, 1), (1, 2)]),
            Err(Error::Unsupported(_))
        ));
        // Both zeros between the ends: equal signs, vertex inside.
        assert!(matches!(
            line(&circle, [(-2, 1), (1, 2)], [(2, 1), (1, 2)]),
            Err(Error::Unsupported(_))
        ));
        // Both zeros before the start.
        let outside = line(&circle, [(2, 1), (1, 2)], [(3, 1), (1, 2)]).unwrap();
        assert!(has(&outside, 7.0_f64.sqrt() / 2.0 - 2.0, 0.0));
        // A tangent line: an exact double zero on the segment.
        assert!(matches!(
            line(
                &kernel_of("x^2 - y + 1"),
                [(-1, 1), (1, 1)],
                [(1, 1), (1, 1)]
            ),
            Err(Error::Unsupported(_))
        ));
        // Complex conjugate zeros never obstruct a real segment.
        let complex = line(
            &kernel_of("x^2 + y^2 + 1"),
            [(0, 1), (0, 1)],
            [(1, 1), (0, 1)],
        )
        .unwrap();
        assert!(has(&complex, 0.0, 1.0) && has(&complex, 0.0, -1.0));
        // Linear factors are exact rational zeros.
        let linear = kernel_of("x");
        assert!(matches!(
            line(&linear, [(1, 1), (0, 1)], [(-1, 1), (0, 1)]),
            Err(Error::Unsupported(_))
        ));
        assert!(matches!(
            line(&linear, [(0, 1), (1, 1)], [(1, 1), (1, 1)]),
            Err(Error::Unsupported(_))
        ));
        assert!(matches!(
            line(&linear, [(1, 1), (1, 1)], [(0, 1), (1, 1)]),
            Err(Error::Unsupported(_))
        ));
        assert!(has(
            &line(&linear, [(1, 1), (0, 1)], [(2, 1), (0, 1)]).unwrap(),
            -1.0,
            0.0
        ));
        // Higher degrees use the checked numerical root finder.
        let cubic = kernel_of("x^3 - 2");
        assert!(matches!(
            line(&cubic, [(0, 1), (0, 1)], [(2, 1), (0, 1)]),
            Err(Error::Unsupported(_))
        ));
        let free = line(&cubic, [(0, 1), (0, 1)], [(1, 1), (0, 1)]).unwrap();
        assert!((free.radius(0.0) - 2.0_f64.cbrt()).abs() < 1e-12);
        // A path inside a singular surface is not a transport problem.
        assert!(matches!(
            line(&kernel_of("x - y"), [(1, 1), (1, 1)], [(2, 1), (2, 1)]),
            Err(Error::InvalidInput(_))
        ));
    }

    #[test]
    fn exact_data_keeps_letters_roots_and_singular_factors() {
        let system = CanonicalAlgebraicSystem::new(
            symbol("eps"),
            &[symbol("x"), symbol("y")],
            &[atom("x"), atom("(1+r)/(1-r)"), atom("x+y")],
            &[
                vec![vec![atom("1"), atom("0")], vec![atom("0"), atom("0")]],
                vec![vec![atom("0"), atom("0")], vec![atom("2"), atom("0")]],
                vec![vec![atom("0"), atom("0")], vec![atom("0"), atom("0")]],
            ],
            vec![SquareRoot {
                symbol: symbol("r"),
                radicand: atom("1+x*y"),
            }],
        )
        .unwrap();
        let kernel = CanonicalKernel::new(&system).unwrap();
        assert_eq!(kernel.dimension(), 2);
        // The letter with a zero matrix is not evaluated, but still restricts
        // the domain.
        assert_eq!(kernel.letter_count(), 2);
        assert_eq!(kernel.nonzero_entries(), 2);
        assert_eq!(kernel.patterns, vec![vec![], vec![(0, 1)]]);
        assert!(kernel.letters[1].denominator.is_some());
        // x, x + y, 1 + x y, and the norm x y of 1 +- r.
        assert!(kernel.singular_polynomials() >= 3);
    }

    #[test]
    fn exact_restrictions_shift_and_scale_without_rounding() {
        let r = |n: i64, d: i64| Rational::from((n, d));
        // p(l) = 2 - 3 l + l^3 + i (1 + l^2) at center 1/2 in m = (l - 1/2) / (1/8):
        // p(1/2 + m/8) = 5/8 + i 5/4 + (-9/4 + i 1) m/8 + (3/2 + i) m^2/64 + m^3/512.
        let p = LinePolynomial(vec![
            (r(2, 1), r(1, 1)),
            (r(-3, 1), r(0, 1)),
            (r(0, 1), r(1, 1)),
            (r(1, 1), r(0, 1)),
        ]);
        let shifted = p.shifted(&r(1, 2), &r(1, 8), 4);
        let expected = [
            (r(5, 8), r(5, 4)),
            (r(-9, 32), r(1, 8)),
            (r(3, 128), r(1, 64)),
            (r(1, 512), r(0, 1)),
        ];
        assert_eq!(shifted, expected);
        assert_eq!(p.shifted(&r(1, 2), &r(1, 8), 2), expected[..2]);
        // A center close to a zero keeps the small value exactly: for
        // u = 1000 - x - y on x = 600, y = 399 + l, u(1 - 10^-12) = 10^-12.
        let u = LinePolynomial(vec![(r(1, 1), r(0, 1)), (r(-1, 1), r(0, 1))]);
        let tiny = r(1, 1_000_000_000_000);
        let near = u.shifted(&(&Rational::one() - &tiny), &r(1, 1), 1);
        assert_eq!(near[0], (tiny, r(0, 1)));
    }

    #[test]
    fn conjugate_letter_parts_get_exact_norms_on_a_segment() {
        let r = |n: i64, d: i64| (Rational::from((n, d)), Rational::zero());
        let system = CanonicalAlgebraicSystem::new(
            symbol("eps"),
            &[symbol("x"), symbol("y")],
            &[
                atom("x - y*v"),
                atom("x + v + w"),
                atom("(1 + v*w)/(2 + v^3)"),
            ],
            &[
                vec![vec![atom("1")]],
                vec![vec![atom("1")]],
                vec![vec![atom("1")]],
            ],
            vec![
                SquareRoot {
                    symbol: symbol("v"),
                    radicand: atom("x"),
                },
                SquareRoot {
                    symbol: symbol("w"),
                    radicand: atom("x + y"),
                },
            ],
        )
        .unwrap();
        let kernel = CanonicalKernel::new(&system).unwrap();
        // The segment (x, y) = (1, 2) + l (1, -1).
        let gaussian =
            |values: &[(i64, i64)]| values.iter().map(|&(n, d)| r(n, d)).collect::<Vec<_>>();
        let powers = linear_powers(
            Exact,
            &gaussian(&[(1, 1), (2, 1)]),
            &gaussian(&[(1, 1), (-1, 1)]),
            &kernel.max_exponents,
            usize::MAX - 1,
        );
        let line = ExactLine::new(&kernel, powers);
        // x - y v: P = x, Q = -y, m = v, so N = x^2 - y^2 x on the segment:
        // (1 + l)^2 - (2 - l)^2 (1 + l) = -3 + 2 l + 4 l^2 - l^3.
        let LinePart::Conjugate {
            p,
            q,
            pattern,
            lines,
        } = &line.letters[0].0
        else {
            panic!("x - y v has the shape P + Q m");
        };
        let conjugate = line.conjugate(&kernel, p, q, *pattern, lines);
        assert_eq!(conjugate.p.0, [r(1, 1), r(1, 1)]);
        assert_eq!(conjugate.q.0, [r(-2, 1), r(1, 1)]);
        assert_eq!(conjugate.norm.0, [r(-3, 1), r(2, 1), r(4, 1), r(-1, 1)]);
        // Two root monomials, and a monomial with a repeated root, are
        // evaluated numerically; a product of distinct roots is conjugate.
        assert!(matches!(line.letters[1].0, LinePart::Numerical));
        assert!(matches!(line.letters[2].0, LinePart::Conjugate { .. }));
        assert!(matches!(line.letters[2].1, Some(LinePart::Numerical)));
        let LinePart::Conjugate {
            p,
            q,
            pattern,
            lines,
        } = &line.letters[2].0
        else {
            unreachable!()
        };
        // 1 + v w: N = 1 - x (x + y) = 1 - (1 + l) 3 = -2 - 3 l.
        let conjugate = line.conjugate(&kernel, p, q, *pattern, lines);
        assert_eq!(conjugate.norm.0, [r(-2, 1), r(-3, 1)]);
        // Exact arithmetic on restrictions, with trailing zeros removed.
        let a = LinePolynomial(vec![r(1, 2), r(0, 1), (Rational::zero(), Rational::one())]);
        let b = LinePolynomial(vec![r(2, 1), r(-1, 1)]);
        assert_eq!(
            a.product(&b).0,
            [
                r(1, 1),
                r(-1, 2),
                (Rational::zero(), Rational::from(2)),
                (Rational::zero(), Rational::from(-1))
            ]
        );
        assert_eq!(a.difference(&a).0, [r(0, 1)]);
    }

    #[test]
    fn error_account_maxima_keep_nan() {
        assert!(nan_max(f64::NAN, 1.0).is_nan());
        assert!(nan_max(1.0, f64::NAN).is_nan());
        assert_eq!(nan_max(1.0, 2.0), 2.0);
        assert_eq!(nan_max(3.0, f64::INFINITY), f64::INFINITY);
        // The standard maximum drops a NaN, which the accounts must not.
        assert_eq!(f64::NAN.max(1.0), 1.0);
    }

    #[test]
    fn step_rounding_keeps_short_exact_centers() {
        let step = round_step(0.123456789123456789);
        assert!(step <= 0.123456789123456789 && step > 0.1234567);
        let exact = exact_f64(step).unwrap();
        assert!(exact.denominator() <= Integer::from(1_u64 << 27));
        assert_eq!(dyson(2.0, 3), 5.0);
    }
}
