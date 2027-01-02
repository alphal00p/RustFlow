//! The singular surfaces of a connection, found once for all points.
//!
//! The entries of the matrix are rational functions of the variables. Their
//! denominators vanish on surfaces that belong to the equations and not to a point or a
//! line. On most of them, the *false* ones, all solutions are regular; on the others some
//! solution is singular. [`SystemSource::singular_surfaces`] finds the second kind exactly:
//!
//! 1. On a random line modulo a prime the common denominator of all entries follows from
//!    the values at somewhat more than twice its degree many points.
//! 2. At every irreducible factor of it the matrix is expanded, in the extension of the
//!    field that the factor defines, and the equations are solved by powers of the
//!    distance. The surface is false if and only if there are as many solutions
//!    without negative powers and logarithms as functions.
//! 3. For every factor at which this fails, the entry of the lowest degree that
//!    contains it is reconstructed as a rational function with rational numbers. The
//!    factor of its denominator is the surface. Above a [degree](SurfaceOptions::max_formula) this
//!    would take long: then only the entry is kept, and [its zeros](super::witness) on a line
//!    follow from its values there.
//! 4. Steps 1 and 2 are repeated on another line, with another value of the lane parameter,
//!    another direction and another prime. The factors at which solutions are singular have
//!    to be those of the surfaces, no more and no less, or there is an error.
//!
//! Size plays no part in this: a pole with the residue `10^-40` is a pole modulo a prime.
//!
//! # Why this holds on every line
//!
//! Let `F(v)` be the solution that is the unit matrix at a regular point. It is holomorphic
//! outside of all surfaces, and at the general point of a false surface. What is left of the
//! false surfaces, where they meet each other or have singular points, has codimension two,
//! and a holomorphic function has no singularity there (Hartogs). So on any line, also one
//! that touches a false surface or meets several at one point, all solutions are regular except
//! at the zeros of the singular surfaces. The same holds for every value of the lane
//! parameter at which the matrix exists, since a limit of holomorphic functions that is uniform
//! on a loop around a point is holomorphic inside.
//!
//! # What can go wrong
//!
//! The decisions are made at random numbers. An entry, a factor or a condition of degree `d`
//! that does not vanish does so by accident with a probability of about `d / 2^61`.
//! Solutions with more than the power [`POWERS`] of the distance are not looked for; such a
//! surface counts as singular, which costs samples and never an error.
use super::coefficient::{Coefficient, OnLine, residue};
use super::program::{Engine, Layout, Program, Target};
use super::record::{PRIMES, Residue};
use super::witness::{Witness, Zero};
use super::{DerivedTerm, Random, SystemPolynomial, SystemSource, decode, unlucky};
use crate::{Error, Result, RunContext};
use rug::Rational;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::io::Write;
use std::path::PathBuf;
use std::sync::{Arc, Mutex, PoisonError};
use symbolica::atom::{Atom, AtomCore};
use symbolica::domains::{
    Field, Ring, RingOps,
    factorized_rational_polynomial::FactorizedRationalPolynomial,
    finite_field::{FiniteFieldCore, Zp64},
    integer::IntegerRing,
    rational::Q,
};
use symbolica::poly::factor::Factorize;
use symbolica::poly::reconstruction::BlackBox;
use symbolica::poly::{PolyVariable, univariate::UnivariatePolynomial};
use symbolica::prelude::{NewtonInterpolator, Symbol, Z};

/// Highest power of the distance that a regular solution may start with.
const POWERS: i32 = 4;
/// Most powers by which functions are scaled to make a pole simple.
const SCALES: i32 = 3;
/// Largest difference between values with and without a crossing that counts as agreement.
pub const REGULAR: f64 = 1e-8;
/// Values beyond those of the reconstruction that test it.
const TESTS: usize = 4;
/// Most lines whose zeros are kept.
const LINES: usize = 256;
/// Start of a file, followed by the digest of the rest.
const MAGIC: &[u8; 8] = b"RFLOWSS2";

/// Limits of [`SystemSource::singular_surfaces`].
#[derive(Clone, Debug, PartialEq)]
pub struct SurfaceOptions {
    /// Start of the random numbers.
    pub seed: u64,
    /// Largest degree of the common denominator of the matrix on a line.
    pub max_degree: usize,
    /// Most values of one entry that its reconstruction may take.
    pub max_probes: usize,
    /// Largest degree, numerator and denominator together, of an entry that is reconstructed to
    /// get the polynomial of a surface. Surfaces that need more have no formula:
    /// their zeros follow on every line from values of an entry with known degrees, for a few
    /// samples more. Only a surface with a formula can be
    /// [stated to be regular](SingularSurfaces::state_regular).
    pub max_formula: usize,
    /// Polynomials whose factors are tried before any reconstruction, for example the
    /// surfaces of related systems, which often share them. Each is tested like one that was
    /// reconstructed, and those that do not belong to this system are left out. They save
    /// time and do not change the result.
    pub known: Vec<Atom>,
    /// A file to which every decision about a factor of the denominator is added as soon as it is made.
    /// A search that was interrupted takes those that are there and makes the others. A decision is
    /// used only for the same system, functions, seed and factor; damaged lines are ignored.
    pub progress: Option<PathBuf>,
}

impl Default for SurfaceOptions {
    fn default() -> Self {
        Self {
            seed: 0,
            max_degree: 4000,
            max_probes: 4_000_000,
            max_formula: 20,
            known: vec![],
            progress: None,
        }
    }
}

/// Why the values that are transported are regular at a surface where other solutions are not.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RegularAt {
    /// The argument, and where the comparison is kept.
    pub reason: String,
    /// The largest relative difference that was measured between values transported across the
    /// surface and values that did not cross it: from a way around it, or from a start
    /// on the other side.
    pub difference: f64,
}

/// A surface on which some solution is singular.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub(super) struct Surface {
    form: Coefficient,
    /// Order of the pole of the matrix.
    order: usize,
    regular: Option<RegularAt>,
}

impl Surface {
    /// The polynomial, in the variables of a source.
    pub(super) fn form(&self, variables: &[Symbol]) -> Atom {
        self.form.to_atom(variables)
    }

    /// The statement that the transported values are regular there.
    pub(super) fn regular(&self) -> Option<&RegularAt> {
        self.regular.as_ref()
    }
}

/// What the search found and took.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct SurfaceReport {
    /// Degree of the common denominator of the matrix on a line, without multiplicities, and
    /// the part of it that belongs to the singular surfaces.
    pub degree: [usize; 2],
    /// Surfaces at which a solution is singular, those with a formula.
    pub singular: usize,
    /// Entries that stand for the surfaces without one, and the sum of their degrees, which is
    /// about the number of samples for the zeros on a line.
    pub without_formula: [usize; 2],
    /// Replays of the whole elimination modulo a prime.
    pub replays: usize,
    /// Values of single entries for the reconstruction.
    pub probes: usize,
}

/// All surfaces on which some solution of a connection is singular, see [the module](self).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SingularSurfaces {
    identity: String,
    functions: Vec<u32>,
    pub(super) surfaces: Vec<Surface>,
    /// Entries for the surfaces without a formula.
    witnesses: Vec<Witness>,
    report: SurfaceReport,
}

/// A surface with a formula on a line.
pub(super) struct SurfaceOnLine {
    /// Powers of the parameter of the line.
    pub polynomial: Vec<Rational>,
    /// Order of the pole.
    pub order: usize,
    /// Whether the values are singular there, as far as is known.
    pub singular: bool,
}

/// The zeros of the surfaces without a formula, by start and step of the line; none if they were
/// not found.
pub(super) type FoundOn =
    Arc<Mutex<HashMap<(Vec<Rational>, Vec<Rational>), Option<Arc<Vec<Zero>>>>>>;

impl SingularSurfaces {
    /// What the search found and took.
    pub fn report(&self) -> &SurfaceReport {
        &self.report
    }

    /// The polynomials that vanish on the surfaces, in the variables of the source, and the
    /// statements of [`Self::state_regular`].
    pub fn forms(&self, source: &SystemSource) -> Result<Vec<(Atom, Option<&RegularAt>)>> {
        self.belongs_to(source)?;
        let all = self.surfaces.iter();
        Ok(all
            .map(|s| (s.form(&source.variables), s.regular()))
            .collect())
    }

    /// State that the values which will be transported are regular at a surface, although other
    /// solutions of the equations are not. A physical integral is regular at a threshold that
    /// lies on another sheet, for example. Its zeros are not
    /// reported, so that a way may cross it. It needs a reason **and** a measured
    /// difference of at most [`REGULAR`]; both stay in the file. Nobody repeats the measurement. If it is wrong at a zero on the way itself, the samples show a pole
    /// there, and a transport does not converge unless the singular part is smaller than its errors.
    pub fn state_regular(&mut self, number: usize, statement: RegularAt) -> Result<()> {
        let surface = self.surfaces.get_mut(number).ok_or_else(|| {
            Error::InvalidInput(format!("there is no singular surface number {number}"))
        })?;
        let good = (0.0..=REGULAR).contains(&statement.difference);
        if statement.reason.trim().is_empty() || !good {
            return Err(Error::InvalidInput(format!(
                "a surface may be crossed only with a reason and a measured difference of at most \
                 {REGULAR:e}"
            )));
        }
        surface.regular = Some(statement);
        Ok(())
    }

    fn belongs_to(&self, source: &SystemSource) -> Result<()> {
        if self.identity != source.stored.identity || self.functions != source.functions() {
            return Err(Error::InvalidInput(
                "the surfaces belong to other equations or other functions".into(),
            ));
        }
        let variables = source.variables.len() as u32;
        let mut numbers = self.surfaces.iter().flat_map(|s| s.form.variables());
        if numbers.any(|variable| variable >= variables) {
            return Err(Error::Cache("a surface has an unknown variable".into()));
        }
        let (entries, forms) = (source.pattern.entries().len(), self.surfaces.len());
        let unknown = |w: &Witness| w.entry >= entries || w.factors.iter().any(|f| f.0 >= forms);
        let all = self.witnesses.iter();
        let mut all = all.flat_map(|w| std::iter::once(w).chain(w.second.as_deref()));
        if all.any(unknown) {
            return Err(Error::Cache("a surface belongs to an unknown entry".into()));
        }
        Ok(())
    }

    /// The surfaces as bytes for a file.
    pub fn to_bytes(&self) -> Result<Vec<u8>> {
        let payload = bincode::serde::encode_to_vec(self, bincode::config::standard())
            .map_err(|error| Error::Cache(format!("surfaces cannot be stored: {error}")))?;
        let mut out = MAGIC.to_vec();
        out.extend(blake3::hash(&payload).as_bytes());
        out.extend(payload);
        Ok(out)
    }

    /// Read the bytes of [`Self::to_bytes`]; any change is refused.
    pub fn from_bytes(bytes: &[u8]) -> Result<Self> {
        let refuse = |why: &str| Error::Cache(format!("no stored surfaces: {why}"));
        let rest = bytes
            .strip_prefix(MAGIC.as_slice())
            .ok_or_else(|| refuse("wrong start"))?;
        let (digest, payload) = rest
            .split_at_checked(blake3::OUT_LEN)
            .ok_or_else(|| refuse("too short"))?;
        if blake3::hash(payload).as_bytes() != digest {
            return Err(refuse("the digest does not match the content"));
        }
        let (found, length): (Self, usize) =
            decode(payload).map_err(|error| refuse(&error.to_string()))?;
        if length != payload.len() {
            return Err(refuse("bytes after the end"));
        }
        Ok(found)
    }

    /// Every surface with a formula on the line `from + x step`. An error if the line lies inside
    /// of one that is singular.
    pub(super) fn on_line(
        &self,
        from: &[Rational],
        step: &[Rational],
    ) -> Result<Vec<SurfaceOnLine>> {
        let on_line = |surface: &Surface| {
            let OnLine(mut lanes) = surface.form.on_line(from, step, &[Rational::new()]);
            let polynomial = lanes.pop().unwrap_or_default();
            let singular = surface.regular.is_none();
            if singular && polynomial.is_empty() {
                return Err(Error::Unsupported(
                    "the line lies inside of a singular surface of the functions".into(),
                ));
            }
            Ok(SurfaceOnLine {
                polynomial,
                order: surface.order,
                singular,
            })
        };
        self.surfaces.iter().map(on_line).collect()
    }
}

impl SystemSource {
    /// Find all surfaces on which some solution is singular. They belong to the system: once
    /// for all lines and lanes. [`Self::with_surfaces`] gives them to the source, which then
    /// knows all zeros of its denominators that matter to a transport.
    pub fn singular_surfaces(
        &self,
        options: &SurfaceOptions,
        context: &RunContext,
    ) -> Result<SingularSurfaces> {
        let random = Random::new(options.seed);
        let mut report = SurfaceReport::default();
        let first = Survey::new(self, options, &random, 0, context)?;
        report.replays += first.points.len();
        report.degree = first.degrees();
        let mut open: Vec<&Factor> = first.factors.iter().filter(|f| !f.regular).collect();
        let mut surfaces: Vec<Surface> = vec![];
        for form in &options.known {
            for form in self.irreducible(form)? {
                let line = first.restriction(&form)?;
                let inside = open.iter().filter(|f| first.extension(f).divides(&line));
                // All of it, or it is no surface of this system.
                if line.len() > 1 && inside.map(|f| f.degree()).sum::<usize>() + 1 == line.len() {
                    first.take(form, &line, &mut open, &mut surfaces)?;
                }
            }
        }
        while !open.is_empty() {
            context.cancellation.check()?;
            let best = open.iter().flat_map(|factor| {
                let entries = (0..first.entries).filter(|&entry| factor.orders[entry] > 0);
                entries.map(|entry| (first.sizes[entry], entry))
            });
            let (size, entry) = best.min().expect("a pole of the matrix is one of an entry");
            if size > options.max_formula {
                break;
            }
            let (forms, probes) = self.denominator(entry, options, &random, context)?;
            report.probes += probes;
            let before = open.len();
            for form in forms {
                let line = first.restriction(&form)?;
                first.take(form, &line, &mut open, &mut surfaces)?;
            }
            if open.len() == before {
                return Err(Error::Numerical(
                    "the denominator of an entry does not contain its own pole: take another seed"
                        .into(),
                ));
            }
        }
        report.singular = surfaces.len();
        let mut witnesses = vec![];
        while let Some(entry) = first.best_witness(&open) {
            context.cancellation.check()?;
            let second = first.second_witness(&open, entry);
            let (witness, below) = self.witnesses(&first, entry, second, &surfaces)?;
            let before = open.len();
            open.retain(|factor| !first.extension(factor).divides(&below));
            if open.len() == before {
                return Err(unlucky());
            }
            for witness in std::iter::once(&witness).chain(witness.second.as_deref()) {
                report.without_formula[0] += 1;
                report.without_formula[1] += witness.numerator + witness.denominator;
            }
            witnesses.push(witness);
        }
        let mut found = SingularSurfaces {
            identity: self.stored.identity.clone(),
            functions: self.functions().to_vec(),
            surfaces,
            witnesses,
            report,
        };
        found.report.replays += self.control_surfaces(&found, options, 1, context)?;
        Ok(found)
    }

    /// The factors of a polynomial in the variables of the source; none if it contains
    /// something else.
    fn irreducible(&self, form: &Atom) -> Result<Vec<Coefficient>> {
        let symbols = form.get_all_symbols(true);
        if !symbols.iter().all(|symbol| self.variables.contains(symbol)) {
            return Ok(vec![]);
        }
        let form: SystemPolynomial = form.try_to_polynomial(&Q, None).map_err(|error| {
            Error::InvalidInput(format!("a known surface is no polynomial: {error}"))
        })?;
        let factors = form.factor().into_iter();
        let factors = factors.filter(|(factor, _)| !factor.is_constant());
        factors
            .map(|(factor, _)| Coefficient::new(&factor, &self.variables, self.parameter))
            .collect()
    }

    /// Survey another line and compare: the factors with singular solutions have to be those of
    /// the surfaces. The number of replays.
    pub(super) fn control_surfaces(
        &self,
        found: &SingularSurfaces,
        options: &SurfaceOptions,
        number: u64,
        context: &RunContext,
    ) -> Result<usize> {
        let random = Random::new(options.seed);
        let second = Survey::new(self, options, &random, number, context)?;
        let mut seen = vec![false; second.factors.len()];
        for surface in &found.surfaces {
            let line = second.restriction(&surface.form)?;
            let mut degree = 0;
            for (factor, seen) in second.factors.iter().zip(&mut seen) {
                let order = factor.orders.iter().copied().max().unwrap_or(0);
                if second.extension(factor).divides(&line) {
                    if factor.regular || order > surface.order {
                        return Err(Error::Numerical(
                            "a surface is singular for some numbers only: the exponents of the \
                             solutions depend on the lane parameter or the point, or take \
                             another seed"
                                .into(),
                        ));
                    }
                    *seen = true;
                    degree += factor.degree();
                }
            }
            if degree + 1 != line.len() {
                return Err(Error::Numerical(
                    "a surface is no pole of the matrix on a second line: take another seed".into(),
                ));
            }
        }
        for witness in &found.witnesses {
            let other = witness.second.as_ref().map(|other| other.entry);
            let (again, below) = self.witnesses(&second, witness.entry, other, &found.surfaces)?;
            if again != *witness {
                return Err(Error::Numerical(
                    "an entry has other degrees on a second line: take another seed".into(),
                ));
            }
            for (factor, seen) in second.factors.iter().zip(&mut seen) {
                *seen |= second.extension(factor).divides(&below);
            }
        }
        let missing = second.factors.iter().zip(&seen);
        if let Some((factor, _)) = missing.into_iter().find(|(f, seen)| !f.regular && !**seen) {
            return Err(Error::Unsupported(format!(
                "a singular surface of degree {} or more was not found with one value of the lane \
                 parameter and is there with another: surfaces that move with this parameter are \
                 not supported",
                factor.degree()
            )));
        }
        Ok(second.points.len())
    }

    /// Give the source its singular surfaces:
    /// [`denominator_zeros`](crate::collocation::LineConnection::denominator_zeros) names
    /// their zeros on a line then, and a transport tests what lies closer to the way than its
    /// points to each other. They are no [walls](crate::collocation::Wall): the planner takes
    /// more points for a wall near the way, and values that do not feel the surface do not need them.
    pub fn with_surfaces(mut self, surfaces: SingularSurfaces) -> Result<Self> {
        surfaces.belongs_to(&self)?;
        self.surfaces = Some(Arc::new(surfaces));
        self.found_on = FoundOn::default();
        Ok(self)
    }

    /// The zeros on a line of the surfaces that have no formula; `None` if they were not
    /// found. They are kept, since planner and transport ask for the same line.
    pub(super) fn zeros_without_formula(
        &self,
        forms: &[SurfaceOnLine],
        from: &[Rational],
        step: &[Rational],
    ) -> Option<Arc<Vec<Zero>>> {
        let surfaces = self.surfaces.as_ref()?;
        let line = (from.to_vec(), step.to_vec());
        let known = || self.found_on.lock().unwrap_or_else(PoisonError::into_inner);
        if let Some(zeros) = known().get(&line) {
            return zeros.clone();
        }
        let forms: Vec<_> = forms.iter().map(|surface| &surface.polynomial).collect();
        let zeros = self.zeros_of(&surfaces.witnesses, &forms, from, step);
        let zeros = zeros.ok().map(Arc::new);
        let mut known = known();
        if known.len() >= LINES {
            known.clear();
        }
        known.insert(line, zeros.clone());
        zeros
    }

    /// The program with one target for each of these entries of the matrix, and no others.
    pub(super) fn only(&self, entries: &[usize]) -> Program {
        let program = &self.stored.program;
        let target = |&entry: &usize| {
            let (row, column) = self.pattern.entries()[entry];
            let row = program.pivots + row as usize;
            Target {
                terms: program.terms.get(row).to_vec(),
                steps: program.steps.get(row).to_vec(),
                entries: vec![program.pivots as u32 + column],
            }
        };
        program.with_targets(&entries.iter().map(target).collect::<Vec<_>>())
    }

    /// An entry on the line `from + x step`, times powers of polynomials, as a quotient. Its degrees
    /// together are about `size`.
    fn fraction(
        &self,
        field: &Zp64,
        entry: usize,
        lane: Residue,
        (from, step): (&[Residue], &[Residue]),
        factors: &[(Vec<Residue>, usize)],
        size: usize,
    ) -> Result<(Vec<Residue>, Vec<Residue>)> {
        let program = self.only(&[entry]);
        let mut replayer = Replayer::new(self, &program, field).ok_or_else(unlucky)?;
        let direction = self.direction();
        let direction = direction.iter().map(|&x| field.to_element(x)).collect();
        if !replayer.start(lane, direction) {
            return Err(unlucky());
        }
        let (mut points, mut values) = (vec![], vec![]);
        let mut count = size + 4 + TESTS;
        loop {
            while points.len() < count {
                // Not the points of the survey.
                let x = field.to_element(super::mix(points.len() as u64 + 1) >> 3);
                let at = from.iter().zip(step);
                let at: Vec<Residue> = at.map(|(a, b)| field.add(*a, field.mul(*b, x))).collect();
                let mut value = replayer.at(&at).ok_or_else(unlucky)?[0];
                for (line, power) in factors {
                    let factor = evaluate(field, line, x);
                    (0..*power).for_each(|_| value = field.mul(value, factor));
                }
                points.push(x);
                values.push(value);
            }
            if let Some(found) = rational(field, &points, &values) {
                return Ok(found);
            }
            if count > 4 * size + 64 {
                return Err(unlucky());
            }
            count += count / 2;
        }
    }

    /// The degrees of a witness on the line `from + x step`, and how many zeros of its
    /// denominator are different there. Modulo a prime, so a pair of zeros that
    /// numbers do not tell from a double one counts as two.
    ///
    /// The degrees are lower than on a general line if the direction lies in a surface at infinity.
    /// Then they are as low on other lines with this direction. If not, a zero of the
    /// denominator is one of the numerator here, and there is no answer.
    pub(super) fn degrees_on(
        &self,
        witness: &Witness,
        from: &[Rational],
        step: &[Rational],
    ) -> Result<[usize; 3]> {
        let field = Zp64::new(PRIMES[0]);
        let random = Random::new(self.stored.seed);
        let one = |index: u64| random.residue(&field, &[41, index]);
        let residues = |numbers: &[Rational]| -> Result<Vec<Residue>> {
            let all = numbers.iter().map(|x| residue(&field, x));
            all.collect::<Option<_>>().ok_or_else(unlucky)
        };
        let (from, step) = (residues(from)?, residues(step)?);
        let degrees = |from: &[Residue]| -> Result<[usize; 3]> {
            let surfaces = self.surfaces.as_ref().ok_or_else(unlucky)?;
            let line = |&(number, power): &(usize, usize)| {
                let form = &surfaces.surfaces[number].form;
                Ok((restrict(&field, form, from, &step)?, power))
            };
            let known = witness.factors.iter().map(line);
            let known = known.collect::<Result<Vec<_>>>()?;
            let size = witness.numerator + witness.denominator;
            let (above, below) =
                self.fraction(&field, witness.entry, one(0), (from, &step), &known, size)?;
            let different = factors(&field, &below).iter().map(|f| f.0.len() - 1).sum();
            Ok([above.len().saturating_sub(1), below.len() - 1, different])
        };
        let here = degrees(&from)?;
        if here[..2] != [witness.numerator, witness.denominator] {
            let other: Vec<Residue> = (1..=step.len() as u64).map(one).collect();
            if degrees(&other)?[..2] != here[..2] {
                return Err(Error::Accuracy(
                    "a pole of an entry cancels on this line".into(),
                ));
            }
        }
        Ok(here)
    }

    /// The [witness](Self::witness) `entry` with a second one, which must have all its singular
    /// surfaces.
    fn witnesses(
        &self,
        survey: &Survey,
        entry: usize,
        second: Option<usize>,
        surfaces: &[Surface],
    ) -> Result<(Witness, Vec<Residue>)> {
        let (mut witness, below) = self.witness(survey, entry, surfaces)?;
        if let Some(second) = second {
            let (second, other) = self.witness(survey, second, surfaces)?;
            let singular = survey.factors.iter().filter(|factor| !factor.regular);
            let mut extensions = singular.map(|factor| survey.extension(factor));
            if extensions.any(|factor| factor.divides(&below) && !factor.divides(&other)) {
                return Err(unlucky());
            }
            witness.second = Some(Box::new(second));
        }
        Ok((witness, below))
    }

    /// The degrees of an entry on the line of a survey, and its denominator there without
    /// `surfaces`.
    fn witness(
        &self,
        survey: &Survey,
        entry: usize,
        surfaces: &[Surface],
    ) -> Result<(Witness, Vec<Residue>)> {
        let field = &survey.field;
        let (mut factors, mut lines) = (vec![], vec![]);
        for (number, surface) in surfaces.iter().enumerate() {
            let line = survey.restriction(&surface.form)?;
            let own = survey.factors.iter().filter(|f| f.orders[entry] > 0);
            let mut own = own.filter(|f| survey.extension(f).divides(&line));
            if let Some(factor) = own.next() {
                factors.push((number, factor.orders[entry]));
                lines.push(line);
            }
        }
        let lines: Vec<_> = lines.into_iter().zip(factors.iter().map(|f| f.1)).collect();
        let way = (&survey.from[..], &survey.step[..]);
        let size = survey.sizes[entry];
        let (numerator, denominator) =
            self.fraction(field, entry, survey.lane, way, &lines, size)?;
        let inside = survey.factors.iter();
        let inside = inside.filter(|f| survey.extension(f).divides(&denominator));
        let order = inside.flat_map(|f| f.orders.iter().copied()).max();
        let witness = Witness {
            entry,
            numerator: numerator.len().saturating_sub(1),
            denominator: denominator.len() - 1,
            order: order.unwrap_or(1),
            factors,
            second: None,
        };
        Ok((witness, denominator))
    }

    /// The factors of the denominator of one entry as polynomials, and the values it took.
    fn denominator(
        &self,
        entry: usize,
        options: &SurfaceOptions,
        random: &Random,
        context: &RunContext,
    ) -> Result<(Vec<Coefficient>, usize)> {
        let only = self.only(&[entry]);
        let small = |index: u64| 2 + random.integer(&[20, index]) % 97;
        let direction: Vec<u64> = (0..self.variables.len() as u64).map(small).collect();
        let lane = Rational::from((small(100), 101u32));
        let setup = |field: &Zp64| -> Option<Mutex<Replayer>> {
            let mut replayer = Replayer::new(self, &only, field)?;
            let lane = residue(field, &lane)?;
            let direction = direction.iter().map(|&x| field.to_element(x)).collect();
            replayer.start(lane, direction).then_some(())?;
            Some(Mutex::new(replayer))
        };
        let value = |state: &Mutex<Replayer>, _: &Zp64, point: &[Residue]| -> Option<Residue> {
            let mut state = state.lock().unwrap_or_else(PoisonError::into_inner);
            state.at(point).map(|values| values[0])
        };
        let variables: Vec<PolyVariable> = self.variables.iter().map(|&v| v.into()).collect();
        let cancellation = context.cancellation.clone();
        let mut reconstructor =
            FactorizedRationalPolynomial::<IntegerRing, u16>::reconstructor(&Z, variables)
                .seed(random.integer(&[21]))
                .max_probes(options.max_probes)
                .interrupt_check(move || cancellation.check().is_err());
        let found = reconstructor.reconstruct(BlackBox::with_state(setup).points(value));
        let probes = reconstructor.stats().probes;
        context.cancellation.check()?;
        let found = found.map_err(|error| {
            Error::Numerical(format!(
                "the denominator of an entry was not reconstructed: {error}"
            ))
        })?;
        let forms = found.denominators.iter().map(|(factor, _)| {
            let form: SystemPolynomial = factor.map_coeff(|c| c.clone().into(), Q);
            Coefficient::new(&form, &self.variables, self.parameter)
        });
        Ok((forms.collect::<Result<_>>()?, probes))
    }
}

/// A coefficient modulo a prime: factor, exponents by variable, exponent of the parameter.
type Terms = Vec<(Residue, Vec<(u32, u16)>, u16)>;

/// Replays of one program modulo one prime.
struct Replayer<'a> {
    program: &'a Program,
    layout: Layout,
    derived: &'a [Vec<DerivedTerm>],
    coefficients: Vec<Terms>,
    /// Which numbers the program needs, those of the coefficients and the derived ones.
    needed: Vec<bool>,
    /// The largest exponent of every variable.
    exponents: Vec<u16>,
    lane: Residue,
    direction: Vec<Residue>,
    place: Vec<u32>,
    engine: Plain,
}

/// The engine of a [`Replayer`]: nothing is kept for a control.
struct Plain {
    field: Zp64,
    numbers: Vec<Residue>,
    work: Vec<Residue>,
    /// Every row: the inverse of the pivot, then the entries.
    store: Vec<Residue>,
    targets: Vec<Residue>,
    zero_pivot: bool,
}

impl Engine for Plain {
    const EXTRA: usize = 1;

    #[inline(always)]
    fn begin(&mut self, slots: usize, terms: &[(u32, u32)], place: &[u32]) {
        self.work.clear();
        self.work.resize(slots, self.field.zero());
        for &(column, number) in terms {
            let entry = &mut self.work[place[column as usize] as usize];
            *entry = self.field.add(*entry, self.numbers[number as usize]);
        }
    }

    #[inline(always)]
    fn step(&mut self, slot: usize, at: usize, columns: &[u32], _: usize, place: &[u32]) {
        let factor = self.field.mul(self.work[slot], self.store[at]);
        for (value, &column) in self.store[at + 1..].iter().zip(columns) {
            let entry = &mut self.work[place[column as usize] as usize];
            self.field.sub_mul_assign(entry, factor, *value);
        }
    }

    #[inline(always)]
    fn keep(&mut self, _: usize, at: usize, count: usize) {
        let inverse = self.field.try_inv(&self.work[1]);
        self.zero_pivot |= inverse.is_none();
        self.store[at] = inverse.unwrap_or(self.field.zero());
        self.store[at + 1..at + 1 + count].copy_from_slice(&self.work[2..count + 2]);
    }

    #[inline(always)]
    fn target(&mut self, _: usize, count: usize) {
        // The targets follow each other.
        self.targets.extend_from_slice(&self.work[2..count + 2]);
    }
}

impl<'a> Replayer<'a> {
    /// `None` if the prime divides a denominator of the coefficients.
    fn new(source: &'a SystemSource, program: &'a Program, field: &Zp64) -> Option<Self> {
        let stored = &source.stored;
        let layout = program.layout(Plain::EXTRA);
        let mut needed = vec![false; stored.coefficients.len() + stored.derived.len()];
        for row in 0..program.terms.len() {
            for &(_, number) in program.terms.get(row) {
                needed[number as usize] = true;
            }
        }
        for (index, terms) in stored.derived.iter().enumerate() {
            if needed[stored.coefficients.len() + index] {
                for &(_, numerator, denominator) in terms {
                    needed[numerator as usize] = true;
                    needed[denominator as usize] = true;
                }
            }
        }
        let coefficients = stored.coefficients.iter().zip(&needed);
        let coefficients = coefficients.map(|(coefficient, &needed)| match needed {
            true => coefficient.terms_modulo(field),
            false => Some(vec![]),
        });
        let coefficients = coefficients.collect::<Option<Vec<Terms>>>()?;
        let mut exponents = vec![0; source.variables.len()];
        for &(variable, exponent) in coefficients.iter().flatten().flat_map(|term| &term.1) {
            let largest = &mut exponents[variable as usize];
            *largest = exponent.max(*largest);
        }
        Some(Self {
            program,
            derived: &stored.derived,
            coefficients,
            exponents,
            lane: field.zero(),
            direction: vec![],
            place: vec![],
            engine: Plain {
                field: field.clone(),
                numbers: vec![field.zero(); needed.len()],
                work: vec![],
                store: vec![field.zero(); layout.size],
                targets: vec![],
                zero_pivot: false,
            },
            needed,
            layout,
        })
    }

    /// Set the lane parameter and the direction of the derivatives, and form the rows that
    /// do not depend on the point. `false` if one of their pivots vanishes.
    fn start(&mut self, lane: Residue, direction: Vec<Residue>) -> bool {
        (self.lane, self.direction) = (lane, direction);
        let origin = vec![self.engine.field.one(); self.direction.len()];
        // The fixed rows use numbers only that are the same at every point.
        self.numbers(&origin, true);
        self.engine.zero_pivot = false;
        self.program
            .run(&self.layout, true, &mut self.engine, &mut self.place);
        !self.engine.zero_pivot
    }

    /// The numbers of the program at a point. `false` at a zero of a denominator of the
    /// derivatives; with `fixed` these are left out.
    fn numbers(&mut self, point: &[Residue], fixed: bool) -> bool {
        let field = &self.engine.field;
        let powers: Vec<Vec<Residue>> = point
            .iter()
            .enumerate()
            .map(|(index, x)| {
                let mut all = vec![field.one()];
                for _ in 0..self.exponents[index] {
                    all.push(field.mul(all[all.len() - 1], *x));
                }
                all
            })
            .collect();
        for (number, terms) in self.coefficients.iter().enumerate() {
            let mut sum = field.zero();
            for (factor, exponents, lane) in terms {
                let mut value = *factor;
                for &(variable, exponent) in exponents {
                    value = field.mul(value, powers[variable as usize][exponent as usize]);
                }
                for _ in 0..*lane {
                    value = field.mul(value, self.lane);
                }
                sum = field.add(sum, value);
            }
            self.engine.numbers[number] = sum;
        }
        if fixed {
            return true;
        }
        let first = self.coefficients.len();
        let mut inverses = std::collections::HashMap::<u32, Residue>::new();
        for (index, terms) in self.derived.iter().enumerate() {
            if !self.needed[first + index] {
                continue;
            }
            let mut sum = field.zero();
            for &(variable, numerator, denominator) in terms {
                let inverse = match inverses.get(&denominator) {
                    Some(&inverse) => inverse,
                    None => {
                        let value = self.engine.numbers[denominator as usize];
                        let Some(inverse) = field.try_inv(&value) else {
                            return false;
                        };
                        inverses.insert(denominator, inverse);
                        inverse
                    }
                };
                let value = field.mul(self.engine.numbers[numerator as usize], inverse);
                field.add_mul_assign(&mut sum, value, self.direction[variable as usize]);
            }
            self.engine.numbers[first + index] = sum;
        }
        true
    }

    /// All entries of the targets at a point, one after the other; `None` at a pole.
    fn at(&mut self, point: &[Residue]) -> Option<&[Residue]> {
        self.engine.targets.clear();
        self.engine.zero_pivot = false;
        if !self.numbers(point, false) {
            return None;
        }
        self.program
            .run(&self.layout, false, &mut self.engine, &mut self.place);
        (!self.engine.zero_pivot).then_some(&self.engine.targets)
    }
}

/// An irreducible factor of the common denominator on one line.
struct Factor {
    /// Monic, lowest power first.
    polynomial: Vec<Residue>,
    /// Order of the pole of every entry there.
    orders: Vec<usize>,
    /// Whether all solutions are regular there.
    regular: bool,
}

impl Factor {
    fn degree(&self) -> usize {
        self.polynomial.len() - 1
    }
}

/// The decisions of a search that a file keeps: one in every line, after a digest of the rest.
struct Progress {
    /// What the decisions belong to.
    search: String,
    known: HashMap<String, (Vec<usize>, bool)>,
    file: Option<std::fs::File>,
}

impl Progress {
    fn new(source: &SystemSource, options: &SurfaceOptions, number: u64) -> Result<Self> {
        let functions = source.functions();
        let search = format!(
            "{} {functions:?} {} {number}",
            source.stored.identity, options.seed
        );
        let Some(path) = &options.progress else {
            return Ok(Self {
                search,
                known: HashMap::new(),
                file: None,
            });
        };
        let mut file = std::fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(path)?;
        // A line that an interruption cut ends here.
        file.write_all(b"\n")?;
        let bytes = std::fs::read(path)?;
        let lines = bytes.split(|&byte| byte == b'\n');
        let read = |line: &[u8]| -> Option<(String, (Vec<usize>, bool))> {
            let (digest, rest) = std::str::from_utf8(line).ok()?.split_once(' ')?;
            let good = blake3::hash(rest.as_bytes()).to_hex().as_str() == digest;
            good.then(|| serde_json::from_str(rest).ok())?
        };
        let known = lines.filter_map(read).collect();
        Ok(Self {
            search,
            known,
            file: Some(file),
        })
    }

    /// The decision about one factor, from the file or from `decide`.
    fn decision(
        &mut self,
        factor: &Extension,
        entries: usize,
        decide: impl FnOnce() -> (Vec<usize>, bool),
    ) -> Result<(Vec<usize>, bool)> {
        let Some(file) = &mut self.file else {
            return Ok(decide());
        };
        let numbers = factor.modulus.iter().map(|x| factor.field.from_element(x));
        let numbers: Vec<u64> = numbers.collect();
        let key = format!("{} {numbers:?}", self.search);
        let key = blake3::hash(key.as_bytes()).to_hex().to_string();
        if let Some(known) = self
            .known
            .get(&key)
            .filter(|known| known.0.len() == entries)
        {
            return Ok(known.clone());
        }
        let found = decide();
        let line = serde_json::to_string(&(&key, &found))
            .map_err(|error| Error::Cache(format!("a decision cannot be stored: {error}")))?;
        let digest = blake3::hash(line.as_bytes()).to_hex();
        file.write_all(format!("{digest} {line}\n").as_bytes())?;
        Ok(found)
    }
}

/// The matrix on one random line modulo a prime.
struct Survey {
    field: Zp64,
    from: Vec<Residue>,
    step: Vec<Residue>,
    lane: Residue,
    points: Vec<Residue>,
    entries: usize,
    factors: Vec<Factor>,
    /// Degrees of numerator and denominator of every entry together.
    sizes: Vec<usize>,
}

impl Survey {
    fn new(
        source: &SystemSource,
        options: &SurfaceOptions,
        random: &Random,
        number: u64,
        context: &RunContext,
    ) -> Result<Self> {
        let field = Zp64::new(PRIMES[number as usize % PRIMES.len()]);
        let one = |kind: u64, index: u64| random.residue(&field, &[30, number, kind, index]);
        let variables = source.variables.len() as u64;
        let list = |kind: u64| (0..variables).map(|v| one(kind, v)).collect::<Vec<_>>();
        let (from, step, lane) = (list(0), list(1), one(2, 0));
        let program = &source.stored.program;
        let mut replayer = Replayer::new(source, program, &field).ok_or_else(unlucky)?;
        if !replayer.start(lane, step.clone()) {
            return Err(unlucky());
        }
        let pattern = source.pattern.entries();
        let weights: Vec<Residue> = (0..pattern.len() as u64).map(|e| one(3, e)).collect();
        let (mut points, mut values) = (vec![], Vec::<Vec<Residue>>::new());
        let mut sums = vec![];
        let mut count = 24;
        let (numerator, denominator) = loop {
            while points.len() < count {
                context.cancellation.check()?;
                let x = one(4, points.len() as u64);
                let at = from.iter().zip(&step);
                let at: Vec<Residue> = at.map(|(a, b)| field.add(*a, field.mul(*b, x))).collect();
                let at = replayer.at(&at).ok_or_else(unlucky)?;
                let mut sum = field.zero();
                for (value, weight) in at.iter().zip(&weights) {
                    field.add_mul_assign(&mut sum, *value, *weight);
                }
                values.push(at.to_vec());
                sums.push(sum);
                points.push(x);
            }
            if let Some(found) = rational(&field, &points, &sums) {
                break found;
            }
            if count > 2 * options.max_degree + TESTS {
                return Err(Error::Limit(format!(
                    "the common denominator of the matrix on a line has a degree above {}",
                    options.max_degree
                )));
            }
            count += count / 2;
        };
        let mut survey = Self {
            field,
            from,
            step,
            lane,
            points,
            entries: pattern.len(),
            factors: vec![],
            sizes: vec![],
        };
        // So many points determine the numerator of every entry over the common denominator.
        let used = numerator.len().max(1);
        let matrix = Sampled::new(&survey.field, &survey.points[..used], &values, &denominator);
        let mut progress = Progress::new(source, options, number)?;
        for (polynomial, order) in factors(&survey.field, &denominator) {
            context.cancellation.check()?;
            let extension = Extension::new(&survey.field, polynomial);
            let (orders, regular) = progress.decision(&extension, pattern.len(), || {
                matrix.solutions(&extension, order, pattern, source.stored.program.free)
            })?;
            survey.factors.push(Factor {
                polynomial: extension.modulus,
                orders,
                regular,
            });
        }
        // Both degrees over the common denominator, less what cancels from it.
        let common = denominator.len() - 1;
        let size = |entry: usize| {
            let factors = survey.factors.iter();
            let own: usize = factors.map(|f| f.degree() * f.orders[entry]).sum();
            (matrix.numerator_degree(entry) + own + own).saturating_sub(common)
        };
        survey.sizes = (0..pattern.len()).map(size).collect();
        Ok(survey)
    }

    /// The entry that takes the fewest samples for the surface that takes the most. An entry
    /// with up to twice as many is better if fewer false surfaces are in its denominator, whose
    /// zeros a transport has to test too.
    fn best_witness(&self, open: &[&Factor]) -> Option<usize> {
        let with = |factor: &Factor| -> Vec<usize> {
            (0..self.entries)
                .filter(|&e| factor.orders[e] > 0)
                .collect()
        };
        let least = |factor: &&&Factor| {
            let entries = with(factor).into_iter();
            entries.map(|e| self.sizes[e]).min().unwrap_or(0)
        };
        let factor = open.iter().max_by_key(least)?;
        let most = 2 * least(&factor);
        let false_part = |entry: usize| -> usize {
            let inside = self
                .factors
                .iter()
                .filter(|f| f.regular && f.orders[entry] > 0);
            inside.map(Factor::degree).sum()
        };
        let good = with(factor).into_iter().filter(|&e| self.sizes[e] <= most);
        good.min_by_key(|&entry| (false_part(entry), self.sizes[entry]))
    }

    /// An entry that has the `open` surfaces of another one and fewer of its false ones, if it does
    /// not take many more samples.
    fn second_witness(&self, open: &[&Factor], entry: usize) -> Option<usize> {
        let own: Vec<_> = open.iter().filter(|f| f.orders[entry] > 0).collect();
        let inside = self.factors.iter();
        let inside: Vec<_> = inside
            .filter(|f| f.regular && f.orders[entry] > 0)
            .collect();
        let shared = |other: usize| -> usize {
            let both = inside.iter().filter(|f| f.orders[other] > 0);
            both.map(|f| f.degree()).sum()
        };
        let most = 2 * self.sizes[entry] + 20;
        let good = (0..self.entries)
            .filter(|&other| self.sizes[other] <= most && own.iter().all(|f| f.orders[other] > 0));
        let best = good.min_by_key(|&other| (shared(other), self.sizes[other]))?;
        (shared(best) < shared(entry)).then_some(best)
    }

    fn degrees(&self) -> [usize; 2] {
        let all = self.factors.iter().map(Factor::degree).sum();
        let singular = self.factors.iter().filter(|f| !f.regular);
        [all, singular.map(Factor::degree).sum()]
    }

    /// Add a surface if it contains one of the `open` factors, which are then done. `line` is
    /// its [restriction](Self::restriction).
    fn take(
        &self,
        form: Coefficient,
        line: &[Residue],
        open: &mut Vec<&Factor>,
        surfaces: &mut Vec<Surface>,
    ) -> Result<()> {
        let divides = |f: &Factor| self.extension(f).divides(line);
        if !open.iter().any(|f| divides(f)) {
            return Ok(());
        }
        open.retain(|f| !divides(f));
        let mut order = 1;
        for factor in self.factors.iter().filter(|f| divides(f)) {
            if factor.regular {
                return Err(Error::Numerical(
                    "an irreducible surface is singular at some of its points only: take                      another seed"
                        .into(),
                ));
            }
            order = factor.orders.iter().copied().fold(order, usize::max);
        }
        surfaces.push(Surface {
            form,
            order,
            regular: None,
        });
        Ok(())
    }

    fn extension(&self, factor: &Factor) -> Extension<'_> {
        Extension::new(&self.field, factor.polynomial.clone())
    }

    /// A form on the line, powers of the parameter of the line.
    fn restriction(&self, form: &Coefficient) -> Result<Vec<Residue>> {
        restrict(&self.field, form, &self.from, &self.step)
    }
}

/// A form on the line `from + x step`.
fn restrict(
    field: &Zp64,
    form: &Coefficient,
    from: &[Residue],
    step: &[Residue],
) -> Result<Vec<Residue>> {
    let terms = form.terms_modulo(field).ok_or_else(unlucky)?;
    let mut sum = vec![];
    for (factor, powers, lane) in terms {
        if lane > 0 {
            return Err(Error::Unsupported(
                "a singular surface moves with the lane parameter".into(),
            ));
        }
        let mut product = vec![factor];
        for (variable, exponent) in powers {
            let (a, b) = (from[variable as usize], step[variable as usize]);
            for _ in 0..exponent {
                product.push(field.zero());
                for power in (0..product.len()).rev() {
                    let mut value = field.mul(product[power], a);
                    if power > 0 {
                        field.add_mul_assign(&mut value, product[power - 1], b);
                    }
                    product[power] = value;
                }
            }
        }
        if sum.len() < product.len() {
            sum.resize(product.len(), field.zero());
        }
        for (sum, value) in sum.iter_mut().zip(product) {
            *sum = field.add(*sum, value);
        }
    }
    trim(field, &mut sum);
    Ok(sum)
}

fn trim(field: &Zp64, polynomial: &mut Vec<Residue>) {
    while polynomial.last().is_some_and(|last| field.is_zero(last)) {
        polynomial.pop();
    }
}

fn evaluate(field: &Zp64, polynomial: &[Residue], x: Residue) -> Residue {
    let powers = polynomial.iter().rev();
    powers.fold(field.zero(), |sum, c| field.add(field.mul(sum, x), *c))
}

/// Numerator and denominator of the function with these values, if they are enough; the last
/// [`TESTS`] of them are the test.
fn rational(
    field: &Zp64,
    points: &[Residue],
    values: &[Residue],
) -> Option<(Vec<Residue>, Vec<Residue>)> {
    let used = points.len() - TESTS;
    let mut newton = NewtonInterpolator::new(field);
    for (x, y) in points[..used].iter().zip(values) {
        newton.push(*x, *y)?;
    }
    let (polynomial, modulus) = newton.into_parts();
    let most = (used - 1) / 2;
    let found = UnivariatePolynomial::rational_reconstruct_mod_coefficients(
        field,
        &polynomial,
        &modulus,
        most,
        most,
    )?;
    let (mut a, mut b) = (found.numerator, found.denominator);
    (trim(field, &mut a), trim(field, &mut b));
    let good = points[used..].iter().zip(&values[used..]).all(|(x, y)| {
        let below = evaluate(field, &b, *x);
        !field.is_zero(&below) && evaluate(field, &a, *x) == field.mul(below, *y)
    });
    good.then_some((a, b))
}

/// Monic irreducible factors with their multiplicities.
fn factors(field: &Zp64, polynomial: &[Residue]) -> Vec<(Vec<Residue>, usize)> {
    let variable = Arc::new(PolyVariable::Temporary(0));
    let all = UnivariatePolynomial::from_coefficients(field, polynomial.to_vec(), variable);
    let all = all.to_multivariate::<u16>().factor().into_iter();
    all.filter(|(factor, _)| !factor.is_constant())
        .map(|(factor, order)| {
            let mut dense = vec![field.zero(); factor.degree(0) as usize + 1];
            for term in &factor {
                dense[term.exponents[0] as usize] = *term.coefficient;
            }
            let last = field.inv(&dense[dense.len() - 1]);
            dense.iter_mut().for_each(|c| *c = field.mul(*c, last));
            (dense, order)
        })
        .collect()
}

/// The field with one zero of an irreducible polynomial. An element is the list of its
/// `degree` coefficients; lists of elements are stored one after the other.
struct Extension<'a> {
    field: &'a Zp64,
    modulus: Vec<Residue>,
    degree: usize,
}

type Element = Vec<Residue>;

impl<'a> Extension<'a> {
    fn new(field: &'a Zp64, modulus: Vec<Residue>) -> Self {
        let degree = modulus.len() - 1;
        Self {
            field,
            modulus,
            degree,
        }
    }

    fn zero(&self) -> Element {
        vec![self.field.zero(); self.degree]
    }

    fn number(&self, value: Residue) -> Element {
        let mut out = self.zero();
        out[0] = value;
        out
    }

    /// A small integer.
    fn integer(&self, value: i32) -> Element {
        let size = self.field.to_element(u64::from(value.unsigned_abs()));
        self.number(if value < 0 {
            self.field.neg(size)
        } else {
            size
        })
    }

    /// The zero of the polynomial.
    fn root(&self) -> Element {
        if self.degree == 1 {
            return vec![self.field.neg(self.modulus[0])];
        }
        let mut out = self.zero();
        out[1] = self.field.one();
        out
    }

    fn is_zero(&self, a: &[Residue]) -> bool {
        a.iter().all(|a| self.field.is_zero(a))
    }

    fn add(&self, a: &mut [Residue], b: &[Residue]) {
        for (a, b) in a.iter_mut().zip(b) {
            *a = self.field.add(*a, *b);
        }
    }

    fn sub(&self, a: &mut [Residue], b: &[Residue]) {
        for (a, b) in a.iter_mut().zip(b) {
            *a = self.field.sub(*a, *b);
        }
    }

    /// Divide a polynomial by the modulus; the rest stays.
    fn reduce(&self, polynomial: &mut Vec<Residue>) {
        for power in (self.degree..polynomial.len()).rev() {
            let factor = polynomial[power];
            if self.field.is_zero(&factor) {
                continue;
            }
            let lower = &mut polynomial[power - self.degree..power];
            for (value, c) in lower.iter_mut().zip(&self.modulus) {
                self.field.sub_mul_assign(value, factor, *c);
            }
        }
        polynomial.resize(self.degree, self.field.zero());
    }

    fn mul(&self, a: &[Residue], b: &[Residue]) -> Element {
        if self.degree == 1 {
            return vec![self.field.mul(a[0], b[0])];
        }
        let mut out = vec![self.field.zero(); 2 * self.degree - 1];
        for (i, a) in a.iter().enumerate() {
            if !self.field.is_zero(a) {
                for (out, b) in out[i..].iter_mut().zip(b) {
                    self.field.add_mul_assign(out, *a, *b);
                }
            }
        }
        self.reduce(&mut out);
        out
    }

    /// Times a number of the small field.
    fn scale(&self, a: &mut [Residue], by: Residue) {
        for a in a {
            *a = self.field.mul(*a, by);
        }
    }

    /// The inverse of an element that is not zero, by Euclid's algorithm.
    fn inverse(&self, a: &[Residue]) -> Element {
        let field = self.field;
        if self.degree == 1 {
            return vec![field.inv(&a[0])];
        }
        let (mut r0, mut r1) = (self.modulus.clone(), a.to_vec());
        let (mut t0, mut t1) = (vec![], vec![field.one()]);
        trim(field, &mut r1);
        while r1.len() > 1 {
            let last = field.inv(&r1[r1.len() - 1]);
            while r0.len() >= r1.len() {
                let (shift, factor) = (r0.len() - r1.len(), field.mul(r0[r0.len() - 1], last));
                for (value, c) in r0[shift..].iter_mut().zip(&r1) {
                    field.sub_mul_assign(value, factor, *c);
                }
                trim(field, &mut r0);
                if t0.len() < shift + t1.len() {
                    t0.resize(shift + t1.len(), field.zero());
                }
                for (value, c) in t0[shift..].iter_mut().zip(&t1) {
                    field.sub_mul_assign(value, factor, *c);
                }
            }
            std::mem::swap(&mut r0, &mut r1);
            std::mem::swap(&mut t0, &mut t1);
        }
        let last = field.inv(&r1[0]);
        t1.iter_mut().for_each(|c| *c = field.mul(*c, last));
        self.reduce(&mut t1);
        t1
    }

    /// Whether the modulus divides a polynomial over the small field.
    fn divides(&self, polynomial: &[Residue]) -> bool {
        let mut rest = polynomial.to_vec();
        self.reduce(&mut rest);
        self.is_zero(&rest)
    }
}

/// The entries `N(x) / Q(x)` of the matrix by their values.
struct Sampled<'a> {
    field: &'a Zp64,
    points: &'a [Residue],
    values: &'a [Vec<Residue>],
    denominator: &'a [Residue],
    /// `Q(x_j)` over the product of all `x_j - x_i`.
    weights: Vec<Residue>,
}

impl<'a> Sampled<'a> {
    fn new(
        field: &'a Zp64,
        points: &'a [Residue],
        values: &'a [Vec<Residue>],
        denominator: &'a [Residue],
    ) -> Self {
        let weight = |(j, x): (usize, &Residue)| {
            let others = points.iter().enumerate().filter(|(i, _)| *i != j);
            let product = others.fold(field.one(), |product, (_, other)| {
                field.mul(product, field.sub(*x, *other))
            });
            field.mul(evaluate(field, denominator, *x), field.inv(&product))
        };
        Self {
            field,
            points,
            values,
            denominator,
            weights: points.iter().enumerate().map(weight).collect(),
        }
    }

    /// Degree of the numerator of an entry over the common denominator. The highest
    /// coefficients of a polynomial are sums of its values with these weights.
    fn numerator_degree(&self, entry: usize) -> usize {
        let mut terms: Vec<Residue> = self
            .weights
            .iter()
            .zip(self.values)
            .map(|(weight, values)| self.field.mul(*weight, values[entry]))
            .collect();
        let highest = self.points.len() - 1;
        for lower in 0..highest {
            let sum = terms.iter();
            if !self
                .field
                .is_zero(&sum.fold(self.field.zero(), |sum, t| self.field.add(sum, *t)))
            {
                return highest - lower;
            }
            for (term, x) in terms.iter_mut().zip(self.points) {
                *term = self.field.mul(*term, *x);
            }
        }
        0
    }

    /// For every point the factors with which its values enter the coefficients of
    /// `s^-order, ..., s^(terms - order - 1)` of the matrix, `s` the distance from the zero.
    fn expansion(&self, field: &Extension, order: usize, terms: usize) -> Vec<Vec<Element>> {
        let root = field.root();
        let distances = self.points.iter().map(|x| {
            let mut distance = root.clone();
            field.sub(&mut distance, &field.number(*x));
            distance
        });
        let distances: Vec<Element> = distances.collect();
        // The product of all `distance_j + s`.
        let mut product = vec![field.zero(); terms];
        product[0] = field.integer(1);
        for distance in &distances {
            for power in (0..terms).rev() {
                let mut value = field.mul(&product[power], distance);
                if power > 0 {
                    field.add(&mut value, &product[power - 1]);
                }
                product[power] = value;
            }
        }
        // `Q(root + s)`, by divisions by `x - root`.
        let mut rest: Vec<Element> = self.denominator.iter().map(|c| field.number(*c)).collect();
        let mut shifted = vec![];
        for _ in 0..order + terms {
            let mut carry = field.zero();
            for value in rest.iter_mut().rev() {
                let mut next = field.mul(&carry, &root);
                field.add(&mut next, value);
                *value = std::mem::replace(&mut carry, next);
            }
            // Now the quotient without its highest power, which is zero, and the rest.
            shifted.push(carry);
            rest.pop();
        }
        let below = &shifted[order..];
        let first = field.inverse(&below[0]);
        let mut inverse: Vec<Element> = vec![first.clone()];
        for power in 1..terms {
            let mut sum = field.zero();
            for lower in 0..power {
                field.sub(&mut sum, &field.mul(&inverse[lower], &below[power - lower]));
            }
            inverse.push(field.mul(&sum, &first));
        }
        let of_point = |(distance, weight): (&Element, &Residue)| {
            let over = field.inverse(distance);
            let mut lagrange: Vec<Element> = vec![];
            for power in 0..terms {
                let mut value = product[power].clone();
                if power > 0 {
                    field.sub(&mut value, &lagrange[power - 1]);
                }
                lagrange.push(field.mul(&value, &over));
            }
            let coefficient = |power: usize| {
                let mut sum = field.zero();
                for lower in 0..=power {
                    field.add(
                        &mut sum,
                        &field.mul(&lagrange[lower], &inverse[power - lower]),
                    );
                }
                field.scale(&mut sum, *weight);
                sum
            };
            (0..terms).map(coefficient).collect()
        };
        distances.iter().zip(&self.weights).map(of_point).collect()
    }

    /// The coefficient number `term` of every entry.
    fn coefficient(&self, field: &Extension, of: &[Vec<Element>], term: usize) -> Vec<Element> {
        let mut out = vec![field.zero(); self.values[0].len()];
        for (values, factors) in self.values.iter().zip(of) {
            let factor = &factors[term];
            for (out, value) in out.iter_mut().zip(values) {
                for (out, factor) in out.iter_mut().zip(factor) {
                    self.field.add_mul_assign(out, *value, *factor);
                }
            }
        }
        out
    }

    /// Order of the pole of every entry at one zero of the denominator, and whether all
    /// solutions are regular there.
    fn solutions(
        &self,
        field: &Extension,
        order: usize,
        pattern: &[(u32, u32)],
        functions: usize,
    ) -> (Vec<usize>, bool) {
        let simple = order == 1;
        let terms = order + POWERS as usize + if simple { 0 } else { 2 * SCALES as usize };
        let of = self.expansion(field, order, terms);
        let mut known: Vec<Vec<Element>> = (0..order)
            .map(|term| self.coefficient(field, &of, term))
            .collect();
        let first = |known: &[Vec<Element>], entry: usize| {
            known.iter().position(|all| !field.is_zero(&all[entry]))
        };
        let orders: Vec<usize> = (0..pattern.len())
            .map(|entry| first(&known, entry).map_or(0, |term| order - term))
            .collect();
        let scales = if simple {
            vec![0; functions]
        } else {
            known.extend((order..terms).map(|term| self.coefficient(field, &of, term)));
            let of_entry = |entry: usize| first(&known, entry).unwrap_or(terms) as i32;
            let orders: Vec<i32> = (0..pattern.len())
                .map(|entry| order as i32 - of_entry(entry))
                .collect();
            match scales(pattern, &orders, functions) {
                Some(scales) => scales,
                None => return (orders_of(&orders), false),
            }
        };
        let mut entry = |term: i32, number: usize| -> Option<Element> {
            // Coefficient of `s^term` in the matrix.
            let index = usize::try_from(term + order as i32).ok()?;
            while known.len() <= index {
                known.push(self.coefficient(field, &of, known.len()));
            }
            Some(known[index][number].clone())
        };
        let regular = all_regular(field, pattern, &scales, functions, &mut entry);
        (orders, regular)
    }
}

fn orders_of(orders: &[i32]) -> Vec<usize> {
    orders.iter().map(|&order| order.max(0) as usize).collect()
}

/// Powers `k_i >= 0` for which `u_i = s^-k_i y_i` has equations with a simple pole, for entries
/// with poles of these orders.
fn scales(pattern: &[(u32, u32)], orders: &[i32], functions: usize) -> Option<Vec<i32>> {
    let mut scales = vec![0; functions];
    loop {
        let mut changed = false;
        for (&(row, column), order) in pattern.iter().zip(orders) {
            let least = scales[row as usize] + order - 1;
            if scales[column as usize] < least {
                if least > SCALES {
                    return None;
                }
                scales[column as usize] = least;
                changed = true;
            }
        }
        if !changed {
            return Some(scales);
        }
    }
}

/// Whether the equations have as many solutions without negative powers and logarithms as
/// functions. With `u_i = s^-k_i y_i` they are `s du/ds = (B_0 + B_1 s + ...) u`, and the power
/// `p` of a solution obeys `(p - B_0) u_p = B_1 u_(p-1) + ...`. Each `p` adds as many solutions
/// as `p - B_0` has zero vectors, provided the right-hand side can be solved for; this is
/// tested with one random combination of all solutions so far.
fn all_regular(
    field: &Extension,
    pattern: &[(u32, u32)],
    scales: &[i32],
    functions: usize,
    entry: &mut impl FnMut(i32, usize) -> Option<Element>,
) -> bool {
    let lowest = -scales.iter().copied().max().unwrap_or(0);
    let mut number = 0;
    let mut random = || {
        number += 1;
        field.field.to_element(super::mix(number) >> 3)
    };
    // `B_q`, by entry of the pattern, without the part of the scales.
    let mut coefficient = |q: i32| -> Vec<Option<Element>> {
        let of_entry = |(number, &(row, column)): (usize, &(u32, u32))| {
            let term = q - 1 + scales[row as usize] - scales[column as usize];
            entry(term, number).filter(|value| !field.is_zero(value))
        };
        pattern.iter().enumerate().map(of_entry).collect()
    };
    let mut orders = vec![coefficient(0)];
    // Functions whose row of `B_0` is not zero.
    let mut active = scales.iter().map(|&k| k != 0).collect::<Vec<_>>();
    for (value, &(row, _)) in orders[0].iter().zip(pattern) {
        active[row as usize] |= value.is_some();
    }
    let rows: Vec<usize> = (0..functions).filter(|&i| active[i]).collect();
    let mut row_of = vec![None; functions];
    for (index, &function) in rows.iter().enumerate() {
        row_of[function] = Some(index);
    }
    // `p - B_0` has too few zero vectors at almost every singular surface, whatever follows.
    let most = |power: i32| {
        let columns: Vec<usize> = match power {
            0 => (0..functions).collect(),
            _ => rows.clone(),
        };
        let mut matrix = vec![vec![field.zero(); columns.len() + 1]; rows.len()];
        for (row, &function) in matrix.iter_mut().zip(&rows) {
            let own = columns.binary_search(&function);
            row[own.expect("an active function has a column")] =
                field.integer(power + scales[function]);
        }
        for (value, &(row, column)) in orders[0].iter().zip(pattern) {
            let (Some(value), Some(row)) = (value, row_of[row as usize]) else {
                continue;
            };
            if let Ok(column) = columns.binary_search(&(column as usize)) {
                field.sub(&mut matrix[row][column], value);
            }
        }
        let pivots = eliminate(field, &mut matrix, columns.len());
        columns.len() - pivots.map_or(0, |pivots| pivots.len())
    };
    if (lowest..=POWERS).map(most).sum::<usize>() < functions {
        return false;
    }
    let mut solution: Vec<Vec<Element>> = vec![];
    let mut found = 0;
    for power in lowest..=POWERS {
        let mut right = vec![field.zero(); functions];
        for (lower, u) in solution.iter().rev().enumerate() {
            while orders.len() <= lower + 1 {
                orders.push(coefficient(orders.len() as i32));
            }
            for (value, &(row, column)) in orders[lower + 1].iter().zip(pattern) {
                if let Some(value) = value {
                    let change = field.mul(value, &u[column as usize]);
                    field.add(&mut right[row as usize], &change);
                }
            }
        }
        let mut u = vec![field.zero(); functions];
        // Without a pole `p u = right` is known, and for `p = 0` a condition.
        let mut columns = rows.clone();
        if power == 0 {
            for i in (0..functions).filter(|&i| !active[i]) {
                if !field.is_zero(&right[i]) {
                    return false;
                }
                columns.push(i);
            }
        } else {
            let over = field.inverse(&field.integer(power));
            for i in (0..functions).filter(|&i| !active[i]) {
                u[i] = field.mul(&right[i], &over);
            }
        }
        let mut column_of = vec![None; functions];
        for (index, &function) in columns.iter().enumerate() {
            column_of[function] = Some(index);
        }
        // `(p - B_0) u`, with the right-hand side behind the last column.
        let mut matrix = vec![vec![field.zero(); columns.len() + 1]; rows.len()];
        for (row, &function) in matrix.iter_mut().zip(&rows) {
            let own = column_of[function].expect("an active function has a column");
            row[own] = field.integer(power + scales[function]);
            row[columns.len()] = right[function].clone();
        }
        for (value, &(row, column)) in orders[0].iter().zip(pattern) {
            let (Some(value), Some(row)) = (value, row_of[row as usize]) else {
                continue;
            };
            match column_of[column as usize] {
                Some(column) => field.sub(&mut matrix[row][column], value),
                None => {
                    let known = field.mul(value, &u[column as usize]);
                    field.add(&mut matrix[row][columns.len()], &known);
                }
            }
        }
        let Some(pivots) = eliminate(field, &mut matrix, columns.len()) else {
            return false;
        };
        found += columns.len() - pivots.len();
        // A random vector of the kernel, and the solution with it.
        let mut is_pivot = vec![false; columns.len()];
        pivots.iter().for_each(|&column| is_pivot[column] = true);
        for (column, &function) in columns.iter().enumerate() {
            if !is_pivot[column] {
                u[function] = field.number(random());
            }
        }
        for (row, &pivot) in matrix.iter().zip(&pivots) {
            let mut value = row[columns.len()].clone();
            for (column, &function) in columns.iter().enumerate() {
                if !is_pivot[column] && !field.is_zero(&row[column]) {
                    field.sub(&mut value, &field.mul(&row[column], &u[function]));
                }
            }
            u[columns[pivot]] = value;
        }
        // `y_i = s^k_i u_i` must not have negative powers.
        if (0..functions).any(|i| power + scales[i] < 0 && !field.is_zero(&u[i])) {
            return false;
        }
        if found >= functions {
            return found == functions;
        }
        solution.push(u);
    }
    false
}

/// Gauss and Jordan's elimination: the pivot of each row that is not zero, which come
/// first then, each divided by its pivot. `None` if the equations have no solution.
fn eliminate(field: &Extension, matrix: &mut [Vec<Element>], columns: usize) -> Option<Vec<usize>> {
    let mut pivots = vec![];
    for column in 0..columns {
        let done = pivots.len();
        let Some(row) = (done..matrix.len()).find(|&r| !field.is_zero(&matrix[r][column])) else {
            continue;
        };
        matrix.swap(done, row);
        let over = field.inverse(&matrix[done][column]);
        let pivot: Vec<(usize, Element)> = (column..=columns)
            .filter(|&c| !field.is_zero(&matrix[done][c]))
            .map(|c| (c, field.mul(&matrix[done][c], &over)))
            .collect();
        for (c, value) in &pivot {
            matrix[done][*c] = value.clone();
        }
        for (r, row) in matrix.iter_mut().enumerate() {
            if r == done || field.is_zero(&row[column]) {
                continue;
            }
            let factor = row[column].clone();
            for (c, value) in &pivot {
                let change = field.mul(&factor, value);
                field.sub(&mut row[*c], &change);
            }
        }
        pivots.push(column);
    }
    let rest = matrix[pivots.len()..].iter();
    let solvable = rest.into_iter().all(|row| field.is_zero(&row[columns]));
    solvable.then_some(pivots)
}
