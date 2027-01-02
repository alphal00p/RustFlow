//! Differential equations straight from an unreduced linear system.
//!
//! The functions of a connection are often known only through many sparse
//! equations between more unknowns, for example the identities of a family of
//! Feynman integrals, and through derivatives that contain unknowns outside the
//! chosen basis. Reducing the system exactly gives large rational functions. A
//! transport by [`collocation`](crate::collocation) does not need them: it needs
//! the matrix at a few points, and there one numerical elimination is enough.
//!
//! [`SystemSource::record`] eliminates once modulo a prime. It chooses the
//! pivots, drops all rows that the derivatives do not need and stores the order
//! of the operations. Every sample then repeats these operations with real
//! numbers of 3 to 12 limbs of 52 bits, eight values of the lane parameter at a
//! time, or with longer ordinary numbers where these do not suffice.
//! `docs/linear-system-source.md` describes the method, its accuracy and its
//! limits.
//!
//! # What the record rests on
//!
//! The record decides at random numbers which entries vanish, and leaves them
//! out at every later point. The numbers are residues modulo `2^62 - 57` at two
//! independent points with two values of the lane parameter. An entry is left
//! out only if it vanishes at all four combinations; if the elimination in the
//! given order needs other rows at the second point than at the first, the
//! record is refused. An exact control at a third independent point follows,
//! with all unknowns of the equations; it uses `2^61 - 1` as a second prime, since a
//! number that `2^62 - 57` divides is zero at every point. An entry that is not zero and has the
//! total degree `d` as a polynomial vanishes at one random point with a
//! probability of at most `d / 2^62`, and by accident at all of them with the
//! product of these probabilities. [`SystemSource::on_line`] repeats the control
//! at a random point of its line, and [`SystemSource::control`] at any point.
//!
//! # What a refusal means
//!
//! * *The equations do not reduce unknowns to the free ones*: with all equations
//!   used, the derivatives still contain the unknown that the message names. The
//!   equations need not be wrong; they, or the functions, are too few. Add
//!   equations that contain the unknown, or make it a function of the connection.
//! * *Other rows at two random points*, or *a denominator vanishes at a random
//!   number*: an accident of the random numbers, which another
//!   [`RecordOptions::seed`] removes.
//! * *The elimination divides by a number that vanishes*, at a point, on a line or for
//!   one value of the lane parameter: the record is good, but not there.
//! * *The record does not reproduce its equations*: something was left out that
//!   does not vanish. No sample of this record may be used; record once more with
//!   another seed. The same error with a second seed is an error of this module.
//!
//! Functions that depend on each other are no reason to refuse. The connection
//! has the independent ones only, see [`RecordReport::dependent_free`].
use crate::collocation::Wall;
use crate::{Error, Result};
use coefficient::Coefficient;
use control::ModularReplay;
use program::Program;
use record::{ModularSystem, PRIME, PRIMES, Residue, Residues};
use rug::Rational;
use serde::{Deserialize, Serialize};
use symbolica::atom::AtomCore;
use symbolica::domains::{
    Ring, RingOps,
    finite_field::{FiniteFieldCore, Zp64},
    rational::RationalField,
};
use symbolica::poly::polynomial::MultivariatePolynomial;
use symbolica::prelude::{Atom, AtomView, Symbol};

mod carried;
mod coefficient;
mod complex;
mod complex_replay;
mod control;
mod floats;
mod lengths;
mod limbs;
mod loss;
mod program;
mod record;
mod relations;
mod replay;
mod residues;
mod sample;
mod surfaces;
#[cfg(test)]
mod tests;
mod way;
mod witness;

/// For the kernels of [`crate::wide`]: the operations of [`limbs::Vector`] in each way.
#[cfg(target_arch = "x86_64")]
pub(crate) const NATIVE_512: limbs::avx512::Native = limbs::avx512::Native;
#[cfg(target_arch = "x86_64")]
pub(crate) const NATIVE_2: limbs::avx2::Native = limbs::avx2::Native;
pub(crate) const NATIVE_PLAIN: limbs::Portable = limbs::Portable;

pub use relations::{AllValues, NOT_ONE_VALUE, StartReport};
pub use sample::{LaneRow, Word};
pub use surfaces::{REGULAR, RegularAt, SingularSurfaces, SurfaceOptions, SurfaceReport};
pub use way::{Crossing, OnTheWay};

/// Version of the meaning of the numbers, part of every identity.
const METHOD: &str = "rustflow.linear-source.v2";

/// A coefficient of the system.
pub type SystemPolynomial = MultivariatePolynomial<RationalField, u16>;

/// Sparse homogeneous equations `sum_j c_ij I_j = 0` between unknowns, and the
/// derivatives of some of them.
///
/// Unknowns and coefficients are referred to by their numbers.
#[derive(Clone, Debug)]
pub struct LinearSystem {
    /// The variables of the points.
    pub variables: Vec<Symbol>,
    /// The parameter whose values are carried side by side, for example the
    /// dimensional regulator.
    pub parameter: Symbol,
    /// Polynomials in the variables and the parameter.
    pub coefficients: Vec<SystemPolynomial>,
    /// Every equation as unknown and coefficient. Equations may depend on each
    /// other.
    pub rows: Vec<Vec<(u32, u32)>>,
    /// All unknowns from the lowest to the highest. When the needed rows are
    /// chosen, the equations express high unknowns by low ones, and the free
    /// unknowns count as lower than all others.
    pub order: Vec<u32>,
    /// The functions, in the order of the rows of their derivatives. If the
    /// equations express some by lower ones, only the others are functions of the
    /// connection, see [`SystemSource::functions`].
    pub free: Vec<u32>,
    /// Their derivatives.
    pub derivatives: DerivativeRows,
    /// Known singular surfaces of the functions. A transport cannot notice one that is
    /// missing here if it lies in a gap between two of its points, unless
    /// [`SystemSource::singular_surfaces`] has found them all.
    pub walls: Vec<Wall>,
}

/// Derivatives of the free unknowns: with `v` a variable,
/// `d I_free[r] / dv = sum_k numerator_rvk I_k / denominator_v`.
#[derive(Clone, Debug, Default)]
pub struct DerivativeRows {
    /// The coefficient that is the common denominator, by variable.
    pub denominators: Vec<u32>,
    /// The terms of every free unknown.
    pub rows: Vec<Vec<DerivativeTerm>>,
}

/// One term of a derivative.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DerivativeTerm {
    /// Number of the variable.
    pub variable: u32,
    /// The unknown.
    pub unknown: u32,
    /// The coefficient in the numerator.
    pub numerator: u32,
}

/// Choices of a record.
#[derive(Clone, Debug, Default)]
pub struct RecordOptions {
    /// Unknowns that words given to [`SystemSource::reduce_words`] may contain,
    /// besides the free ones. The equations need not reduce each of them.
    pub words: Vec<u32>,
    /// Start of the random numbers.
    pub seed: u64,
}

/// What a record found.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct RecordReport {
    /// Equations that were given, and those that are used.
    pub rows: [usize; 2],
    /// Free unknowns that the equations express by lower free ones, or an
    /// equation is wrong. They are no functions of the connection: they follow
    /// from the others at any point, see [`SystemSource::all_values`].
    pub dependent_free: Vec<u32>,
    /// How many of these relations there are for every block of the pattern: the
    /// last block with a function that expresses the dependent one. One that
    /// vanishes counts for the first block.
    pub relations: Vec<u32>,
    /// Unknowns that are not free and that the equations leave in the unknowns
    /// of [`RecordOptions::words`]. A word is refused unless they cancel in it.
    pub open: Vec<u32>,
    /// Products of one sample whose result is constant, depends on the lane, on
    /// the point, and on both.
    pub products: [usize; 4],
    /// Used rows that are formed once for a line.
    pub fixed_rows: usize,
    /// Entries of the matrix that can differ from zero.
    pub entries: usize,
}

/// A term of a coefficient of the matrix: variable, numerator, denominator.
type DerivedTerm = (u32, u32, u32);

/// A supplier of the matrix of a connection from a [`LinearSystem`].
#[derive(Clone, Debug)]
pub struct SystemSource {
    walls: Vec<Wall>,
    variables: Vec<Symbol>,
    parameter: Symbol,
    pattern: crate::collocation::BlockPattern,
    stored: Stored,
    /// See [`Self::with_surfaces`].
    surfaces: Option<std::sync::Arc<SingularSurfaces>>,
    /// Zeros of the surfaces without a formula on the lines so far.
    found_on: surfaces::FoundOn,
}

/// Everything of a source that is written to files.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
struct Stored {
    method: String,
    identity: String,
    variables: Vec<String>,
    parameter: String,
    walls: Vec<(String, String)>,
    coefficients: Vec<Coefficient>,
    /// Numbers after the coefficients: derivatives along a line, as sums over
    /// the variables.
    derived: Vec<Vec<DerivedTerm>>,
    program: Program,
    /// Unknown by column.
    unknowns: Vec<u32>,
    /// The free unknowns of the system, the dependent ones included.
    functions: Vec<u32>,
    /// Highest unknown number and one.
    dimension: u32,
    seed: u64,
    report: RecordReport,
}

/// Start of a file with a source, followed by the digest of the rest.
const MAGIC: &[u8; 8] = b"RFLOWLS1";

impl SystemSource {
    /// Choose pivots and order for `system`, once for all points and lanes.
    ///
    /// Refused are systems that do not reduce the derivatives to the free
    /// unknowns, and records that fail one of the controls described
    /// [above](self).
    pub fn record(system: &LinearSystem, options: &RecordOptions) -> Result<Self> {
        validate(system, options)?;
        let coefficients = system
            .coefficients
            .iter()
            .map(|c| Coefficient::new(c, &system.variables, system.parameter))
            .collect::<Result<Vec<_>>>()?;
        let terms = system.derivatives.rows.iter().flatten();
        for variable in terms.map(|term| term.variable as usize) {
            let denominator = system.derivatives.denominators[variable] as usize;
            if coefficients[denominator].is_zero() {
                return Err(Error::InvalidInput(format!(
                    "linear system: the denominator of the derivatives by {} is zero",
                    system.variables[variable]
                )));
            }
        }
        let field = Zp64::new(PRIME);
        let random = Random::new(options.seed);
        let points = [0, 1, 2, 3]
            .map(|q| ModularPoint::random(&field, &random, system.variables.len(), q >> 1, q & 1));
        let numbers = |derived: &[Vec<DerivedTerm>]| -> Result<[Vec<Residue>; 4]> {
            let values = points
                .each_ref()
                .map(|at| at.values(&field, &coefficients, derived));
            let [Some(a), Some(b), Some(c), Some(d)] = values else {
                return Err(unlucky());
            };
            Ok([a, b, c, d])
        };
        let residues = |rows: &[Vec<(u32, u32)>], numbers: &[Vec<Residue>; 4]| {
            let value =
                |number: u32| -> Residues { numbers.each_ref().map(|v| v[number as usize]) };
            let row = |row: &Vec<(u32, u32)>| {
                let entries = row
                    .iter()
                    .map(|&(unknown, number)| (unknown, value(number)));
                let zero = |entry: &(u32, Residues)| entry.1.iter().all(|v| field.is_zero(v));
                entries.filter(|entry| !zero(entry)).collect()
            };
            rows.iter().map(row).collect::<Vec<Vec<_>>>()
        };
        // Functions first, all others after them.
        let mut level = vec![2_u8; system.order.len()];
        for &unknown in &system.free {
            level[unknown as usize] = 0;
        }
        let mut modular = ModularSystem {
            field: field.clone(),
            rows: residues(&system.rows, &numbers(&[])?),
            targets: vec![],
            rank: rank(system, &level),
            free_list: system.free.clone(),
            free: level.iter().map(|&level| level == 0).collect(),
        };
        let other_rows = || {
            Error::Reduction(
                "the elimination needs other rows at two random points; take another seed".into(),
            )
        };
        let mut passes = [0, 3].map(|q| modular.first_pass(q));
        let dependent = passes[0].dependent.clone();
        if dependent != passes[1].dependent {
            return Err(other_rows());
        }
        let mut words = options.words.clone();
        if !dependent.is_empty() {
            // Functions that the equations express by others become unknowns, the
            // lowest of all, and words. No row can relate the others any more.
            for &unknown in &dependent {
                level[unknown as usize] = 1;
            }
            words.extend(&dependent);
            modular.free = level.iter().map(|&level| level == 0).collect();
            modular.free_list.retain(|&u| level[u as usize] == 0);
            modular.rank = rank(system, &level);
            passes = [0, 3].map(|q| modular.first_pass(q));
        }
        if modular.free_list.is_empty() || passes.iter().any(|pass| !pass.dependent.is_empty()) {
            return Err(Error::Reduction(
                "by the equations no function is left that others do not express".into(),
            ));
        }
        let (derived, targets) = derivatives(system, &modular.free, coefficients.len());
        modular.targets = residues(&targets, &numbers(&derived)?);
        let first = modular.needed(&passes[0], &words, 0);
        if first != modular.needed(&passes[1], &words, 3) {
            return Err(other_rows());
        }
        if let Some(unknown) = first.open.first() {
            return Err(Error::Reduction(format!(
                "the equations do not reduce {} unknowns to the free ones, among them unknown \
                 {unknown}: more equations are needed, or further free unknowns",
                first.open.len()
            )));
        }
        drop(passes);
        modular.rows = first
            .rows
            .iter()
            .map(|&row| std::mem::take(&mut modular.rows[row as usize]))
            .collect();
        let used = first.rows.len();
        let terms = |row: usize| match row.checked_sub(used) {
            None => system.rows[first.rows[row] as usize].clone(),
            Some(target) => targets[target].clone(),
        };
        let fixed = |number: u32| {
            let coefficient = coefficients.get(number as usize);
            coefficient.is_some_and(Coefficient::is_fixed)
        };
        let recorded = modular
            .second_pass()
            .program(&modular, &words, terms, fixed)?;
        let program = recorded.program;
        let report = RecordReport {
            rows: [system.rows.len(), program.pivots],
            dependent_free: dependent,
            relations: vec![],
            open: recorded.open,
            products: recorded.products,
            fixed_rows: program.fixed.iter().filter(|&&fixed| fixed).count(),
            entries: (program.pivots..program.terms.len())
                .map(|row| program.entries.get(row).len())
                .sum(),
        };
        let name = |symbol: Symbol| Atom::var(symbol).to_canonical_string();
        let stored = Stored {
            method: METHOD.into(),
            identity: identity(system, &coefficients),
            variables: system.variables.iter().map(|&v| name(v)).collect(),
            parameter: name(system.parameter),
            walls: system
                .walls
                .iter()
                .map(|wall| (wall.name.clone(), wall.form.to_canonical_string()))
                .collect(),
            coefficients,
            derived,
            program,
            unknowns: recorded.unknowns,
            functions: system.free.clone(),
            dimension: system.order.len() as u32,
            seed: options.seed,
            report,
        };
        let mut source = Self::from_stored(
            stored,
            system.variables.clone(),
            system.parameter,
            system.walls.clone(),
        )?;
        for prime in PRIMES {
            let field = Zp64::new(prime);
            let at = ModularPoint::random(&field, &random, source.variables.len(), 2, 2);
            source.control_at(&field, &random, &at, &at)?;
        }
        let at = ModularPoint::random(&field, &random, source.variables.len(), 2, 2);
        source.stored.report.relations = source.relations_by_block(&field, &random, &at)?;
        Ok(source)
    }

    fn from_stored(
        stored: Stored,
        variables: Vec<Symbol>,
        parameter: Symbol,
        walls: Vec<Wall>,
    ) -> Result<Self> {
        let program = &stored.program;
        let mut entries = vec![];
        for target in 0..program.targets() {
            for &column in program.entries.get(program.pivots + target) {
                entries.push((target as u32, column - program.pivots as u32));
            }
        }
        Ok(Self {
            pattern: crate::collocation::BlockPattern::new(program.free, entries)?,
            walls,
            variables,
            parameter,
            stored,
            surfaces: None,
            found_on: Default::default(),
        })
    }

    /// What the record found.
    pub fn report(&self) -> &RecordReport {
        &self.stored.report
    }

    /// Exact control of the record at one point and one value of the parameter:
    /// whether the entries of the matrix that it states are all that there are.
    /// It replays the elimination modulo a prime with new random factors for the
    /// rows, and costs about a tenth of one sample.
    pub fn control(&self, at: &crate::collocation::ExactPoint, lane: &Rational) -> Result<()> {
        let (from, step) = self.way(&crate::collocation::Line {
            from: at.clone(),
            to: at.clone(),
        })?;
        self.control_on_way(&from, &step, &Rational::new(), lane)
    }

    /// The control at a point `from + x step`. The direction of the derivative
    /// is random, since the direction of a line may hide an entry.
    fn control_on_way(
        &self,
        from: &[Rational],
        step: &[Rational],
        x: &Rational,
        lane: &Rational,
    ) -> Result<()> {
        let random = Random::new(self.stored.seed);
        for prime in PRIMES {
            let field = Zp64::new(prime);
            let mut at = ModularPoint::random(&field, &random, self.variables.len(), 3, 3);
            for (value, (from, step)) in at.point.iter_mut().zip(from.iter().zip(step)) {
                let exact = Rational::from(step * x) + from;
                *value = coefficient::residue(&field, &exact).ok_or_else(unlucky)?;
            }
            at.lane = coefficient::residue(&field, lane).ok_or_else(unlucky)?;
            // The fixed rows at another point: a wrong mark is seen.
            let mut other = ModularPoint::random(&field, &random, self.variables.len(), 4, 4);
            other.lane = at.lane;
            self.control_at(&field, &random, &at, &other)?;
        }
        Ok(())
    }

    /// The control at residues, with the rows that are formed once for a line at
    /// other values of the variables.
    fn control_at(
        &self,
        field: &Zp64,
        random: &Random,
        at: &ModularPoint,
        fixed_at: &ModularPoint,
    ) -> Result<()> {
        let stored = &self.stored;
        let (Some(numbers), Some(early)) = (
            at.values(field, &stored.coefficients, &stored.derived),
            fixed_at.values(field, &stored.coefficients, &stored.derived),
        ) else {
            return Err(unlucky());
        };
        let replay = ModularReplay::new(field, &stored.program, &numbers, &early);
        let factor = |target: usize| random.residue(field, &[9, target as u64]);
        if let Some(row) = replay.zero_pivot {
            return Err(Error::Numerical(format!(
                "the pivot of unknown {} vanishes at the point of the control, where the record \
                 cannot be used; this says nothing against it",
                stored.unknowns[row]
            )));
        }
        if replay.is_complete(field, &stored.program, &numbers, factor) {
            Ok(())
        } else {
            Err(Error::Numerical(
                "the record does not reproduce its equations modulo a prime".into(),
            ))
        }
    }

    /// The source as bytes for a file. [`Self::from_bytes`] refuses them after
    /// any change.
    pub fn to_bytes(&self) -> Result<Vec<u8>> {
        let payload = bincode::serde::encode_to_vec(&self.stored, bincode::config::standard())
            .map_err(|error| Error::Cache(format!("a linear source cannot be stored: {error}")))?;
        let mut out = MAGIC.to_vec();
        out.extend(blake3::hash(&payload).as_bytes());
        out.extend(payload);
        Ok(out)
    }

    /// Read a source from the bytes of [`Self::to_bytes`].
    pub fn from_bytes(bytes: &[u8]) -> Result<Self> {
        let refuse = |why: &str| Error::Cache(format!("no stored linear source: {why}"));
        let rest = bytes
            .strip_prefix(MAGIC.as_slice())
            .ok_or_else(|| refuse("wrong start"))?;
        let (digest, payload) = rest
            .split_at_checked(blake3::OUT_LEN)
            .ok_or_else(|| refuse("too short"))?;
        if blake3::hash(payload).as_bytes() != digest {
            return Err(refuse("the digest does not match the content"));
        }
        let (stored, length): (Stored, usize) =
            decode(payload).map_err(|error| refuse(&error.to_string()))?;
        if length != payload.len() {
            return Err(refuse("bytes after the end"));
        }
        if stored.method != METHOD {
            return Err(refuse("written by another version of the method"));
        }
        if !stored.is_consistent() {
            return Err(refuse("numbers out of range"));
        }
        let atom = |text: &str| {
            Atom::parse(text, "rustflow", Default::default()).map_err(|e| refuse(&e.to_string()))
        };
        let symbol = |text: &String| match atom(text)?.as_view() {
            AtomView::Var(variable) => Ok(variable.get_symbol()),
            _ => Err(refuse("a variable is no symbol")),
        };
        let variables = stored.variables.iter().map(symbol).collect::<Result<_>>()?;
        let parameter = symbol(&stored.parameter)?;
        let wall = |(name, form): &(String, String)| {
            let (name, form) = (name.clone(), atom(form)?);
            Ok(Wall { name, form })
        };
        let walls = stored.walls.iter().map(wall).collect::<Result<_>>()?;
        Self::from_stored(stored, variables, parameter, walls)
    }
}

impl Stored {
    /// Whether all numbers refer to something.
    fn is_consistent(&self) -> bool {
        let program = &self.program;
        let rows = program.terms.len();
        let known = program.known();
        let numbers = self.coefficients.len() + self.derived.len();
        let lists = program.terms.consistent()
            && program.steps.consistent()
            && program.entries.consistent()
            && program.others.consistent();
        let terms = |row: usize| program.terms.get(row).iter().chain(program.others.get(row));
        lists
            && [
                &program.steps.len(),
                &program.entries.len(),
                &program.others.len(),
            ]
            .iter()
            .all(|&&length| length == rows)
            && rows == program.pivots + program.free
            && program.fixed.len() == program.pivots
            && self.unknowns.len() == known + program.left_out as usize
            && self
                .unknowns
                .iter()
                .chain(&self.functions)
                .all(|&unknown| unknown < self.dimension)
            && self.functions.len() == program.free + self.report.dependent_free.len()
            && (0..rows).all(|row| {
                // The rows of the matrix contain free unknowns only.
                let columns = if row < program.pivots {
                    row + 1..known
                } else {
                    program.pivots..program.pivots + program.free
                };
                let entry = |column: &u32| columns.contains(&(*column as usize));
                program.steps.get(row).is_sorted_by(|a, b| a < b)
                    && program
                        .steps
                        .get(row)
                        .iter()
                        .all(|&step| (step as usize) < row.min(program.pivots))
                    && program.entries.get(row).iter().all(entry)
                    && terms(row).all(|&(column, number)| {
                        (column as usize) < self.unknowns.len() && (number as usize) < numbers
                    })
            })
            && self.derived.iter().flatten().all(|&(variable, a, b)| {
                (variable as usize) < self.variables.len()
                    && (a.max(b) as usize) < self.coefficients.len()
            })
            && self
                .coefficients
                .iter()
                .flat_map(Coefficient::variables)
                .all(|variable| (variable as usize) < self.variables.len())
    }
}

/// Position of every unknown in the order of elimination: by `level`, and by the
/// order of the system within a level.
fn rank(system: &LinearSystem, level: &[u8]) -> Vec<u32> {
    let mut order = system.order.clone();
    order.sort_by_key(|&unknown| level[unknown as usize]);
    let mut rank = vec![0; order.len()];
    for (unknown, position) in order.into_iter().zip(0..) {
        rank[unknown as usize] = position;
    }
    rank
}

/// The derivatives of the functions in `free` along a line, with equal
/// coefficients once: the coefficients, numbered from `next`, and for every
/// function its terms by unknown and coefficient.
#[expect(clippy::type_complexity)]
fn derivatives(
    system: &LinearSystem,
    free: &[bool],
    next: usize,
) -> (Vec<Vec<DerivedTerm>>, Vec<Vec<(u32, u32)>>) {
    let mut derived: Vec<Vec<DerivedTerm>> = vec![];
    let mut numbers = std::collections::HashMap::new();
    let mut targets = vec![];
    for (function, row) in system.free.iter().zip(&system.derivatives.rows) {
        if !free[*function as usize] {
            continue;
        }
        let mut terms = std::collections::BTreeMap::<u32, Vec<DerivedTerm>>::new();
        for term in row {
            let denominator = system.derivatives.denominators[term.variable as usize];
            terms.entry(term.unknown).or_default().push((
                term.variable,
                term.numerator,
                denominator,
            ));
        }
        let mut target = vec![];
        for (unknown, mut sum) in terms {
            sum.sort_unstable();
            let next = (next + derived.len()) as u32;
            let number = *numbers.entry(sum).or_insert_with_key(|sum| {
                derived.push(sum.clone());
                next
            });
            target.push((unknown, number));
        }
        targets.push(target);
    }
    (derived, targets)
}

/// Decode a source, with a limit on the memory that lengths in the bytes can ask for: at
/// least 64 times their number, which is more than any stored number needs.
fn decode<T: serde::de::DeserializeOwned>(
    bytes: &[u8],
) -> std::result::Result<(T, usize), bincode::error::DecodeError> {
    const fn power(bits: u32) -> usize {
        if bits < usize::BITS {
            1 << bits
        } else {
            usize::MAX
        }
    }
    macro_rules! with_limit {
        ($($bits:literal),*) => {
            $(if bytes.len() <= const { power($bits) / 64 } {
                let config = bincode::config::standard().with_limit::<{ power($bits) }>();
                return bincode::serde::decode_from_slice(bytes, config);
            })*
        };
    }
    with_limit!(24, 28, 32, 36, 40);
    bincode::serde::decode_from_slice(bytes, bincode::config::standard())
}

fn unlucky() -> Error {
    Error::Numerical("a denominator vanishes at a random number; take another seed".into())
}

/// Digest of everything that the values of the functions depend on.
fn identity(system: &LinearSystem, coefficients: &[Coefficient]) -> String {
    let mut hasher = blake3::Hasher::new();
    let mut part = |bytes: &[u8]| {
        hasher.update(&(bytes.len() as u64).to_le_bytes());
        hasher.update(bytes);
    };
    part(METHOD.as_bytes());
    let name = |symbol: Symbol| Atom::var(symbol).to_canonical_string();
    for &symbol in system.variables.iter().chain([&system.parameter]) {
        part(name(symbol).as_bytes());
    }
    let numbers = |list: &[(u32, u32)]| -> Vec<u8> {
        let numbers = list.iter().flat_map(|&(a, b)| [a, b]);
        numbers.flat_map(u32::to_le_bytes).collect()
    };
    for coefficient in coefficients {
        let bytes = bincode::serde::encode_to_vec(coefficient, bincode::config::standard());
        part(&bytes.expect("exact numbers are written as text"));
    }
    for row in &system.rows {
        part(&numbers(row));
    }
    for list in [
        &system.order,
        &system.free,
        &system.derivatives.denominators,
    ] {
        let list = list.iter().flat_map(|number| number.to_le_bytes());
        part(&list.collect::<Vec<_>>());
    }
    for row in &system.derivatives.rows {
        let row: Vec<(u32, u32)> = row
            .iter()
            .flat_map(|term| [(term.variable, term.unknown), (term.numerator, 0)])
            .collect();
        part(&numbers(&row));
    }
    for wall in &system.walls {
        part(wall.name.as_bytes());
        part(wall.form.to_canonical_string().as_bytes());
    }
    hasher.finalize().to_hex().to_string()
}

/// Refuse numbers that refer to nothing.
fn validate(system: &LinearSystem, options: &RecordOptions) -> Result<()> {
    let refuse = |why: String| Err(Error::InvalidInput(format!("linear system: {why}")));
    let unknowns = system.order.len();
    let mut seen = vec![false; unknowns];
    for &unknown in &system.order {
        if unknown as usize >= unknowns || std::mem::replace(&mut seen[unknown as usize], true) {
            return refuse(format!(
                "the order names unknown {unknown} twice or without need"
            ));
        }
    }
    if system.variables.contains(&system.parameter) {
        return refuse("the lane parameter is also a variable".into());
    }
    for (index, variable) in system.variables.iter().enumerate() {
        if system.variables[..index].contains(variable) {
            return refuse(format!("the variable {variable} is given twice"));
        }
    }
    let coefficients = system.coefficients.len() as u32;
    for (index, row) in system.rows.iter().enumerate() {
        let mut unknowns_of_row: Vec<u32> = row.iter().map(|entry| entry.0).collect();
        unknowns_of_row.sort_unstable();
        if unknowns_of_row
            .last()
            .is_some_and(|&last| last as usize >= unknowns)
            || unknowns_of_row.windows(2).any(|pair| pair[0] == pair[1])
            || row.iter().any(|entry| entry.1 >= coefficients)
        {
            return refuse(format!(
                "row {index} has an unknown twice or a number out of range"
            ));
        }
    }
    let mut free = system.free.clone();
    free.sort_unstable();
    if free.is_empty()
        || free.windows(2).any(|pair| pair[0] == pair[1])
        || free
            .iter()
            .chain(&options.words)
            .any(|&u| u as usize >= unknowns)
    {
        return refuse("free unknowns or words are missing, given twice or out of range".into());
    }
    let derivatives = &system.derivatives;
    if derivatives.rows.len() != free.len()
        || derivatives.denominators.len() != system.variables.len()
    {
        return refuse(
            "one derivative is needed for every free unknown and one denominator for every variable"
                .into(),
        );
    }
    let out_of_range = |term: &DerivativeTerm| {
        term.variable as usize >= system.variables.len()
            || term.unknown as usize >= unknowns
            || term.numerator >= coefficients
    };
    if derivatives.rows.iter().flatten().any(out_of_range)
        || derivatives.denominators.iter().any(|&d| d >= coefficients)
    {
        return refuse("a derivative has a number out of range".into());
    }
    Ok(())
}

/// Residues that are fixed by a seed and look random.
struct Random(u64);

impl Random {
    fn new(seed: u64) -> Self {
        Self(seed)
    }

    fn residue(&self, field: &Zp64, index: &[u64]) -> Residue {
        field.to_element(self.integer(index) % field.get_prime())
    }

    fn integer(&self, index: &[u64]) -> u64 {
        let mut hasher = blake3::Hasher::new();
        hasher.update(METHOD.as_bytes());
        for number in [self.0].iter().chain(index) {
            hasher.update(&number.to_le_bytes());
        }
        let digest = hasher.finalize();
        let mut bytes = [0; 8];
        bytes.copy_from_slice(&digest.as_bytes()[..8]);
        u64::from_le_bytes(bytes)
    }
}

/// A number that looks random (the last step of splitmix64).
fn mix(number: u64) -> u64 {
    let z = number.wrapping_add(1).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    let z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    let z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

/// Residues of a point, of the direction of a line and of the parameter.
struct ModularPoint {
    point: Vec<Residue>,
    direction: Vec<Residue>,
    lane: Residue,
}

impl ModularPoint {
    fn random(field: &Zp64, random: &Random, variables: usize, point: u64, lane: u64) -> Self {
        let list = |kind: u64| {
            let of_variable = |v: usize| random.residue(field, &[kind, point, v as u64]);
            (0..variables).map(of_variable).collect()
        };
        Self {
            point: list(0),
            direction: list(1),
            lane: random.residue(field, &[2, lane]),
        }
    }

    /// Residues of all coefficients and derived coefficients.
    fn values(
        &self,
        field: &Zp64,
        coefficients: &[Coefficient],
        derived: &[Vec<DerivedTerm>],
    ) -> Option<Vec<Residue>> {
        let mut out = coefficients
            .iter()
            .map(|coefficient| coefficient.residue(field, &self.point, self.lane))
            .collect::<Option<Vec<_>>>()?;
        let mut inverses = std::collections::HashMap::new();
        for terms in derived {
            let mut sum = field.zero();
            for &(variable, numerator, denominator) in terms {
                let inverse = match inverses.get(&denominator) {
                    Some(&inverse) => inverse,
                    None => {
                        let inverse = field.try_inv(&out[denominator as usize])?;
                        inverses.insert(denominator, inverse);
                        inverse
                    }
                };
                let value = field.mul(out[numerator as usize], inverse);
                field.add_mul_assign(&mut sum, value, self.direction[variable as usize]);
            }
            out.push(sum);
        }
        Some(out)
    }
}
