//! Suppliers of the matrix.
use super::arithmetic::{Words, combination, dispatch, words_for};
use super::{
    BlockPattern, ConnectionSource, LaneSet, Line, LineConnection, SampleReport, SampleValues, Wall,
};
use crate::algebraic::connection::{ExactConnection, Polynomial, Radicand, epsilon_coefficients};
use crate::algebraic::{AlgebraicKinematicSystem, SquareRoot};
use crate::kinematics::KinematicSystem;
use crate::patch_kernel::{RationalSystem, scalar::KernelScalar};
use crate::{Error, Result, RunContext};
use rug::{Assign, Complex, Float, Integer, Rational, ops::NegAssign};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::ops::Range;
use std::sync::{Arc, OnceLock};
use symbolica::domains::integer::{Integer as SymbolicaInteger, MultiPrecisionInteger};
use symbolica::poly::factor::Factorize;
use symbolica::prelude::{Atom, AtomCore, PolyVariable, Q, Symbol, Z, symbol};

/// Bits that an evaluation keeps beyond the request before it is repeated with
/// more of them.
const MARGIN: u32 = 40;
/// Bits beyond the request that decide that a sum of cancelling terms is zero.
const RESOLUTION: u32 = 1 << 12;
/// Bits at which the sums that vanish on a whole line are found.
const VANISHING: u32 = 640;

/// Real or complex numbers of the evaluations.
trait Number: KernelScalar {
    /// Exponent of the larger part; `None` for zero.
    fn size(&self) -> Option<i32>;
    /// `self += c x` for an integer `c`.
    fn add_multiple(&mut self, x: &Self, c: &Integer, scratch: &mut Self);
    fn scale(&mut self, c: &Rational);
    fn negate(&mut self);
    /// Real and imaginary part.
    fn split(&self) -> [Option<&Float>; 2];
    fn from_parts(real: Float, imaginary: Float, bits: u32) -> Self;
    /// Set an entry to `real + i imaginary`.
    fn write(
        real: &Self,
        imaginary: &Self,
        out: &mut SampleValues,
        entry: usize,
        lane: usize,
    ) -> Result<()>;
}

impl Number for Float {
    fn size(&self) -> Option<i32> {
        self.get_exp()
    }
    fn add_multiple(&mut self, x: &Self, c: &Integer, scratch: &mut Self) {
        scratch.assign(x * c);
        *self += &*scratch;
    }
    fn scale(&mut self, c: &Rational) {
        *self *= c;
    }
    fn negate(&mut self) {
        self.neg_assign();
    }
    fn split(&self) -> [Option<&Float>; 2] {
        [Some(self), None]
    }
    fn from_parts(real: Float, _: Float, bits: u32) -> Self {
        Float::with_val(bits, real)
    }
    fn write(
        real: &Self,
        imaginary: &Self,
        out: &mut SampleValues,
        entry: usize,
        lane: usize,
    ) -> Result<()> {
        out.set_parts(entry, lane, real, Some(imaginary))
    }
}

impl Number for Complex {
    fn size(&self) -> Option<i32> {
        self.real().get_exp().max(self.imag().get_exp())
    }
    fn add_multiple(&mut self, x: &Self, c: &Integer, scratch: &mut Self) {
        scratch.assign(x * c);
        *self += &*scratch;
    }
    fn scale(&mut self, c: &Rational) {
        *self *= c;
    }
    fn negate(&mut self) {
        self.neg_assign();
    }
    fn split(&self) -> [Option<&Float>; 2] {
        [Some(self.real()), Some(self.imag())]
    }
    fn from_parts(real: Float, imaginary: Float, bits: u32) -> Self {
        Complex::with_val(bits, (real, imaginary))
    }
    fn write(
        real: &Self,
        imaginary: &Self,
        out: &mut SampleValues,
        entry: usize,
        lane: usize,
    ) -> Result<()> {
        let turned = imaginary.clone().mul_i(false);
        out.set(entry, lane, &Complex::with_val(real.prec(), real + &turned))
    }
}

/// The sums of one evaluation, in their order.
#[derive(Default)]
struct Account<'a> {
    /// Which sums are known to vanish.
    vanishing: &'a [bool],
    /// Whether complete cancellation means zero.
    decide: bool,
    /// Largest number of cancelled bits.
    lost: u32,
    /// The same without the sums that cancelled completely: the terms of later
    /// sums can have lost that many.
    before: u32,
    /// Which sums cancelled completely.
    cancelled: Vec<bool>,
}

/// A sum with the size of its largest term, which gives the bits that
/// cancellations cost.
struct Watched<N> {
    sum: N,
    largest: Option<i32>,
}

impl<N: Number> Watched<N> {
    fn new(bits: u32) -> Self {
        Self {
            sum: N::zero(bits),
            largest: None,
        }
    }

    fn see(&mut self, term: &N) {
        self.largest = self.largest.max(term.size());
    }

    fn add(&mut self, term: &N) {
        self.see(term);
        self.sum.add_ref(term);
    }

    /// The sum. One that cancels to the resolution of `bits` is zero if the
    /// account decides so.
    fn finish(mut self, bits: u32, account: &mut Account<'_>) -> N {
        let index = account.cancelled.len();
        account.cancelled.push(false);
        if account.vanishing.get(index) == Some(&true) {
            self.sum.set_zero();
            return self.sum;
        }
        if let Some(largest) = self.largest {
            let cancelled = match self.sum.size() {
                Some(size) => largest.saturating_sub(size).max(0) as u32,
                None => bits,
            };
            account.cancelled[index] = cancelled + account.before + 24 >= bits;
            if !account.cancelled[index] {
                account.before = account.before.max(cancelled);
            }
            if account.decide && account.cancelled[index] {
                self.sum.set_zero();
            } else {
                account.lost = account.lost.max(cancelled);
            }
        }
        self.sum
    }
}

/// Repeat `evaluate(bits, account)` with more bits until cancellations
/// leave `bits` good ones. `None` stands for a pole.
fn resolved<T>(
    bits: u32,
    vanishing: &[bool],
    evaluate: impl Fn(u32, &mut Account<'_>) -> Option<T>,
) -> (Option<T>, SampleReport) {
    let mut working = bits + MARGIN;
    loop {
        let decide = working > bits + RESOLUTION;
        let mut account = Account {
            vanishing,
            decide,
            ..Default::default()
        };
        let result = evaluate(working, &mut account);
        let lost = account.lost;
        let needed = bits + lost + 8;
        if needed <= working || decide {
            let report = SampleReport {
                lost_bits: needed.saturating_sub(working),
                pole: result.is_none(),
            };
            return (result, report);
        }
        working = if lost + 16 >= working {
            // Nothing is left: an exact zero, or far more bits are needed.
            bits + RESOLUTION + 1
        } else {
            needed + MARGIN
        };
    }
}

/// The matrix from exact equations: rational functions in one variable, or
/// rational and algebraic functions in several variables and the parameter of
/// the lanes. Its false poles need no declaration; a way close to several of them can be
/// refused, see `docs/collocation.md`.
#[derive(Clone, Debug)]
pub struct ExplicitSource {
    identity: String,
    walls: Vec<Wall>,
    kind: Kind,
}

#[derive(Clone, Debug)]
enum Kind {
    Rational {
        variable: Symbol,
        lanes: LaneSet,
        systems: Vec<RationalSystem>,
    },
    Connection {
        connection: Arc<ExactConnection>,
        parameter: Symbol,
        /// Whether the parameter is a variable of the connection instead of
        /// its expansion parameter.
        inside: bool,
    },
}

/// Digest of the parts of a source; every part is delimited.
fn digest(parts: impl IntoIterator<Item = String>, walls: &[Wall]) -> String {
    let mut hasher = blake3::Hasher::new();
    hasher.update(b"rustflow.collocation.source.v1");
    let walls = walls
        .iter()
        .flat_map(|wall| [wall.name.clone(), wall.form.to_canonical_string()]);
    for part in parts.into_iter().chain(walls) {
        hasher.update(&(part.len() as u64).to_le_bytes());
        hasher.update(part.as_bytes());
    }
    hasher.finalize().to_hex().to_string()
}

impl ExplicitSource {
    /// From systems in one `variable`, one for every value of the lanes.
    pub fn from_rational(
        variable: Symbol,
        lanes: LaneSet,
        systems: Vec<RationalSystem>,
        walls: Vec<Wall>,
    ) -> Result<Self> {
        let dimension = systems.first().map_or(0, |system| system.dim);
        if dimension == 0
            || systems.len() != lanes.values.len()
            || systems.iter().any(|system| system.dim != dimension)
        {
            return Err(Error::InvalidInput(
                "one rational system of the same dimension is needed for every lane".into(),
            ));
        }
        let parts = systems
            .iter()
            .map(RationalSystem::fingerprint)
            .chain([variable.to_string(), format!("{lanes:?}")]);
        Ok(Self {
            identity: digest(parts, &walls),
            walls,
            kind: Kind::Rational {
                variable,
                lanes,
                systems,
            },
        })
    }

    /// From partial derivatives that are rational in the variables and in the
    /// parameter of the lanes, `system.epsilon`. Poles in the parameter alone
    /// are allowed: it always has a fixed value.
    pub fn from_kinematic(
        system: &KinematicSystem,
        walls: Vec<Wall>,
        workers: usize,
    ) -> Result<Self> {
        Self::from_algebraic(
            &AlgebraicKinematicSystem {
                epsilon: system.epsilon,
                derivatives: system.derivatives.clone(),
                roots: Vec::new(),
            },
            walls,
            workers,
        )
    }

    /// The same with registered square roots, which take their principal values
    /// at real points; a negative radicand has the root `i sqrt(|R|)`. The zeros
    /// of the radicands are walls besides those given. Ways with complex
    /// coordinates are refused for systems with roots.
    ///
    /// The exact conversion uses up to `workers` threads; more than one needs a
    /// Symbolica licence.
    pub fn from_algebraic(
        system: &AlgebraicKinematicSystem,
        mut walls: Vec<Wall>,
        workers: usize,
    ) -> Result<Self> {
        for root in &system.roots {
            branch_walls(root, &mut walls)?;
        }
        // The largest power of the parameter, if the entries are polynomial.
        let degree = system
            .derivatives
            .values()
            .flatten()
            .flatten()
            .map(|entry| {
                epsilon_coefficients(entry.as_view(), system.epsilon)
                    .map(|powers| powers.keys().next_back().copied().unwrap_or(0))
            })
            .try_fold(0, |largest, degree| {
                degree.map(|degree| largest.max(degree))
            });
        let context = RunContext::default();
        let (connection, inside) = match degree.filter(|&degree| degree < 64) {
            Some(degree) => (
                ExactConnection::new(system, degree as usize + 1, workers, &context)?,
                false,
            ),
            None => {
                let mut extended = system.clone();
                extended.epsilon = symbol!("symbolica_amflow::collocation_unused");
                let n = system.derivatives.values().next().map_or(0, Vec::len);
                extended
                    .derivatives
                    .insert(system.epsilon, vec![vec![Atom::new(); n]; n]);
                (ExactConnection::new(&extended, 1, workers, &context)?, true)
            }
        };
        let mut parts = vec![format!("{:?} {inside}", connection.variables)];
        parts.push(system.epsilon.to_string());
        parts.extend(
            system
                .roots
                .iter()
                .flat_map(|root| [root.symbol.to_string(), root.radicand.to_canonical_string()]),
        );
        parts.push(format!(
            "{:?} {:?} {:?} {:?} {:?} {:?}",
            connection.table,
            connection.factors,
            connection.numerators,
            connection.monomials,
            connection.positions,
            connection.terms
        ));
        Ok(Self {
            identity: digest(parts, &walls),
            walls,
            kind: Kind::Connection {
                connection: Arc::new(connection),
                parameter: system.epsilon,
                inside,
            },
        })
    }
}

/// Add the factors of odd power of a radicand to the walls.
fn branch_walls(root: &SquareRoot, walls: &mut Vec<Wall>) -> Result<()> {
    let radicand = crate::family::encode_complex(&root.radicand)
        .try_to_rational_polynomial::<_, _, u16>(&Q, &Z, None::<Arc<Vec<PolyVariable>>>)
        .map_err(|e| Error::Unsupported(format!("radicand of {}: {e}", root.symbol)))?;
    for part in [&radicand.numerator, &radicand.denominator] {
        for (factor, power) in part.factor() {
            if factor.is_constant() || power % 2 == 0 {
                continue;
            }
            let form = factor.to_expression();
            let negative = (-&form).expand();
            if !walls
                .iter()
                .any(|wall| wall.form == form || wall.form == negative)
            {
                walls.push(Wall {
                    name: format!("branch points of the root {}", root.symbol),
                    form,
                });
            }
        }
    }
    Ok(())
}

impl ConnectionSource for ExplicitSource {
    fn identity(&self) -> &str {
        &self.identity
    }

    fn dimension(&self) -> usize {
        match &self.kind {
            Kind::Rational { systems, .. } => systems[0].dim,
            Kind::Connection { connection, .. } => connection.dimension,
        }
    }

    fn walls(&self) -> &[Wall] {
        &self.walls
    }

    fn on_line<'a>(&'a self, line: &Line, lanes: &LaneSet) -> Result<Box<dyn LineConnection + 'a>> {
        line.validate()?;
        match &self.kind {
            Kind::Rational {
                variable,
                lanes: own,
                systems,
            } => {
                if own != lanes {
                    return Err(Error::InvalidInput(
                        "the lanes differ from those of the rational systems".into(),
                    ));
                }
                if !line.from.0.keys().eq([variable]) {
                    return Err(Error::InvalidInput(format!(
                        "the line must have the variable {variable} only"
                    )));
                }
                Ok(Box::new(RationalLine::new(systems, line)?))
            }
            Kind::Connection {
                connection,
                parameter,
                inside,
            } => Ok(Box::new(ConnectionLine::new(
                connection, *parameter, *inside, line, lanes,
            )?)),
        }
    }
}

/// Rational systems in one variable on a line.
struct RationalLine<'a> {
    systems: &'a [RationalSystem],
    pattern: BlockPattern,
    /// Entry of the pattern of every entry of every system.
    places: Vec<Vec<usize>>,
    from: (Rational, Rational),
    step: (Rational, Rational),
}

impl<'a> RationalLine<'a> {
    fn new(systems: &'a [RationalSystem], line: &Line) -> Result<Self> {
        let mut index = BTreeMap::new();
        for entry in systems.iter().flat_map(|system| &system.entries) {
            index.insert((entry.row as u32, entry.col as u32), 0);
        }
        for (place, value) in index.values_mut().enumerate() {
            *value = place;
        }
        let from = line.from.0.values().next().expect("one variable").clone();
        let to = line.to.0.values().next().expect("one variable");
        Ok(Self {
            pattern: BlockPattern::new(systems[0].dim, index.keys().copied().collect())?,
            places: systems
                .iter()
                .map(|system| {
                    system
                        .entries
                        .iter()
                        .map(|entry| index[&(entry.row as u32, entry.col as u32)])
                        .collect()
                })
                .collect(),
            step: (
                Rational::from(&to.0 - &from.0),
                Rational::from(&to.1 - &from.1),
            ),
            systems,
            from,
        })
    }

    fn evaluate<N: Number>(
        &self,
        x: &Rational,
        bits: u32,
        account: &mut Account<'_>,
    ) -> Option<Vec<Vec<N>>> {
        let part = |a: &Rational, b: &Rational| Rational::from(b * x) + a;
        let at = N::from_rational(
            &part(&self.from.0, &self.step.0),
            &part(&self.from.1, &self.step.1),
            bits,
        );
        let step = N::from_rational(&self.step.0, &self.step.1, bits);
        let mut scratch = N::zero(bits);
        let mut powers = vec![N::from_rational(&Rational::from(1), &Rational::new(), bits)];
        let mut result = Vec::with_capacity(self.systems.len());
        for system in self.systems {
            let mut values = Vec::with_capacity(system.polys.len());
            for poly in &system.polys {
                while powers.len() < poly.len() {
                    let mut next = powers[powers.len() - 1].clone();
                    next.mul_ref(&at);
                    powers.push(next);
                }
                let mut sum = Watched::<N>::new(bits);
                for (power, coefficient) in powers.iter().zip(poly) {
                    if *coefficient != 0 {
                        sum.sum.add_multiple(power, coefficient, &mut scratch);
                        sum.see(&scratch);
                    }
                }
                values.push(sum.finish(bits, account));
            }
            result.push(
                system
                    .entries
                    .iter()
                    .map(|entry| {
                        values[entry.den].size()?;
                        let mut value = values[entry.num].clone();
                        value.div_ref(&values[entry.den]);
                        value.mul_ref(&step);
                        value.scale(&entry.scale);
                        Some(value)
                    })
                    .collect::<Option<_>>()?,
            );
        }
        Some(result)
    }

    fn write<N: Number>(
        &self,
        x: &Rational,
        bits: u32,
        out: &mut SampleValues,
    ) -> Result<SampleReport> {
        let (values, report) = resolved(bits, &[], |bits, account| {
            self.evaluate::<N>(x, bits, account)
        });
        let Some(values) = values else {
            return Ok(report);
        };
        // An entry can be missing in the system of one lane only.
        out.set_zero();
        for (lane, (values, places)) in values.iter().zip(&self.places).enumerate() {
            for (value, &place) in values.iter().zip(places) {
                out.set(place, lane, &value.to_state())?;
            }
        }
        Ok(report)
    }
}

/// Coefficients of ascending powers of the parameter of a line.
pub(crate) type OnLine = Vec<(Rational, Rational)>;

/// `polynomial (from + step x)`.
fn times_coordinate(polynomial: &OnLine, [from, step]: &[(Rational, Rational); 2]) -> OnLine {
    let mut result = vec![(Rational::new(), Rational::new()); polynomial.len() + 1];
    for (power, a) in polynomial.iter().enumerate() {
        for (target, b) in [(power, from), (power + 1, step)] {
            let (re, im) = &mut result[target];
            *re += Rational::from(&a.0 * &b.0) - Rational::from(&a.1 * &b.1);
            *im += Rational::from(&a.0 * &b.1) + Rational::from(&a.1 * &b.0);
        }
    }
    result
}

/// Bits after the binary point of the zeros, so that equal zeros of different polynomials
/// and the two of a conjugate pair are equal numbers.
const ZERO_BITS: u32 = 1100;

/// The zeros of the denominators on a line, each as often as the order of the pole there.
/// A denominator is a product of polynomials with powers; polynomials that vanish on the
/// whole line have no zeros. `None` if those of one polynomial are not resolved.
pub(crate) fn zeros(
    denominators: impl IntoIterator<Item = Vec<(OnLine, usize)>>,
) -> Option<Vec<(Rational, Rational)>> {
    let number = |value: Rational| {
        let (numerator, denominator) = value.into_numer_denom();
        let whole = |value| SymbolicaInteger::from(MultiPrecisionInteger::from(value));
        symbolica::prelude::Rational::from((whole(numerator), whole(denominator)))
    };
    let rounded =
        |value: &symbolica::prelude::Rational| (rational(value) << ZERO_BITS).round() >> ZERO_BITS;
    let mut orders = BTreeMap::<_, usize>::new();
    let mut known = crate::algebraic::KnownZeros::default();
    for denominator in denominators {
        let mut in_product = BTreeMap::<_, usize>::new();
        for (polynomial, power) in denominator {
            let line = polynomial
                .into_iter()
                .map(|(re, im)| (number(re), number(im)))
                .collect::<Vec<_>>();
            if line.iter().all(|c| c.0.is_zero() && c.1.is_zero()) {
                continue;
            }
            for (zero, multiplicity) in crate::algebraic::line_zeros(line, &mut known)? {
                let zero = (rounded(&zero.0), rounded(&zero.1));
                *in_product.entry(zero).or_default() += power * multiplicity;
            }
        }
        for (zero, order) in in_product {
            let largest = orders.entry(zero).or_default();
            *largest = order.max(*largest);
        }
    }
    let all = orders.into_iter();
    Some(
        all.flat_map(|(zero, order)| std::iter::repeat_n(zero, order))
            .collect(),
    )
}

impl LineConnection for RationalLine<'_> {
    fn pattern(&self) -> &BlockPattern {
        &self.pattern
    }

    fn has_denominators(&self) -> bool {
        true
    }

    fn denominator_zeros(&self) -> Option<Vec<(Rational, Rational)>> {
        let coordinate = [self.from.clone(), self.step.clone()];
        let polynomials = self
            .systems
            .iter()
            .flat_map(|system| system.entries.iter().map(|entry| &system.polys[entry.den]))
            .collect::<BTreeSet<_>>();
        zeros(polynomials.into_iter().map(|polynomial| {
            let on_line = polynomial.iter().rev().fold(OnLine::new(), |sum, c| {
                let mut sum = match sum.is_empty() {
                    true => vec![(Rational::new(), Rational::new())],
                    false => times_coordinate(&sum, &coordinate),
                };
                sum[0].0 += c;
                sum
            });
            vec![(on_line, 1)]
        }))
    }

    fn sample(&self, x: &Rational, bits: u32, out: &mut SampleValues) -> Result<SampleReport> {
        if self.from.1 == 0 && self.step.1 == 0 {
            self.write::<Float>(x, bits, out)
        } else {
            self.write::<Complex>(x, bits, out)
        }
    }
}

/// Integer polynomials over one table of monomials.
#[derive(Default)]
struct Forms {
    places: Vec<u32>,
    coefficients: Words,
    /// Terms of every polynomial, and those with a coefficient beyond one word.
    ranges: Vec<Range<usize>>,
    long: HashMap<usize, Vec<(u32, Integer)>>,
}

impl Forms {
    fn new<'a>(polynomials: impl Iterator<Item = Option<&'a Polynomial>>) -> Self {
        let mut forms = Self::default();
        let mut short = Vec::new();
        for (index, polynomial) in polynomials.enumerate() {
            let first = short.len();
            let terms = polynomial.map_or(Vec::new(), |polynomial| {
                polynomial
                    .terms
                    .iter()
                    .map(|(monomial, c)| (*monomial, integer(c)))
                    .collect()
            });
            if terms.iter().any(|(_, c)| c.significant_bits() > 64) {
                forms.long.insert(index, terms);
            } else {
                for (place, coefficient) in terms {
                    forms.places.push(place);
                    short.push(coefficient);
                }
            }
            forms.ranges.push(first..short.len());
        }
        forms.coefficients = Words::new(1, short.len());
        for (index, value) in short.iter().enumerate() {
            forms.coefficients.set(index, &Float::with_val(64, value));
        }
        forms
    }

    /// The values of all polynomials from those of the monomials.
    fn evaluate<N: Number>(&self, monomials: &[N], bits: u32, account: &mut Account<'_>) -> Vec<N> {
        let words = words_for(bits);
        let tables = words.map(|words| {
            [0, 1].map(|part| {
                monomials[0].split()[part].map(|_| {
                    let mut table = Words::new(words, monomials.len());
                    for (index, value) in monomials.iter().enumerate() {
                        table.set(index, value.split()[part].expect("the same type"));
                    }
                    table
                })
            })
        });
        let mut scratch = N::zero(bits);
        self.ranges
            .iter()
            .enumerate()
            .map(|(index, range)| {
                let mut sum = Watched::<N>::new(bits);
                let long = self.long.get(&index);
                if let (Some(words), Some(tables), None) = (words, &tables, long) {
                    let mut target = Words::new(words, 1);
                    let places = &self.places[range.clone()];
                    let (coefficients, first) = (&self.coefficients, range.start);
                    let [real, imaginary] = [&tables[0], &tables[1]].map(|table| {
                        let Some(table) = table.as_ref().filter(|_| !places.is_empty()) else {
                            return Float::new(bits);
                        };
                        let top = dispatch!(
                            words,
                            combination(table, places, coefficients, first, &mut target)
                        );
                        sum.largest = sum.largest.max(Some(top));
                        target.float(0)
                    });
                    sum.sum = N::from_parts(real, imaginary, bits);
                } else {
                    let short = range
                        .clone()
                        .map(|k| (self.places[k], self.coefficients.float(k)))
                        .map(|(place, c)| (place, c.to_integer().expect("finite")));
                    for (place, coefficient) in long.into_iter().flatten().cloned().chain(short) {
                        sum.sum.add_multiple(
                            &monomials[place as usize],
                            &coefficient,
                            &mut scratch,
                        );
                        sum.see(&scratch);
                    }
                }
                sum.finish(bits, account)
            })
            .collect()
    }
}

/// The normal form of a connection in several variables on a line.
struct ConnectionLine<'a> {
    connection: &'a ExactConnection,
    pattern: BlockPattern,
    /// Coordinates of the line; `None` for a parameter that is a variable.
    coordinates: Vec<Option<[(Rational, Rational); 2]>>,
    lanes: Vec<Rational>,
    inside: bool,
    real: bool,
    factors: Forms,
    /// The numerators in use; the others are zero.
    numerators: Forms,
    /// Distinct products of powers of factors, and whether they are denominators.
    products: Vec<(Vec<(usize, u32)>, bool)>,
    /// Distinct products of the step in a variable and an integer.
    steps: Vec<(usize, Integer)>,
    /// Distinct prefactors: constant, monomial of roots and power of `i`.
    prefactors: Vec<(Rational, usize, usize)>,
    /// Entry of the pattern of every position.
    places: Vec<usize>,
    terms: Vec<LineTerm>,
    /// Which sums of an evaluation vanish on the whole line.
    vanishing: OnceLock<Vec<bool>>,
}

struct LineTerm {
    /// Index of the constant with the roots and the power of `i`.
    prefactor: usize,
    /// Index of the product in the denominator.
    denominator: usize,
    /// Step, numerator and complementary product.
    parts: Vec<(usize, usize, usize)>,
}

fn integer(value: &symbolica::prelude::Integer) -> Integer {
    value.clone().to_multi_prec().into_raw()
}

fn rational(value: &symbolica::prelude::Rational) -> Rational {
    Rational::from((
        integer(value.numerator_ref()),
        integer(value.denominator_ref()),
    ))
}

/// The index of a value in a list without repetitions.
fn distinct<T: Clone + Eq + std::hash::Hash>(
    list: &mut Vec<T>,
    index: &mut HashMap<T, usize>,
    value: T,
) -> usize {
    *index.entry(value).or_insert_with_key(|value| {
        list.push(value.clone());
        list.len() - 1
    })
}

impl<'a> ConnectionLine<'a> {
    fn new(
        connection: &'a ExactConnection,
        parameter: Symbol,
        inside: bool,
        line: &Line,
        lanes: &LaneSet,
    ) -> Result<Self> {
        if lanes.parameter != parameter {
            return Err(Error::InvalidInput(format!(
                "the lanes must carry the parameter {parameter}"
            )));
        }
        let expected = connection
            .variables
            .iter()
            .filter(|&&variable| !inside || variable != parameter);
        if line.from.0.len() != expected.clone().count()
            || expected.clone().any(|v| !line.from.0.contains_key(v))
        {
            return Err(Error::InvalidInput(
                "the line must have exactly the variables of the connection".into(),
            ));
        }
        let real = line.is_real();
        if !real && !connection.roots.is_empty() {
            return Err(Error::Unsupported(
                "collocation of systems with square roots needs real coordinates".into(),
            ));
        }
        if connection
            .roots
            .iter()
            .any(|root| matches!(root.radicand, Radicand::Complex { .. }))
        {
            return Err(Error::Unsupported(
                "collocation needs real radicands".into(),
            ));
        }
        let coordinates = connection
            .variables
            .iter()
            .map(|variable| {
                line.from.0.get(variable).map(|a| {
                    let b = &line.to.0[variable];
                    let step = (Rational::from(&b.0 - &a.0), Rational::from(&b.1 - &a.1));
                    [a.clone(), step]
                })
            })
            .collect::<Vec<_>>();
        let moves = |variable: usize| {
            coordinates[variable]
                .as_ref()
                .is_some_and(|[_, step]| step.0 != 0 || step.1 != 0)
        };
        let mut products = vec![(Vec::new(), false)];
        let mut product_index = HashMap::from([(Vec::new(), 0)]);
        let mut product = |powers: &Vec<(usize, u32)>, below: bool| {
            let index = *product_index.entry(powers.clone()).or_insert_with(|| {
                products.push((powers.clone(), false));
                products.len() - 1
            });
            products[index].1 |= below;
            index
        };
        let (mut steps, mut step_index) = (Vec::new(), HashMap::new());
        let (mut prefactors, mut prefactor_index) = (Vec::new(), HashMap::new());
        let mut used = vec![false; connection.numerators.len()];
        let terms = connection
            .terms
            .iter()
            .map(|term| LineTerm {
                prefactor: distinct(
                    &mut prefactors,
                    &mut prefactor_index,
                    (
                        rational(&term.constant),
                        term.monomial,
                        usize::from(term.imaginary),
                    ),
                ),
                parts: term
                    .parts
                    .iter()
                    .filter(|part| moves(part.variable))
                    .map(|part| {
                        used[part.numerator] = true;
                        (
                            distinct(
                                &mut steps,
                                &mut step_index,
                                (part.variable, integer(&part.multiplier)),
                            ),
                            part.numerator,
                            product(&part.complement, false),
                        )
                    })
                    .collect(),
                denominator: product(&term.denominator, true),
            })
            .collect::<Vec<_>>();
        let mut index = BTreeMap::new();
        let mut place = Vec::with_capacity(connection.positions.len());
        for position in &connection.positions {
            // Entries whose moving parts are all absent do not exist here.
            let exists = terms[position.terms.clone()]
                .iter()
                .any(|term| !term.parts.is_empty());
            let key = (position.row as u32, position.column as u32);
            if exists {
                index.insert(key, 0);
            }
            place.push(exists.then_some(key));
        }
        for (place, value) in index.values_mut().enumerate() {
            *value = place;
        }
        Ok(Self {
            pattern: BlockPattern::new(connection.dimension, index.keys().copied().collect())?,
            coordinates,
            lanes: lanes.values.clone(),
            inside,
            real,
            factors: Forms::new(connection.factors.iter().map(Some)),
            numerators: Forms::new(
                connection
                    .numerators
                    .iter()
                    .zip(&used)
                    .map(|(polynomial, &used)| used.then_some(polynomial)),
            ),
            products,
            steps,
            prefactors,
            places: place
                .into_iter()
                .map(|key| key.map_or(usize::MAX, |key| index[&key]))
                .collect(),
            terms,
            connection,
            vanishing: OnceLock::new(),
        })
    }

    /// The sums that cancel completely at two points without a meaning, for all
    /// lanes: without this knowledge every sample would look for their digits.
    /// Empty if one of the points is a pole.
    fn vanishing<N: Number>(&self) -> Vec<bool> {
        let none = [Rational::new()];
        let lanes = if self.inside { &self.lanes[..] } else { &none };
        let mut result: Option<Vec<bool>> = None;
        for x in [(271_829, 1_000_003), (577_217, 1_000_033)] {
            for lane in lanes {
                let mut account = Account::default();
                if self
                    .evaluate::<N>(&Rational::from(x), lane, VANISHING, &mut account)
                    .is_none()
                {
                    return Vec::new();
                }
                match &mut result {
                    None => result = Some(account.cancelled),
                    Some(all) => {
                        for (all, one) in all.iter_mut().zip(account.cancelled) {
                            *all &= one;
                        }
                    }
                }
            }
        }
        result.unwrap_or_default()
    }

    /// `values[entry][order]`, real and imaginary part, at one point and for
    /// one value of the parameter where that is a variable.
    fn evaluate<N: Number>(
        &self,
        x: &Rational,
        lane: &Rational,
        bits: u32,
        account: &mut Account<'_>,
    ) -> Option<Vec<Vec<Option<[N; 2]>>>> {
        let connection = self.connection;
        let zero = Rational::new();
        let coordinates = self
            .coordinates
            .iter()
            .map(|coordinate| match coordinate {
                Some([a, step]) => N::from_rational(
                    &(Rational::from(&step.0 * x) + &a.0),
                    &(Rational::from(&step.1 * x) + &a.1),
                    bits,
                ),
                None => N::from_rational(lane, &zero, bits),
            })
            .collect::<Vec<_>>();
        let steps = self
            .steps
            .iter()
            .map(|(variable, multiplier)| {
                let [_, step] = self.coordinates[*variable].as_ref().expect("it moves");
                let part = |value: &Rational| Rational::from(value * multiplier);
                N::from_rational(&part(&step.0), &part(&step.1), bits)
            })
            .collect::<Vec<_>>();
        let one = N::from_rational(&Rational::from(1), &zero, bits);
        let mut monomials = Vec::with_capacity(connection.table.products.len() + 1);
        monomials.push(one.clone());
        for &(divisor, variable) in &connection.table.products {
            let mut value = monomials[divisor as usize].clone();
            value.mul_ref(&coordinates[variable as usize]);
            monomials.push(value);
        }
        let factors = self.factors.evaluate(&monomials, bits, account);
        let numerators = self.numerators.evaluate(&monomials, bits, account);
        // Values and inverses; no inverse for a zero.
        let products = self
            .products
            .iter()
            .map(|(powers, below)| {
                let mut value = one.clone();
                for &(factor, power) in powers {
                    for _ in 0..power {
                        value.mul_ref(&factors[factor]);
                    }
                }
                let inverse = (*below && value.size().is_some()).then(|| {
                    let mut inverse = one.clone();
                    inverse.div_ref(&value);
                    inverse
                });
                (value, inverse)
            })
            .collect::<Vec<_>>();
        // Square roots: modulus and whether it is multiplied by i.
        let mut roots = Vec::with_capacity(connection.roots.len());
        for root in &connection.roots {
            let Radicand::Real {
                constant,
                factors: powers,
            } = &root.radicand
            else {
                unreachable!("refused with the line");
            };
            let mut value = one.clone();
            let mut under = one.clone();
            for &(factor, power) in powers {
                let target = if power > 0 { &mut value } else { &mut under };
                for _ in 0..power.unsigned_abs() {
                    target.mul_ref(&factors[factor]);
                }
            }
            under.size()?;
            value.div_ref(&under);
            value.scale(&rational(constant));
            // The coordinates are real where there are roots.
            let value = value.to_state().into_real_imag().0;
            let negative = value.is_sign_negative() && !value.is_zero();
            let modulus = Complex::with_val(bits, (value.abs().sqrt(), 0));
            roots.push((N::from_state(&modulus, bits), negative));
        }
        let root_products = connection
            .monomials
            .iter()
            .map(|monomial| {
                let mut value = one.clone();
                let mut turns = 0;
                for &root in monomial {
                    value.mul_ref(&roots[root].0);
                    turns += usize::from(roots[root].1);
                }
                (value, turns)
            })
            .collect::<Vec<_>>();
        let prefactors = self
            .prefactors
            .iter()
            .map(|(constant, monomial, imaginary)| {
                let (root, turns) = &root_products[*monomial];
                let turns = (turns + imaginary) % 4;
                let mut value = root.clone();
                value.scale(constant);
                if turns >= 2 {
                    value.negate();
                }
                (value, turns % 2)
            })
            .collect::<Vec<_>>();
        let mut values = vec![vec![None; connection.orders]; self.pattern.entries().len()];
        let mut value = N::zero(bits);
        for (position, &place) in connection.positions.iter().zip(&self.places) {
            if place == usize::MAX {
                continue;
            }
            let mut parts = [Watched::<N>::new(bits), Watched::<N>::new(bits)];
            for index in position.terms.clone() {
                let own = &self.terms[index];
                let mut sum = (own.parts.len() > 1).then(|| Watched::<N>::new(bits));
                for (step, numerator, complement) in &own.parts {
                    value.clone_from(&numerators[*numerator]);
                    if *complement != 0 {
                        value.mul_ref(&products[*complement].0);
                    }
                    value.mul_ref(&steps[*step]);
                    if let Some(sum) = &mut sum {
                        sum.add(&value);
                    }
                }
                if let Some(sum) = sum {
                    value = sum.finish(bits, account);
                } else if own.parts.is_empty() {
                    continue;
                }
                if own.denominator != 0 {
                    value.mul_ref(products[own.denominator].1.as_ref()?);
                }
                let (prefactor, part) = &prefactors[own.prefactor];
                value.mul_ref(prefactor);
                parts[*part].add(&value);
            }
            let [real, imaginary] = parts.map(|part| part.finish(bits, account));
            values[place][position.order] = Some([real, imaginary]);
        }
        Some(values)
    }

    fn write<N: Number>(
        &self,
        x: &Rational,
        bits: u32,
        out: &mut SampleValues,
    ) -> Result<SampleReport> {
        let vanishing = self.vanishing.get_or_init(|| self.vanishing::<N>());
        let mut report = SampleReport::default();
        // The sum over the powers of the parameter belongs to the evaluation: its
        // terms can cancel too.
        let groups = if self.inside {
            self.lanes.chunks(1).collect::<Vec<_>>()
        } else {
            vec![&self.lanes[..]]
        };
        let none = Rational::new();
        let mut lane = 0;
        for group in groups {
            let (values, one) = resolved(bits, vanishing, |bits, account| {
                let inside = if self.inside { &group[0] } else { &none };
                let table = self.evaluate::<N>(x, inside, bits, account)?;
                let sums = |value| in_parameter(&table, value, bits, account);
                Some(group.iter().map(sums).collect::<Vec<_>>())
            });
            report.lost_bits = report.lost_bits.max(one.lost_bits);
            report.pole |= one.pole;
            let Some(values) = values else {
                return Ok(report);
            };
            for entries in values {
                for (entry, [real, imaginary]) in entries.iter().enumerate() {
                    N::write(real, imaginary, out, entry, lane)?;
                }
                lane += 1;
            }
        }
        Ok(report)
    }
}

/// The polynomials in the parameter with the coefficients `table[entry][order]`,
/// real and imaginary part, at `value`, by Horner's scheme.
fn in_parameter<N: Number>(
    table: &[Vec<Option<[N; 2]>>],
    value: &Rational,
    bits: u32,
    account: &mut Account<'_>,
) -> Vec<[N; 2]> {
    let value = N::from_rational(value, &Rational::new(), bits);
    let polynomial = |orders: &[Option<[N; 2]>], part: usize| {
        let mut sum = Watched::<N>::new(bits);
        for coefficient in orders.iter().rev() {
            if sum.largest.is_some() {
                sum.sum.mul_ref(&value);
                // The terms so far shrink or grow with the sum.
                let step = value.size();
                sum.largest = sum
                    .largest
                    .and_then(|size| Some(size.saturating_add(step?)));
            }
            if let Some(coefficient) = coefficient {
                sum.add(&coefficient[part]);
            }
        }
        sum
    };
    let mut result = Vec::with_capacity(table.len());
    for orders in table {
        let sums = [polynomial(orders, 0), polynomial(orders, 1)];
        result.push(sums.map(|sum| match orders.len() {
            1 => sum.sum,
            _ => sum.finish(bits, account),
        }));
    }
    result
}

impl ConnectionLine<'_> {
    /// The factors of the denominators, those of the radicands included, on the line with
    /// the value `lane` of a parameter that is a variable, and powers that no product of an
    /// entry exceeds. Half a power from a root counts as one.
    fn denominators(&self, lane: &Rational) -> Vec<(OnLine, usize)> {
        let mut factors = BTreeMap::<usize, usize>::new();
        for (powers, _) in self.products.iter().filter(|(_, below)| *below) {
            for &(factor, power) in powers {
                let largest = factors.entry(factor).or_default();
                *largest = (power as usize).max(*largest);
            }
        }
        for root in &self.connection.roots {
            let below = match &root.radicand {
                Radicand::Real { factors, .. } => {
                    let below = factors.iter().filter(|(_, power)| *power < 0);
                    below
                        .map(|&(factor, power)| (factor, power.unsigned_abs()))
                        .collect()
                }
                Radicand::Complex { denominator, .. } => denominator.clone(),
            };
            for (factor, power) in below {
                *factors.entry(factor).or_default() += power.div_ceil(2) as usize;
            }
        }
        let products = &self.connection.table.products;
        let mut needed = vec![false; products.len() + 1];
        for &factor in factors.keys() {
            for (monomial, _) in &self.connection.factors[factor].terms {
                needed[*monomial as usize] = true;
            }
        }
        for (index, &(divisor, _)) in products.iter().enumerate().rev() {
            needed[divisor as usize] |= needed[index + 1];
        }
        let one = (Rational::from(1), Rational::new());
        let mut monomials = vec![vec![one]];
        for (index, &(divisor, variable)) in products.iter().enumerate() {
            let zero = || (Rational::new(), Rational::new());
            monomials.push(if !needed[index + 1] {
                OnLine::new()
            } else {
                match &self.coordinates[variable as usize] {
                    Some(coordinate) => times_coordinate(&monomials[divisor as usize], coordinate),
                    None => {
                        let coordinate = [(lane.clone(), Rational::new()), zero()];
                        times_coordinate(&monomials[divisor as usize], &coordinate)
                    }
                }
            });
        }
        factors
            .into_iter()
            .map(|(factor, power)| {
                let mut sum = OnLine::new();
                for (monomial, c) in &self.connection.factors[factor].terms {
                    let (monomial, c) = (&monomials[*monomial as usize], integer(c));
                    if sum.len() < monomial.len() {
                        sum.resize(monomial.len(), (Rational::new(), Rational::new()));
                    }
                    for (sum, value) in sum.iter_mut().zip(monomial) {
                        sum.0 += Rational::from(&value.0 * &c);
                        sum.1 += Rational::from(&value.1 * &c);
                    }
                }
                (sum, power)
            })
            .collect()
    }
}

impl LineConnection for ConnectionLine<'_> {
    fn pattern(&self) -> &BlockPattern {
        &self.pattern
    }

    fn has_denominators(&self) -> bool {
        true
    }

    fn denominator_zeros(&self) -> Option<Vec<(Rational, Rational)>> {
        let none = [Rational::new()];
        let lanes = if self.inside { &self.lanes[..] } else { &none };
        zeros(lanes.iter().map(|lane| self.denominators(lane)))
    }

    fn sample(&self, x: &Rational, bits: u32, out: &mut SampleValues) -> Result<SampleReport> {
        if self.real {
            self.write::<Float>(x, bits, out)
        } else {
            self.write::<Complex>(x, bits, out)
        }
    }
}

/// Signature of the function of a [`SampleSource`]; see
/// [`LineConnection::sample`].
type SampleFunction = dyn Fn(&Line, &LaneSet, &Rational, u32, &mut SampleValues) -> Result<SampleReport>
    + Send
    + Sync;

/// The matrix from a function that gives it at a point.
pub struct SampleSource {
    identity: String,
    pattern: BlockPattern,
    walls: Vec<Wall>,
    function: Box<SampleFunction>,
}

impl SampleSource {
    /// `identity` must name the equations behind `function`, which writes
    /// `dy/dx = A(x) y` in the parameter `x` of the line it is given.
    pub fn new(
        identity: impl Into<String>,
        pattern: BlockPattern,
        walls: Vec<Wall>,
        function: impl Fn(&Line, &LaneSet, &Rational, u32, &mut SampleValues) -> Result<SampleReport>
        + Send
        + Sync
        + 'static,
    ) -> Self {
        Self {
            identity: identity.into(),
            pattern,
            walls,
            function: Box::new(function),
        }
    }
}

impl ConnectionSource for SampleSource {
    fn identity(&self) -> &str {
        &self.identity
    }

    fn dimension(&self) -> usize {
        self.pattern.dimension()
    }

    fn walls(&self) -> &[Wall] {
        &self.walls
    }

    fn on_line<'a>(&'a self, line: &Line, lanes: &LaneSet) -> Result<Box<dyn LineConnection + 'a>> {
        Ok(Box::new(SampleLine {
            source: self,
            line: line.clone(),
            lanes: lanes.clone(),
        }))
    }
}

struct SampleLine<'a> {
    source: &'a SampleSource,
    line: Line,
    lanes: LaneSet,
}

impl LineConnection for SampleLine<'_> {
    fn pattern(&self) -> &BlockPattern {
        &self.source.pattern
    }

    fn sample(&self, x: &Rational, bits: u32, out: &mut SampleValues) -> Result<SampleReport> {
        (self.source.function)(&self.line, &self.lanes, x, bits, out)
    }
}

/// Stored values of the matrix on one line. The points of the transport are
/// taken from the stored ones; they should be dense near the ends of the line,
/// like those that [`super::plan`] chooses.
#[derive(Clone, Debug)]
pub struct TabulatedSource {
    identity: String,
    pattern: BlockPattern,
    walls: Vec<Wall>,
    line: Line,
    lanes: LaneSet,
    bits: u32,
    points: Vec<Rational>,
    samples: Vec<(SampleValues, SampleReport)>,
    zeros: Option<Vec<(Rational, Rational)>>,
}

impl TabulatedSource {
    /// Take the samples of `source` at `points` of `line` with `bits` bits. The
    /// table has the identity and the walls of `source`, and the zeros of its denominators,
    /// if it knows them: the transport refuses one that the points do not resolve, since the
    /// table has no samples next to it. The start of the line is
    /// stored too, if `source` can say whether it has a pole there: the transport
    /// refuses to start at a pole.
    pub fn record(
        source: &dyn ConnectionSource,
        line: &Line,
        lanes: &LaneSet,
        points: Vec<Rational>,
        bits: u32,
    ) -> Result<Self> {
        let connection = source.on_line(line, lanes)?;
        let pattern = connection.pattern().clone();
        let empty = || SampleValues::new(pattern.entries().len(), lanes.values.len(), bits);
        let mut values = points.iter().map(|_| empty()).collect::<Result<Vec<_>>>()?;
        let context = RunContext::default();
        let reports = connection.sample_many(&points, bits, 1, &context, &mut values)?;
        if reports.len() != points.len() {
            return Err(Error::InvalidInput(
                "the supplier reports another number of samples than asked for".into(),
            ));
        }
        for (values, report) in values.iter().zip(&reports) {
            if !report.pole {
                values.check(pattern.entries().len(), lanes.values.len(), bits)?;
            }
        }
        let mut samples = values.into_iter().zip(reports).collect::<Vec<_>>();
        let (mut points, start) = (points, Rational::new());
        if !points.contains(&start) {
            // An error leaves the question open, and the transport reports that.
            let mut values = empty()?;
            if let Ok(report) = connection.sample(&start, bits, &mut values) {
                points.push(start);
                samples.push((values, report));
            }
        }
        Ok(Self {
            identity: source.identity().to_owned(),
            walls: source.walls().to_vec(),
            line: line.clone(),
            lanes: lanes.clone(),
            pattern,
            bits,
            points,
            samples,
            zeros: connection.denominator_zeros(),
        })
    }
}

impl ConnectionSource for TabulatedSource {
    fn identity(&self) -> &str {
        &self.identity
    }

    fn dimension(&self) -> usize {
        self.pattern.dimension()
    }

    fn walls(&self) -> &[Wall] {
        &self.walls
    }

    fn on_line<'a>(&'a self, line: &Line, lanes: &LaneSet) -> Result<Box<dyn LineConnection + 'a>> {
        if *line != self.line || *lanes != self.lanes {
            return Err(Error::InvalidInput(
                "the stored samples belong to another line or to other lanes".into(),
            ));
        }
        Ok(Box::new(TabulatedLine(self)))
    }
}

struct TabulatedLine<'a>(&'a TabulatedSource);

impl LineConnection for TabulatedLine<'_> {
    fn pattern(&self) -> &BlockPattern {
        &self.0.pattern
    }

    fn points(&self) -> Option<&[Rational]> {
        Some(&self.0.points)
    }

    fn denominator_zeros(&self) -> Option<Vec<(Rational, Rational)>> {
        self.0.zeros.clone()
    }

    fn sample(&self, x: &Rational, bits: u32, out: &mut SampleValues) -> Result<SampleReport> {
        let index = self.0.points.iter().position(|point| point == x);
        let Some(index) = index else {
            return Err(Error::InvalidInput(format!("no stored sample at x = {x}")));
        };
        if bits > self.0.bits {
            return Err(Error::Accuracy(format!(
                "the stored samples have {} bits, the transport needs {bits}",
                self.0.bits
            )));
        }
        let (values, report) = &self.0.samples[index];
        *out = values.clone();
        Ok(*report)
    }
}
