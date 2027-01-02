//! Transport of a linear system `dy/dx = A(x) y` between two regular points by
//! collocation on the whole way, from values of `A` at a few points.
//!
//! A Taylor series stops at the nearest pole of the matrix, also where the
//! solution is regular (false poles, which a change of basis would remove). A
//! polynomial on the whole way is limited only by the singular points of the
//! solution itself. [`transport`] therefore needs no series and no closed form
//! of the matrix: it takes `A` at some points, 23 to 246 in the measured cases, and
//! solves one linear system for every coupled block. `docs/collocation.md`
//! describes the method, its error estimate and its limits; the other engines stay as
//! they are, and this one is chosen by name.
//!
//! * A [`ConnectionSource`] supplies the matrix: [`ExplicitSource`] from exact
//!   rational or algebraic systems, [`SampleSource`] from a function,
//!   [`TabulatedSource`] from stored values.
//! * [`LaneSet`] names one parameter whose values are carried side by side,
//!   for example several fixed values of the dimensional regulator.
//! * [`Wall`]s are the true singular surfaces known to the caller. [`plan`]
//!   refuses a way that meets one, by an exact test.
//! * The [`CollocationReport`] states errors as estimates, not as bounds.
//!   `target_met` is true only if their sum is below the target and the growth of errors
//!   between the points was tested, by an estimate as well. `docs/collocation.md` names the cases
//!   in which the errors are known to be wrong.
//!
//! **No check on one line can see a start value that is wrong in a way the
//! equations allow.** Only a second start or a relation outside the equations can.
use crate::{Error, Result, RunContext};
use rug::{Complex, Float, Rational, ops::Pow};
use std::collections::BTreeMap;
use std::sync::{Mutex, PoisonError};
use symbolica::prelude::{Atom, Symbol};

mod arithmetic;
mod batch;
mod close;
mod crossing;
mod grid;
pub(crate) mod parallel;
mod pattern;
mod planner;
mod regular;
mod repeats;
mod solver;
mod source;
#[cfg(test)]
mod tests;
mod transport;

use arithmetic::Words;
pub use crossing::{Crossed, Crossing, CrossingReport, Meeting, cross, meetings};
pub use pattern::BlockPattern;
pub use planner::{CollocationOptions, CollocationPlan, StartErrors, plan};
pub use repeats::{ErrorGrowth, ValueTest};
pub(crate) use source::zeros as denominator_zeros;
pub use source::{ExplicitSource, SampleSource, TabulatedSource};
pub use transport::{
    ClosePoles, CollocationReport, EndShifts, LaneTransport, LineSolution, SHIFTS, Shifts,
    Shortfall, required_start_digits, transport, transport_with_shifts, transport_with_shifts_at,
};

/// Exact coordinates, real and imaginary part, by variable.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ExactPoint(pub BTreeMap<Symbol, (Rational, Rational)>);

impl ExactPoint {
    /// A point with real coordinates.
    pub fn real(coordinates: impl IntoIterator<Item = (Symbol, Rational)>) -> Self {
        Self(
            coordinates
                .into_iter()
                .map(|(variable, value)| (variable, (value, Rational::new())))
                .collect(),
        )
    }
}

/// The straight way `from + x (to - from)`, `0 <= x <= 1`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Line {
    /// Start, `x = 0`.
    pub from: ExactPoint,
    /// End, `x = 1`.
    pub to: ExactPoint,
}

impl Line {
    /// The point at the parameter `x`.
    pub fn at(&self, x: &Rational) -> ExactPoint {
        let part = |a: &Rational, b: &Rational| Rational::from(b - a) * x + a;
        ExactPoint(
            self.from
                .0
                .iter()
                .zip(self.to.0.values())
                .map(|((&variable, a), b)| (variable, (part(&a.0, &b.0), part(&a.1, &b.1))))
                .collect(),
        )
    }

    fn validate(&self) -> Result<()> {
        if self.from.0.is_empty() || !self.from.0.keys().eq(self.to.0.keys()) {
            return Err(Error::InvalidInput(
                "a line needs two points with the same variables".into(),
            ));
        }
        if self.from == self.to {
            return Err(Error::InvalidInput(
                "a line needs two different points".into(),
            ));
        }
        Ok(())
    }

    /// Whether all coordinates are real on the whole way.
    fn is_real(&self) -> bool {
        let real = |point: &ExactPoint| point.0.values().all(|value| value.1 == 0);
        real(&self.from) && real(&self.to)
    }
}

/// Values of one parameter that are carried side by side; the transports of
/// different lanes share the points and nothing else.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LaneSet {
    /// The parameter, for example the dimensional regulator.
    pub parameter: Symbol,
    /// Its value in every lane.
    pub values: Vec<Rational>,
}

/// A true singular surface of the solution, `form = 0`.
#[derive(Clone, Debug)]
pub struct Wall {
    /// Name used in refusals.
    pub name: String,
    /// Polynomial in the variables of the line with exact coefficients.
    pub form: Atom,
}

/// Values of the solution at one point, in every lane.
#[derive(Clone, Debug)]
pub struct LaneBoundary {
    /// [`ConnectionSource::identity`] of the equations it belongs to.
    pub identity: String,
    /// Where the values hold.
    pub point: ExactPoint,
    /// The lanes, in the order of `values`.
    pub lanes: LaneSet,
    /// `values[lane][component]`.
    pub values: Vec<Vec<Complex>>,
    /// Absolute errors of the values: those of the start as supplied, those of a transport
    /// **estimates and no bounds**, which can be too large by many orders of magnitude, see
    /// [`CollocationReport::error_growth`]. A boundary does not say whether the transport that made
    /// it met its target. The next one takes the errors as they are, so on a way in several
    /// transports read [`CollocationReport::target_met`] of every one.
    pub errors: Vec<Vec<f64>>,
}

impl LaneBoundary {
    /// Start values for `source` that are good to `digits` relative digits.
    pub fn supplied(
        source: &dyn ConnectionSource,
        point: ExactPoint,
        lanes: LaneSet,
        values: Vec<Vec<Complex>>,
        digits: u32,
    ) -> Self {
        let tolerance = Float::with_val(53, 10).pow(-(digits as i32));
        let error = |value: &Complex| error_number(&(&tolerance * long_modulus(value)));
        let errors = values.iter().map(|lane| lane.iter().map(error).collect());
        let errors = errors.collect();
        Self {
            identity: source.identity().to_owned(),
            point,
            lanes,
            values,
            errors,
        }
    }
}

/// Modulus of a complex number in binary64.
fn modulus(value: &Complex) -> f64 {
    long_modulus(value).to_f64()
}

/// Modulus of a complex number, also of one beyond the range of binary64.
pub(crate) fn long_modulus(value: &Complex) -> Float {
    Float::with_val(53, value.abs_ref())
}

/// An absolute error in binary64. One that is too small for these numbers becomes the
/// smallest normal one, because zero would mean that the value is exact.
pub(crate) fn error_number(error: &Float) -> f64 {
    let number = error.to_f64();
    if number < f64::MIN_POSITIVE && !error.is_zero() {
        f64::MIN_POSITIVE
    } else {
        number
    }
}

/// The equations of one basis of functions.
pub trait ConnectionSource: Send + Sync {
    /// Digest of everything the values of the solution depend on: equations,
    /// basis and normalisation. Start values of another identity are refused.
    fn identity(&self) -> &str;

    /// Number of functions.
    fn dimension(&self) -> usize;

    /// The known singular surfaces of the solution. A way that meets one is
    /// refused; the others set the variable and the number of points.
    fn walls(&self) -> &[Wall];

    /// The matrix on one line, for the given lanes. Work that does not depend
    /// on the point belongs here.
    fn on_line<'a>(&'a self, line: &Line, lanes: &LaneSet) -> Result<Box<dyn LineConnection + 'a>>;
}

/// The matrix `A(x)` of `dy/dx = A(x) y` in the parameter `x` of one line.
///
/// Samples are taken from several threads at once. A supplier with a large work
/// space keeps it between samples in itself, for example in a pool of as many
/// spaces as there are threads.
pub trait LineConnection: Sync {
    /// Which entries can differ from zero, the same at every point.
    fn pattern(&self) -> &BlockPattern;

    /// The only points `0 <= x <= 1` at which samples exist, if the supplier
    /// cannot take others. The start `x = 0` is no point of a polynomial, but a sample
    /// there tells whether the matrix has a pole at the start.
    fn points(&self) -> Option<&[Rational]> {
        None
    }

    /// The zeros of all denominators of the matrix in the parameter `x`, real and
    /// imaginary part, for all lanes. The transport refuses each one that lies closer
    /// to the way than the points around it, since a narrow singular point between two
    /// points leaves no other trace, unless samples next to it show that all solutions
    /// are regular there. A zero at which an
    /// entry can have a pole of order `m` has to be there `m` times, half an order from
    /// a root counted as one, and to many more digits than its distance from the way:
    /// both decide whether the samples show what the zero does. Zeros at which the
    /// solution is regular may be given; all others must be, unless they are
    /// farther from the way than its length. `None` if the supplier does not know
    /// them, which the report states.
    fn denominator_zeros(&self) -> Option<Vec<(Rational, Rational)>> {
        None
    }

    /// Whether the supplier has the denominators, so that `None` from
    /// [`Self::denominator_zeros`] means that the search for their zeros failed. No
    /// target counts as met then.
    fn has_denominators(&self) -> bool {
        false
    }

    /// The bits for the samples and the arithmetic of a transport that needs `least` and whose
    /// words hold `most`. Bits beyond `least` keep a transport whose errors grow on the way
    /// from beginning again with longer numbers and new samples. A supplier names more than
    /// `least` if they cost it little.
    fn suited_bits(&self, least: u32, most: u32) -> u32 {
        let _ = most;
        least
    }

    /// Set every entry of the pattern in every lane at `x`, zeros too, accurate to
    /// `bits` bits relative to its own size as far as the supplier can. The
    /// result must depend on `x` and `bits` only. The transport also asks for
    /// `x = 0`, unless [`Self::denominator_zeros`] shows that it is regular. A pole at `x`, which a false
    /// pole can have anywhere, is reported and not an error.
    fn sample(&self, x: &Rational, bits: u32, out: &mut SampleValues) -> Result<SampleReport>;

    /// Samples at several points, `out[i]` and the report `i` at `points[i]`. The
    /// transport asks for all points that a cell misses in one call; points at
    /// which a pole was reported follow in another call, moved a little.
    ///
    /// A supplier for which several points together are cheaper replaces this
    /// method and divides them as it likes, on up to `threads` threads. The
    /// values must not depend on the division: they are those of
    /// [`Self::sample`], bit by bit. An error should name its point, as the one of
    /// this default does. Every entry of `out` has to be set, zeros too. The
    /// supplier should check `context.cancellation` between its groups.
    fn sample_many(
        &self,
        points: &[Rational],
        bits: u32,
        threads: usize,
        context: &RunContext,
        out: &mut [SampleValues],
    ) -> Result<Vec<SampleReport>> {
        // Every index is taken once, so that no thread waits.
        let slots = out.iter_mut().map(Mutex::new).collect::<Vec<_>>();
        parallel::map(threads, points.len(), |index| {
            context.cancellation.check()?;
            let mut slot = slots[index].lock().unwrap_or_else(PoisonError::into_inner);
            let x = &points[index];
            self.sample(x, bits, &mut slot)
                .map_err(|error| at_point(error, x))
        })
        .into_iter()
        .collect()
    }
}

/// `error` with the point of the line at which it happened.
pub(crate) fn at_point(error: Error, x: &Rational) -> Error {
    let named = |why: String| format!("sample at x = {}: {why}", x.to_f64());
    match error {
        Error::InvalidInput(why) => Error::InvalidInput(named(why)),
        Error::Unsupported(why) => Error::Unsupported(named(why)),
        Error::Numerical(why) => Error::Numerical(named(why)),
        Error::Limit(why) => Error::Limit(named(why)),
        Error::Accuracy(why) => Error::Accuracy(named(why)),
        other => other,
    }
}

/// The instructions with which transports and the samples of
/// [`linear_source`](crate::linear_source) run in this program: `"avx512"`, `"avx2"` or
/// `"plain"`. The numbers are the same with all of them, the time is not. It is the fastest
/// that the processor has, unless the environment variable `RUSTFLOW_VECTORS` was set to a
/// slower one of these three words when the program first asked.
pub fn instructions() -> &'static str {
    crate::wide::Way::best().name()
}

/// What a supplier states about one sample.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SampleReport {
    /// Bits below the requested accuracy that cancellations have cost, in the
    /// worst entry.
    pub lost_bits: u32,
    /// Whether the matrix has a pole at the point, so that there are no values.
    /// The transport then takes a point next to it.
    pub pole: bool,
}

/// The entries of a [`BlockPattern`] at one point, in every lane.
#[derive(Clone, Debug)]
pub struct SampleValues {
    lanes: usize,
    real: Words,
    /// Allocated with the first entry that is not real.
    imaginary: Option<Words>,
    /// Which entries were set.
    written: Vec<bool>,
}

impl SampleValues {
    /// Space for `entries` entries and `lanes` lanes that hold at least `bits`
    /// bits; an error beyond the largest supported precision. Every entry has to be
    /// set, also one that is zero: a transport refuses a sample with others.
    pub fn new(entries: usize, lanes: usize, bits: u32) -> Result<Self> {
        let words = arithmetic::words_for(bits).ok_or_else(|| {
            Error::Limit(format!("collocation holds at most 1024 bits, not {bits}"))
        })?;
        Ok(Self {
            lanes,
            real: Words::new(words, entries * lanes),
            imaginary: None,
            written: vec![false; entries * lanes],
        })
    }

    /// Set every entry in every lane to zero, for suppliers that then set only the
    /// others.
    pub fn set_zero(&mut self) {
        self.imaginary = None;
        for index in 0..self.real.len() {
            self.real.clear(index);
        }
        self.written.fill(true);
    }

    /// Refuse a sample of another shape or with fewer bits than asked for, which a
    /// supplier can have put in the place of its own, and one with entries that were
    /// never set.
    pub(crate) fn check(&self, entries: usize, lanes: usize, bits: u32) -> Result<()> {
        let words = arithmetic::words_for(bits).unwrap_or(usize::MAX);
        let length = self.real.len();
        if self.lanes != lanes || length != entries * lanes {
            return Err(Error::InvalidInput(format!(
                "the supplier gave {length} numbers in {} lanes instead of {entries} entries in each of {lanes} lanes",
                self.lanes
            )));
        }
        if self.real.words() < words {
            return Err(Error::InvalidInput(format!(
                "the supplier gave numbers of {} bits instead of {bits}",
                64 * self.real.words()
            )));
        }
        if let Some(index) = self.written.iter().position(|written| !written) {
            return Err(Error::InvalidInput(format!(
                "the supplier did not set entry {} in lane {}: a zero has to be set too",
                index / lanes,
                index % lanes
            )));
        }
        Ok(())
    }

    /// Set an entry, by its index in the pattern. It must be finite.
    pub fn set(&mut self, entry: usize, lane: usize, value: &Complex) -> Result<()> {
        self.set_parts(entry, lane, value.real(), Some(value.imag()))
    }

    /// The words of the real part of an entry.
    pub(crate) fn mantissa(&self, index: usize) -> &[u64] {
        self.real.mantissa(index)
    }

    /// For tests: change one bit of a value.
    pub(crate) fn spoil(&mut self, index: usize, word: usize, bit: u32) {
        self.real.spoil(index, word, bit);
    }

    /// Whether there is a place for every entry in every lane, and no other.
    pub(crate) fn has_size(&self, entries: usize, lanes: usize) -> bool {
        self.lanes == lanes && self.written.len() == entries * lanes
    }

    /// Words of 64 bits of every value.
    pub(crate) fn words(&self) -> usize {
        self.real.words()
    }

    /// Space for as many entries of as many bits in `lanes` lanes.
    pub(crate) fn with_lanes(&self, lanes: usize) -> Self {
        let length = self.real.len() / self.lanes * lanes;
        Self {
            lanes,
            real: Words::new(self.real.words(), length),
            imaginary: None,
            written: vec![false; length],
        }
    }

    /// Take the lanes `first ..` of a real sample from [`Self::with_lanes`].
    pub(crate) fn take_lanes(&mut self, from: &Self, first: usize) {
        for index in 0..self.real.len() {
            let (entry, lane) = (index / self.lanes, index % self.lanes);
            let other = entry * from.lanes + first + lane;
            self.real.copy(index, &from.real, other);
            self.written[index] = from.written[other];
        }
        self.imaginary = None;
    }

    /// The real part of an entry.
    pub(crate) fn real_part(&self, index: usize) -> Float {
        self.real.float(index)
    }

    /// Set a real entry from the words of its mantissa, whose highest bit is set, by
    /// their number from the top; without an exponent it is zero.
    pub(crate) fn put(
        &mut self,
        index: usize,
        negative: bool,
        exponent: Option<i32>,
        word: impl Fn(usize) -> u64,
    ) {
        self.written[index] = true;
        match exponent {
            Some(exponent) => self.real.put(index, negative, exponent, word),
            None => self.real.clear(index),
        }
        if let Some(parts) = &mut self.imaginary {
            parts.clear(index);
        }
    }

    /// Set an entry to a real number, which must be finite.
    pub fn set_real(&mut self, entry: usize, lane: usize, value: &Float) -> Result<()> {
        self.set_parts(entry, lane, value, None)
    }

    fn set_parts(
        &mut self,
        entry: usize,
        lane: usize,
        real: &Float,
        imaginary: Option<&Float>,
    ) -> Result<()> {
        let index = entry * self.lanes + lane;
        if lane >= self.lanes || index >= self.real.len() {
            return Err(Error::InvalidInput(format!(
                "no entry {entry} in lane {lane} of the sample"
            )));
        }
        let imaginary = imaginary.filter(|value| !value.is_zero());
        for value in std::iter::once(real).chain(imaginary) {
            // Exponents stay far inside those of the inner products.
            if !value.is_finite() || value.get_exp().is_some_and(|e| e.abs() > 1 << 26) {
                return Err(Error::Numerical(format!(
                    "entry {entry} of a sample of the connection is not a finite number of moderate size"
                )));
            }
        }
        self.written[index] = true;
        self.real.set(index, real);
        match (imaginary, &mut self.imaginary) {
            (Some(value), parts) => {
                let (words, length) = (self.real.words(), self.real.len());
                parts
                    .get_or_insert_with(|| Words::new(words, length))
                    .set(index, value);
            }
            (None, Some(parts)) => parts.clear(index),
            (None, None) => {}
        }
        Ok(())
    }

    /// The same values with another number of words.
    fn resized(self, words: usize) -> Self {
        let resize = |old: Words| {
            if old.words() == words {
                return old;
            }
            let mut new = Words::new(words, old.len());
            for index in 0..old.len() {
                new.set(index, &old.float(index));
            }
            new
        };
        Self {
            lanes: self.lanes,
            real: resize(self.real),
            imaginary: self.imaginary.map(resize),
            written: self.written,
        }
    }

    /// The stored entry.
    pub fn get(&self, entry: usize, lane: usize) -> Complex {
        let index = entry * self.lanes + lane;
        let bits = 64 * self.real.words() as u32;
        let imaginary = self.imaginary.as_ref().map(|parts| parts.float(index));
        Complex::with_val(
            bits,
            (
                self.real.float(index),
                imaginary.unwrap_or_else(|| Float::new(bits)),
            ),
        )
    }
}
