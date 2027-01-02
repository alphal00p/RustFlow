//! Exact tests of the way, its cells and their points.
use super::arithmetic::words_for;
use super::grid::{Cell, Map, free_points, nested_order};
use super::{ConnectionSource, ExactPoint, LaneBoundary, LaneSet, Line, LineConnection, Wall};
use crate::algebraic::segment_zeros;
use crate::family::{encode_complex, imaginary_parameter};
use crate::{Error, Result, RunContext};
use rug::Rational;
use std::sync::Arc;
use symbolica::prelude::{
    Atom, AtomCore, IntegerRing, PolyVariable, Q, RationalPolynomial, Symbol, Z, symbol,
};

/// Digits per point below which a cell is split.
pub(super) const LEAST_RATE: f64 = 0.4;
/// Digits per point that are assumed where no wall is known.
pub(super) const LARGEST_RATE: f64 = 1.2;

/// Largest accepted numbers; the memory of a cell grows with the square of its
/// points.
const MAX_POINTS: usize = 1000;
const MAX_CELLS: usize = 10_000;
const MAX_THREADS: usize = 1024;
/// Most functions for which [`StartErrors::Estimated`] adds the moduli.
const SUMMED_FUNCTIONS: usize = 64;

/// How the errors of the start values are carried to the end.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum StartErrors {
    /// [`Self::SumOfModuli`] for up to 64 functions. For more, from twelve solutions with
    /// pseudo-random weights: cheap, and an estimate. **It can be too small if the errors of
    /// the start values have a common cause**, so that they add up: 1.64 times was seen for 200
    /// functions and 1.74 times for 400. No limit is known: the weights are fixed, and there are
    /// combinations of errors that all twelve miss by any factor.
    #[default]
    Estimated,
    /// The sum of the moduli, from one solution for every function: the largest
    /// error that start values with the stated errors can cause, up to the accuracy
    /// of the solutions in binary64. Behind a zero of a denominator that the points do not
    /// resolve, their change is an estimate, see `docs/collocation.md`. **Take this if you use
    /// the stated errors.** The memory grows with the square of the number of functions.
    SumOfModuli,
}

/// Request of a transport.
#[derive(Clone, Debug, PartialEq)]
pub struct CollocationOptions {
    /// Requested relative digits: the error of every function, over its largest
    /// modulus on the way, below `10^-digits`.
    pub digits: u32,
    /// Further decimal digits of the samples and of the arithmetic. They have to
    /// cover the growth of errors on the way, which [`super::transport`] measures;
    /// it takes more by itself, at the price of new samples.
    pub guard_digits: u32,
    /// Digits beyond the requested ones for the first number of points,
    /// `(digits + reserve_digits)` over the digits per point: for the growth of
    /// errors on the way, and for polynomials that mix the solution where the
    /// matrix has false poles. More points follow only if these do not suffice.
    /// The need belongs to the system, from 2 to 27 digits in tests; the report
    /// of one transport states it for the next.
    pub reserve_digits: u32,
    /// Largest number of points of one cell, up to 1000.
    pub max_points: usize,
    /// Points of every cell at which the equations are tested only, from 2 to 1000. The largest
    /// defect can lie between them. With fewer points it is missed more often, and the
    /// stated errors are too small then.
    pub check_points: usize,
    /// Largest number of cells of the way, up to 10000.
    pub max_cells: usize,
    /// How the errors of the start values are carried.
    pub start_errors: StartErrors,
    /// Refuse unless the growth of the equations between the points is tested, see
    /// [`super::ErrorGrowth`]. Only a source that knows the zeros of its denominators allows
    /// this, or a statement with `nothing_nearer`.
    pub require_tested_growth: bool,
    /// A statement of the caller about a source that does not know the zeros of its
    /// denominators: the matrix has no singular point nearer to the way than this, in units of
    /// the length of the way, except on the walls. **A false pole counts as well**, a pole of the
    /// matrix at which all solutions are regular. The transport cannot test the statement; it
    /// divides the way until the points are closer to each other, so that they would see
    /// everything that is farther away, and tests how errors grow between them, see
    /// [`super::ErrorGrowth`]. Without it no target counts as met for such a source, since a
    /// singular point between two points can change the solution by any amount without a trace.
    pub nothing_nearer: Option<f64>,
    /// Repeat the transport once, with all points of every cell, those of the test included,
    /// and at least 60 % as many new ones, and compare the values, see [`super::ValueTest`].
    /// The values and errors stay those of the first transport. This takes the samples at the
    /// new points and a second solution with more unknowns.
    pub repeat: bool,
    /// Worker threads, up to 1024. The result does not depend on them, bit by bit.
    pub threads: usize,
}

impl Default for CollocationOptions {
    fn default() -> Self {
        Self {
            digits: 20,
            guard_digits: 10,
            reserve_digits: 9,
            max_points: 120,
            check_points: 16,
            max_cells: 16,
            start_errors: StartErrors::Estimated,
            require_tested_growth: false,
            nothing_nearer: None,
            repeat: false,
            threads: 1,
        }
    }
}

impl StartErrors {
    /// Whether the errors of so many functions are carried one by one.
    pub(super) fn are_summed(self, functions: usize) -> bool {
        self == Self::SumOfModuli || functions <= SUMMED_FUNCTIONS
    }
}

impl CollocationOptions {
    /// Bits of the arithmetic.
    pub(super) fn bits(&self) -> u32 {
        (f64::from(self.digits + self.guard_digits) * std::f64::consts::LOG2_10).ceil() as u32 + 12
    }

    /// The digits, with the guard digits, for which [`Self::bits`] gives so many bits.
    pub(super) fn digits_of(&self, bits: u32) -> u32 {
        (f64::from(bits.saturating_sub(12)) / std::f64::consts::LOG2_10) as u32
    }

    pub(super) fn validate(&self) -> Result<()> {
        if self.digits == 0 || self.digits > 300 || self.guard_digits > 300 {
            return Err(Error::InvalidInput(
                "collocation needs 1 to 300 digits and at most 300 guard digits".into(),
            ));
        }
        if words_for(self.bits()).is_none() {
            return Err(Error::Limit("collocation holds at most 1024 bits".into()));
        }
        if self
            .nothing_nearer
            .is_some_and(|distance| !(distance > 0.0 && distance.is_finite()))
        {
            return Err(Error::InvalidInput(
                "nothing_nearer is a distance: positive and finite".into(),
            ));
        }
        if self.max_points < 4 || self.check_points < 2 || self.max_cells == 0 || self.threads == 0
        {
            return Err(Error::InvalidInput(
                "collocation needs at least 4 points, two check points, one cell and one thread"
                    .into(),
            ));
        }
        for (name, value, largest) in [
            ("max_points", self.max_points, MAX_POINTS),
            ("check_points", self.check_points, MAX_POINTS),
            ("max_cells", self.max_cells, MAX_CELLS),
            ("threads", self.threads, MAX_THREADS),
        ] {
            if value > largest {
                return Err(Error::Limit(format!(
                    "collocation takes {name} up to {largest}, not {value}"
                )));
            }
        }
        Ok(())
    }
}

/// A cell and the points it starts with.
#[derive(Clone, Debug, PartialEq)]
pub(super) struct PlannedCell {
    pub(super) cell: Cell,
    /// Digits per point of the rule.
    pub(super) rate: f64,
    /// Points after the start, without those of the check.
    pub(super) points: usize,
}

/// The way of one transport: its cells, their variables and numbers of points.
#[derive(Clone, Debug)]
pub struct CollocationPlan {
    pub(super) identity: String,
    pub(super) line: Line,
    pub(super) lanes: LaneSet,
    pub(super) options: CollocationOptions,
    pub(super) cells: Vec<PlannedCell>,
    /// Zeros of the walls in the parameter of the line.
    pub(super) zeros: Arc<Vec<(f64, f64)>>,
}

impl CollocationPlan {
    /// Ends of the cells on the way, from 0 to 1.
    pub fn cells(&self) -> Vec<(Rational, Rational)> {
        self.cells
            .iter()
            .map(|c| (c.cell.from.clone(), c.cell.to.clone()))
            .collect()
    }

    /// The points of the line at which the transport takes its first samples,
    /// for suppliers that compute them in advance. `extra` more for every cell
    /// are those that it adds next if the first are not enough. The start `x = 0`,
    /// which is tested for a pole, is not among them, and neither are those next to
    /// zeros of denominators. A cell never takes more than `max_points` and
    /// `check_points` together, so a larger `extra` gives no more. A supplier with
    /// stored points uses its own.
    pub fn points(&self, extra: usize) -> Vec<Rational> {
        let options = &self.options;
        self.cells
            .iter()
            .flat_map(|c| {
                let count = c.points.saturating_add(extra).min(options.max_points);
                free_points(&c.cell, count + options.check_points)
            })
            .collect()
    }

    /// Smallest number of digits per point that the known walls allow; an
    /// assumption where there are none.
    pub fn digits_per_point(&self) -> f64 {
        self.cells.iter().map(|c| c.rate).fold(f64::MAX, f64::min)
    }
}

/// The restriction of a wall to the line: Gaussian rational coefficients of the
/// powers of `x`.
pub(super) fn restriction(
    wall: &Wall,
    line: &Line,
) -> Result<Vec<(symbolica::prelude::Rational, symbolica::prelude::Rational)>> {
    let invalid = |why: String| Error::InvalidInput(format!("wall {}: {why}", wall.name));
    let x: Symbol = symbol!("symbolica_amflow::collocation_parameter");
    let unit = Atom::var(imaginary_parameter());
    let number = |value: &(Rational, Rational)| {
        Atom::num(value.0.clone()) + Atom::num(value.1.clone()) * &unit
    };
    let rules = line
        .from
        .0
        .iter()
        .zip(line.to.0.values())
        .map(|((&variable, a), b)| {
            let step = (Rational::from(&b.0 - &a.0), Rational::from(&b.1 - &a.1));
            (
                Atom::var(variable),
                number(a) + Atom::var(x) * number(&step),
            )
        })
        .collect();
    let form = crate::family::substitute(&encode_complex(&wall.form), &rules);
    let variables = Arc::new(vec![
        PolyVariable::Symbol(x),
        PolyVariable::Symbol(imaginary_parameter()),
    ]);
    let fraction: RationalPolynomial<IntegerRing, u16> = form
        .try_to_rational_polynomial(&Q, &Z, variables)
        .map_err(|e| invalid(e.to_string()))?;
    if fraction.numerator.nvars() != 2 || !fraction.denominator.is_constant() {
        return Err(invalid(
            "a polynomial in the variables of the line is required".into(),
        ));
    }
    let zero = symbolica::prelude::Rational::zero;
    let mut line = vec![(zero(), zero())];
    for term in &fraction.numerator {
        let (power, unit) = (term.exponents[0] as usize, term.exponents[1]);
        if line.len() <= power {
            line.resize(power + 1, (zero(), zero()));
        }
        let mut value = symbolica::prelude::Rational::from(term.coefficient.clone());
        if unit % 4 >= 2 {
            value = -value;
        }
        let target = if unit % 2 == 1 {
            &mut line[power].1
        } else {
            &mut line[power].0
        };
        *target = &*target + &value;
    }
    Ok(line)
}

/// The zeros of all walls in the parameter of the line, after the exact test
/// that none lies on the way, ends included.
pub(super) fn wall_zeros(walls: &[Wall], line: &Line) -> Result<Vec<(f64, f64)>> {
    let mut zeros = Vec::new();
    for wall in walls {
        let restricted = restriction(wall, line)?;
        zeros.extend(segment_zeros(
            &format!("wall {}", wall.name),
            restricted,
            &RunContext::default(),
        )
        .map_err(|error| match error {
            Error::Unsupported(why) if why.contains("meets a singular point") => {
                Error::Unsupported(format!(
                    "the way meets the wall {}: end it before, or go around with several lines through complex points",
                    wall.name
                ))
            }
            other => other,
        })?);
    }
    Ok(zeros)
}

/// The cell with the variable that promises the most digits per point.
pub(super) fn best_cell(from: Rational, to: Rational, zeros: &[(f64, f64)]) -> (Cell, f64) {
    let (low, high) = (from.to_f64(), to.to_f64());
    let real = |z: &&(f64, f64)| z.1.abs() <= 1e-13 * z.0.abs();
    let left = zeros
        .iter()
        .filter(real)
        .map(|z| z.0)
        .filter(|&x| x < low)
        .fold(f64::NEG_INFINITY, f64::max);
    let right = zeros
        .iter()
        .filter(real)
        .map(|z| z.0)
        .filter(|&x| x > high)
        .fold(f64::INFINITY, f64::min);
    let left = Rational::from_f64(left).filter(|a| *a < from);
    let right = Rational::from_f64(right).filter(|b| *b > to);
    let maps = [
        Some(Map::Linear),
        left.clone().map(Map::Left),
        right.clone().map(Map::Right),
        left.zip(right).map(|(a, b)| Map::Both(a, b)),
    ];
    let mut best: Option<(Cell, f64)> = None;
    for map in maps.into_iter().flatten() {
        let cell = Cell {
            from: from.clone(),
            to: to.clone(),
            map,
        };
        let rate = cell.digits_per_point(zeros);
        if best.as_ref().is_none_or(|(_, largest)| rate > *largest) {
            best = Some((cell, rate));
        }
    }
    best.expect("the linear variable is always possible")
}

/// About halves of a cell in its variable. The cut avoids the zeros of denominators,
/// `places`: errors at the start of a cell next to one can grow by a large factor.
pub(super) fn halves(cell: &Cell, zeros: &[(f64, f64)], places: &[(f64, f64)]) -> [(Cell, f64); 2] {
    const PARTS: usize = 32;
    let at = |part: usize| cell.point(part as f64 / PARTS as f64);
    // Distance from the nearest zero over that of these points, at most 1, and less for
    // points far from the middle.
    let quality = |part: usize| {
        let [low, x, high] = [part - 1, part, part + 1].map(|part| at(part).to_f64());
        let step = 0.5 * (high - low);
        let distances = places.iter().map(|z| (x - z.0).hypot(z.1) / step);
        distances.fold(1.0, f64::min) - 0.02 * part.abs_diff(PARTS / 2) as f64
    };
    let best = (PARTS / 4 + 1..=PARTS * 3 / 4).fold(PARTS / 4, |best, part| {
        if quality(part) > quality(best) {
            part
        } else {
            best
        }
    });
    let middle = at(best);
    [
        best_cell(cell.from.clone(), middle.clone(), zeros),
        best_cell(middle, cell.to.clone(), zeros),
    ]
}

/// First number of points for a cell of the given rate.
pub(super) fn first_points(rate: f64, options: &CollocationOptions) -> usize {
    let digits = f64::from(options.digits.saturating_add(options.reserve_digits));
    let points = (digits / rate.min(LARGEST_RATE)).ceil() as usize;
    points.min(options.max_points)
}

/// The points of a cell in the order of use: free ones, or those the supplier
/// has, without those that were `left_out`.
pub(super) fn cell_points(
    cell: &Cell,
    connection: &dyn LineConnection,
    left_out: &[Rational],
    count: usize,
) -> Vec<Rational> {
    match connection.points() {
        None => free_points(cell, count),
        Some(points) => {
            let mut points = points
                .iter()
                .filter(|x| **x > cell.from && **x <= cell.to && !left_out.contains(x))
                .cloned()
                .collect::<Vec<_>>();
            points.sort_unstable();
            points.dedup();
            let mut points = nested_order(cell, &points);
            points.truncate(count);
            points
        }
    }
}

/// Plan the transport of `start` to `target`: test exactly that no wall has a
/// zero on the way (an error names the wall), choose the variable and split
/// the way where the walls allow too few digits per point.
pub fn plan(
    source: &dyn ConnectionSource,
    start: &LaneBoundary,
    target: &ExactPoint,
    options: &CollocationOptions,
) -> Result<CollocationPlan> {
    options.validate()?;
    let line = Line {
        from: start.point.clone(),
        to: target.clone(),
    };
    line.validate()?;
    if start.identity != source.identity() {
        return Err(Error::InvalidInput(
            "the start values belong to other equations or another basis".into(),
        ));
    }
    let zeros = wall_zeros(source.walls(), &line)?;
    let connection = source.on_line(&line, &start.lanes)?;
    let mut cells = Vec::new();
    let mut waiting = vec![best_cell(Rational::new(), Rational::from(1), &zeros)];
    let mut places = None;
    while let Some((cell, rate)) = waiting.pop() {
        // Stored points are not divided among cells.
        if rate < LEAST_RATE && connection.points().is_none() {
            if cells.len() + waiting.len() + 2 > options.max_cells {
                return Err(Error::Limit(format!(
                    "the walls next to the way need more than {} cells",
                    options.max_cells
                )));
            }
            let places = places.get_or_insert_with(|| {
                let zeros = connection.denominator_zeros().unwrap_or_default();
                let short =
                    |zero: &(rug::Rational, rug::Rational)| (zero.0.to_f64(), zero.1.to_f64());
                zeros.iter().map(short).collect::<Vec<_>>()
            });
            let [first, second] = halves(&cell, &zeros, places);
            waiting.extend([second, first]);
            continue;
        }
        let mut points = first_points(rate, options);
        if let Some(stored) = connection.points() {
            if stored.iter().all(|x| *x != 1) {
                return Err(Error::InvalidInput(
                    "the stored points do not reach the end of the way: a sample at x = 1 is needed"
                        .into(),
                ));
            }
            let available = stored.iter().filter(|x| **x > 0 && **x <= 1).count();
            if available < options.check_points + 3 {
                return Err(Error::InvalidInput(format!(
                    "{available} stored points are too few for a transport with {} points that only test the equations; take fewer of these with the option check_points",
                    options.check_points
                )));
            }
            points = points.min(available - options.check_points);
        }
        let rate = rate.min(LARGEST_RATE);
        cells.push(PlannedCell { cell, rate, points });
    }
    Ok(CollocationPlan {
        identity: start.identity.clone(),
        line,
        lanes: start.lanes.clone(),
        options: options.clone(),
        cells,
        zeros: Arc::new(zeros),
    })
}
