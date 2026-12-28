//! The transport over the cells of a plan, its error estimate and its solution.
use super::arithmetic::{Words, dispatch, words_for};
use super::close::{Close, Fit, Parts, Place, Strength, add};
use super::grid::{Cell, DefectShape, Gaps, Grid, Influence, defect_shape};
use super::planner::{
    CollocationOptions, CollocationPlan, LARGEST_RATE, PlannedCell, cell_points, first_points,
    halves,
};
use super::regular::Solutions;
use super::repeats::{ErrorGrowth, Repeat, ValueTest, compare, more_points};
use super::solver::{
    Carried, Check, Jump, LARGEST_OPEN, Layout, Origin, PROBE_SEED, PROBES, Probes, Problem,
    Solution, Work, first_probes, ratio, solve, weight, worse,
};
use super::{ConnectionSource, LaneBoundary, LineConnection, SampleValues, parallel};
use crate::{Error, Result, RunContext};
use rug::{Complex, Float, Rational};
use std::collections::BTreeMap;

/// Distance from a zero of a denominator, over the length of the cell, at which a
/// point counts as a pole of the matrix.
const AT_A_POLE: f64 = 1e-12;

/// Largest ratio of the last coefficients to the largest value at which they count
/// as falling.
const LEAST_FALL: f64 = 1e-3;

/// Largest relative error of a cell for which the estimates hold. They are of first
/// order: if they reach the size of the solution, it can be another function, and
/// much smaller than the true one.
const LARGEST_ERROR: f64 = 0.1;

/// Bits for distances and rests next to a zero of a denominator: their exponents
/// can be outside of the range of binary64.
const PLACE_BITS: u32 = 64;

/// Largest growth of an error between the start of a cell and the points next to it. The
/// probes are binary64 numbers and lose more than that.
const LARGEST_GROWTH: f64 = 1e10;

/// Largest number of bits of the samples next to a zero of a denominator.
const MOST_BITS: u32 = 1024;

/// Bits for what the equations can make of a change next to such a zero later.
const FURTHER: u32 = 40;

/// Repetitions of a transport that misses its target.
const REPETITIONS: usize = 2;

/// What a transport that misses its target needs. More points and shorter cells
/// were tried already, as far as the options allow.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Shortfall {
    /// The errors of the start values are too large at the end: supply
    /// [`CollocationReport::start_digits`] digits.
    StartValues,
    /// The errors still fell with more points when they ran out: raise
    /// `max_points` or `max_cells`, or declare the wall that is missing.
    Points,
    /// More points do not help against rounding and errors of the samples: raise
    /// `guard_digits` if the supplier follows the requested bits, otherwise it
    /// has to give better samples.
    Samples,
    /// The errors are below the target, but the zeros of the denominators were not
    /// found, see [`ClosePoles::ZerosNotFound`]: more digits do not help, another way or
    /// other functions can.
    ClosePoles,
    /// The values changed in a repeat with more points, or it failed, see
    /// [`ValueTest::NotSettled`] and [`ValueTest::RepeatFailed`]: more `reserve_digits`, the
    /// matrix as rational functions or another way can help.
    Unsettled,
}

/// Whether the matrix was tested next to the zeros of its denominators. A pair of poles
/// that is closer to the way than the points around it can change the solution without
/// any other trace, see `docs/collocation.md` for the size that hides.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ClosePoles {
    /// All zeros are known, and those next to the way were tested.
    Tested,
    /// The supplier cannot know the zeros. `target_met` holds if there is no such pair.
    NotTested,
    /// The supplier has the denominators, but did not find their zeros. Then `target_met`
    /// is false.
    ZerosNotFound,
}

impl std::fmt::Display for ClosePoles {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::Tested => "close pairs of poles tested",
            Self::NotTested => "close pairs of poles not tested",
            Self::ZerosNotFound => {
                "close pairs of poles not tested: the zeros of the denominators were not found"
            }
        })
    }
}

/// What one transport found out about itself. The lists have one number for
/// every function: the worst lane at the end of the way, relative to the largest
/// modulus of the function on the way. A function smaller than the resolution of
/// the arithmetic next to the largest one is judged on that resolution instead.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct CollocationReport {
    /// Samples of the matrix that were taken, without the test of the start for a
    /// pole.
    pub samples: usize,
    /// Cells of the way.
    pub cells: usize,
    /// Decimal digits gained by every point, measured in the slowest cell.
    pub digits_per_point: f64,
    /// Moduli of the last three Chebyshev coefficients, summed.
    pub last_coefficients: Vec<f64>,
    /// Errors from the defect at the points of the check, from the samples, from
    /// the rounding and from earlier cells.
    pub defect: Vec<f64>,
    /// Errors from those of the start values.
    pub inherited: Vec<f64>,
    /// How much the equations enlarge errors of the start: `inherited` over the
    /// largest relative error of a start value; empty for exact start values.
    pub growth: Vec<f64>,
    /// Decimal digits below the requested accuracy of the samples that the
    /// supplier lost at the worst point.
    pub lost_digits: f64,
    /// Relative decimal digits that all start values need so that their errors
    /// alone stay below the target at the end; `None` for exact start values.
    pub start_digits: Option<f64>,
    /// The [`super::CollocationOptions::reserve_digits`] with which the first
    /// points of every cell would have been enough: the digits that the points
    /// promise by the rule of the plan less those that they reached. It belongs
    /// to the equations and hardly depends on the requested digits, so it serves
    /// the next transports of the same system; three digits more cover its
    /// unevenness. Too large, by up to nine digits in tests, where noise or
    /// rounding stopped the gain.
    pub reserve_digits: f64,
    /// Zeros of denominators of the matrix that lie closer to the way than the
    /// points around them and were tested with samples of their own. `None` if
    /// the source does not know its zeros: a singular point in a gap between two
    /// points would then go unnoticed.
    pub denominator_zeros: Option<usize>,
    /// The same in words, to be stated beside `target_met`.
    pub close_poles: ClosePoles,
    /// Stored points that were left out because the matrix has a pole there.
    pub left_out: Vec<Rational>,
    /// Whether the start of the way was tested for a pole of the matrix, where start
    /// values do not determine the solution. `false` for a supplier with stored points
    /// if the start is not among them; [`super::TabulatedSource::record`] adds it.
    pub start_tested: bool,
    /// Largest number of corrections of a coupled block.
    pub corrections: usize,
    /// Coupled blocks that needed a factorisation in long arithmetic, over all
    /// lanes and cells.
    pub long_blocks: usize,
    /// Bits of the arithmetic.
    pub working_bits: u32,
    /// Seed of the pseudo-random weights of the error estimate. It is fixed: every
    /// transport uses the same weights.
    pub probe_seed: u64,
    /// Whether the sum of the three errors of every function is below the
    /// target. It is false as well if the zeros of the denominators were not found, see
    /// `close_poles`, or if a repeat did not settle the values, see `value_test`. The errors
    /// are estimates, so this is no proof. An error of the start values
    /// that is larger than stated and that the equations allow stays invisible, and so
    /// does a close pair of poles if `close_poles` says that none was tested.
    pub target_met: bool,
    /// Whether the growth of the equations between the points was tested. The stated errors
    /// belong to the values, provided the points resolve the true solution.
    pub error_growth: ErrorGrowth,
    /// Whether the values were tested by a repeat with more points. The values and their
    /// errors are always those of the first transport.
    pub value_test: ValueTest,
    /// What helps if the target was missed.
    pub shortfall: Option<Shortfall>,
}

/// The result of [`transport`].
#[derive(Clone, Debug)]
pub struct LaneTransport {
    /// The values at the target, with estimates of their absolute errors.
    pub boundary: LaneBoundary,
    /// The solution on the whole way.
    pub solution: LineSolution,
    /// Evidence.
    pub report: CollocationReport,
}

/// The solution as polynomials on the cells of one line.
#[derive(Clone, Debug)]
pub struct LineSolution {
    start: LaneBoundary,
    line: super::Line,
    cells: Vec<SolvedCell>,
}

#[derive(Clone, Debug)]
struct SolvedCell {
    cell: Cell,
    /// The start and the points after it, in the order of use.
    nodes: Vec<Rational>,
    /// Words of the arithmetic.
    words: usize,
    lanes: Vec<Solution>,
    /// Steps of the probes between two nodes, by lane.
    jumps: Vec<Vec<Jump>>,
}

/// Values of one lane at one point with both kinds of absolute errors.
pub(super) struct Point {
    pub(super) values: Vec<Complex>,
    pub(super) inherited: Vec<f64>,
    pub(super) defect: Vec<f64>,
}

impl SolvedCell {
    fn at(&self, x: &Rational) -> Vec<Point> {
        let n = self.nodes.len();
        let dimension = self.lanes[0].tail.len();
        let errors = |lane: &Solution, nodes: &[usize]| {
            let largest = |errors: &[f64], component: usize| {
                nodes
                    .iter()
                    .map(|node| errors[component * n + node])
                    .fold(0.0, f64::max)
            };
            (0..dimension)
                .map(|c| {
                    (
                        largest(&lane.inherited, c),
                        largest(&lane.defect, c) + lane.tail[c],
                    )
                })
                .unzip()
        };
        if let Some(node) = self.nodes.iter().position(|node| node == x) {
            return self
                .lanes
                .iter()
                .map(|lane| {
                    let (inherited, defect) = errors(lane, &[node]);
                    let values = (0..dimension)
                        .map(|c| lane.values.get(c * n + node))
                        .collect();
                    Point {
                        values,
                        inherited,
                        defect,
                    }
                })
                .collect();
        }
        let below = (0..n)
            .filter(|&i| self.nodes[i] < *x)
            .max_by(|&i, &j| self.nodes[i].cmp(&self.nodes[j]));
        let above = (0..n)
            .filter(|&i| self.nodes[i] > *x)
            .min_by(|&i, &j| self.nodes[i].cmp(&self.nodes[j]));
        let neighbours = below.into_iter().chain(above).collect::<Vec<_>>();
        let grid = Grid::new(&self.cell, &self.nodes, self.words);
        let (weights, _) = grid.between(&self.cell, x);
        self.lanes
            .iter()
            .map(|lane| {
                let (inherited, defect) = errors(lane, &neighbours);
                let values = (0..dimension)
                    .map(|c| {
                        let mut sum = Complex::new(64 * self.words as u32);
                        for (j, weight) in weights.iter().enumerate() {
                            sum += lane.values.get(c * n + j) * weight;
                        }
                        sum
                    })
                    .collect();
                Point {
                    values,
                    inherited,
                    defect,
                }
            })
            .collect()
    }
}

impl Solved {
    /// Whether binary64 numbers show how errors grow from every node to the end. Next to a zero
    /// at which all solutions are regular some of them are small, and nothing hides there.
    fn shows_growth(&self) -> bool {
        let SolvedCell {
            cell, nodes, lanes, ..
        } = &self.cell;
        let width = Rational::from(&cell.to - &cell.from).to_f64();
        lanes.iter().enumerate().all(|(lane, solution)| {
            solution.open.iter().enumerate().all(|(block, open)| {
                let mut hidden = nodes.iter().zip(&open.hidden);
                hidden.all(|(node, hidden)| {
                    let known = self.regular.iter().filter(|(of, ..)| *of == lane);
                    let known = known.map(|(_, zero, powers)| {
                        let near = distance(node, zero).to_f64() / width;
                        near.min(1.0).powi(powers[block] as i32)
                    });
                    *hidden <= 1.0 || *hidden * known.product::<f64>() <= 1.0
                })
            })
        })
    }
}

impl SolvedCell {
    /// The start of the next cell. The probes are taken out of the solution.
    fn end(&mut self, number: usize, carried: Carried) -> Start {
        let count = carried.count();
        let to = self.cell.to.clone();
        let jumps = std::mem::take(&mut self.jumps);
        let points = self.at(&to);
        let n = self.nodes.len();
        // The end is a node, unless the matrix has a pole there.
        let weights = match self.nodes.iter().position(|node| *node == to) {
            Some(end) => (0..n).map(|j| f64::from(u8::from(j == end))).collect(),
            None => {
                let grid = Grid::new(&self.cell, &self.nodes, self.words);
                let (weights, _) = grid.between(&self.cell, &to);
                weights.iter().map(|w| w.to_f64()).collect::<Vec<_>>()
            }
        };
        self.lanes
            .iter_mut()
            .zip(points)
            .enumerate()
            .map(|(index, (lane, point))| {
                let nodes = std::mem::take(&mut lane.probes);
                let mut probes = nodes.map(|errors| {
                    (0..lane.tail.len() * count)
                        .map(|index| {
                            let (component, probe) = (index / count, index % count);
                            let along = errors[component * n * count + probe..].iter();
                            let along = along.step_by(count).zip(&weights);
                            along.map(|(error, weight)| error * weight).sum()
                        })
                        .collect::<Vec<f64>>()
                });
                // The polynomials between the nodes do not see a step.
                for jump in jumps.get(index).into_iter().flatten() {
                    let seen = weights.iter().zip(&jump.after);
                    let seen = seen.map(|(weight, after)| weight * f64::from(u8::from(*after)));
                    let missing = 1.0 - seen.sum::<f64>();
                    for (probes, change) in probes.iter_mut().zip(&jump.probes) {
                        let change = change.iter().map(|change| missing * change);
                        probes.iter_mut().zip(change).for_each(|(p, c)| *p += c);
                    }
                }
                for (index, error) in probes[0].iter_mut().enumerate() {
                    let (component, probe) = (index / count, index % count);
                    if probe >= carried.boundary {
                        let probe = probe - carried.boundary + PROBES;
                        *error += lane.tail[component]
                            * weight(Origin::Tail, number, component, 0, probe);
                    }
                }
                StartLane { point, probes }
            })
            .collect()
    }
}

impl LineSolution {
    /// Values and estimates of their errors, no bounds, at any point `0 <= x <= 1` of
    /// the line, without another sample of the matrix.
    pub fn at(&self, x: &Rational) -> Result<LaneBoundary> {
        if *x < 0 || *x > 1 {
            return Err(Error::InvalidInput(format!(
                "the solution is known for 0 <= x <= 1, not at x = {x}"
            )));
        }
        if *x == 0 {
            return Ok(self.start.clone());
        }
        let cell = self
            .cells
            .iter()
            .find(|cell| *x <= cell.cell.to)
            .expect("the cells cover the way");
        let points = cell.at(x);
        Ok(LaneBoundary {
            identity: self.start.identity.clone(),
            point: self.line.at(x),
            lanes: self.start.lanes.clone(),
            errors: points
                .iter()
                .map(|p| {
                    p.inherited
                        .iter()
                        .zip(&p.defect)
                        .map(|(a, b)| a + b)
                        .collect()
                })
                .collect(),
            values: points.into_iter().map(|p| p.values).collect(),
        })
    }
}

/// Start values of a cell with their errors.
pub(super) struct StartLane {
    pub(super) point: Point,
    probes: Probes,
}

/// The start of a cell, by lane.
pub(super) type Start = Vec<StartLane>;

/// Everything that stays the same for all cells.
struct Run<'a> {
    plan: &'a CollocationPlan,
    connection: &'a dyn LineConnection,
    layout: Layout,
    context: &'a RunContext,
    words: usize,
    bits: u32,
    /// Factorise in long arithmetic from the start.
    long: bool,
    /// Digits by which the cells have to be better than the target, because
    /// the equations enlarge their errors on the rest of the way.
    reserve: f64,
    samples: usize,
    lost_bits: u32,
    /// Zeros of the denominators, if the source knows them.
    zeros: Option<BTreeMap<(Rational, Rational), usize>>,
    /// How many of them had a test of their own.
    tested: usize,
    /// Stored points at which the matrix has a pole.
    left_out: Vec<Rational>,
    /// Whether the matrix was asked for a pole at the start.
    start_tested: bool,
    carried: Carried,
}

/// Relative errors of the worst function and lane.
#[derive(Clone, Copy, Debug)]
struct Quality {
    /// Defects and last coefficients.
    own: f64,
    tail: f64,
    /// Whether the errors of the start values hide the own ones.
    hidden: bool,
    /// Largest part of the growth of errors that the points leave open.
    open: f64,
}

/// A zero of a denominator that is tested in a cell.
struct Near {
    zero: (Rational, Rational),
    /// Whether its conjugate is a zero too, which is tested with it.
    paired: bool,
    /// The point of the cell that is next to it.
    next: Rational,
    /// Its distance from the cell.
    away: Float,
    /// The points on both sides that are much farther from it than the cell.
    around: [Rational; 2],
    kind: Kind,
}

/// How a zero is tested.
enum Kind {
    /// The points around it are closer to each other than to it: the rest of the equations
    /// has this shape.
    Resolved(DefectShape),
    /// The points do not see what happens there, see [`Close`].
    Close(Influence),
}

impl Near {
    /// Whether a cell so much shorter ends far enough from the zero.
    fn leaves(&self, width: &Float, shorter: u32) -> bool {
        self.away > Float::with_val(PLACE_BITS, width / shorter)
    }

    /// Whether both lie between the same points.
    fn meets(&self, other: &Self) -> bool {
        self.around[0] < other.around[1] && other.around[0] < self.around[1]
    }
}

/// What the samples next to a zero show of all solutions in one lane.
enum Seen {
    /// The points lose nothing there. The highest power of the small denominator in a
    /// solution, and how much every function can change.
    Harmless { power: usize, changes: Vec<f64> },
    /// The matrix has a pole there that counts. Whether shorter cells can show that it does
    /// not, and whether it is a simple one.
    Pole {
        strength: Strength,
        sharp: bool,
        simple: bool,
    },
}

/// The samples next to a zero that the points of a cell do not resolve.
struct Look {
    close: Close,
    fit: Fit,
    samples: Vec<Sample>,
    /// By lane.
    seen: Vec<Seen>,
    /// By lane and block, see [`Solved::regular`].
    powers: Vec<Vec<usize>>,
}

/// The same while the samples get better.
struct View {
    close: Close,
    /// See [`Run::close`].
    length: u32,
    bits: u32,
    /// Those asked for beyond the usual ones.
    more: u32,
    fit: Fit,
    samples: Vec<Sample>,
    /// By lane.
    lanes: Vec<Verdict>,
}

struct Verdict {
    solutions: Solutions,
    powers: Vec<usize>,
    /// Whether the samples explain what the check has shown, and whether that is small next to
    /// every entry.
    rounded: bool,
    simple: bool,
}

/// What one function gains on the way past a zero that a singular point there would explain:
/// for the solution, with the errors that explain it instead (0: the own ones, 1: with the
/// inherited ones, 2: none), and for every probe.
struct Gain {
    solution: (Change, usize),
    probes: Vec<Change>,
}

/// What a singular point of this shape adds to the solution. `parts` are the rests of the
/// equations at its places.
fn jump(shape: &DefectShape, parts: &[(f64, f64)]) -> Change {
    let modulus = |part: &(f64, f64)| part.0.hypot(part.1);
    // Twice, for what is not constant next to the pole.
    let size = 2.0 * shape.integral(parts);
    let direction = parts.iter().find(|part| modulus(part) > 0.0);
    let jump = direction.map_or((0.0, 0.0), |part| {
        let factor = -size / modulus(part);
        (times(factor, part.0), times(factor, part.1))
    });
    (jump, size)
}

/// A change of a function and a modulus with a reserve.
type Change = ((f64, f64), f64);

/// What the two sides of the equations leave at a place, `dy/dx - A y`.
struct Rest {
    /// By function, of the solution.
    solution: Vec<Complex>,
    /// What the errors of the solution can leave there: the own ones, and together with
    /// the inherited ones.
    noise: [Vec<Float>; 2],
    /// These errors themselves.
    errors: [Vec<f64>; 2],
    /// Of the probes, over `2^exponent`.
    probes: Probes,
    exponent: i32,
}

/// The test of one zero next to a cell.
struct Test<'a> {
    near: &'a Near,
    look: Option<&'a Look>,
    samples: &'a [Sample],
    /// Number of the first of its places in the cell.
    first: usize,
    /// Weights of the nodes at every place, for values and derivatives.
    rows: Vec<(Vec<Float>, Vec<Float>)>,
    /// Which nodes lie behind the zero, and [`Grid::step`] there.
    after: Vec<bool>,
    step: Vec<f64>,
}

/// Why a zero of a denominator stops the transport.
struct Obstacle<'a> {
    near: &'a Near,
    why: Why,
    /// Whether shorter cells can help.
    divide: bool,
}

enum Why {
    /// This function has a singular point there.
    Singular(usize),
    /// The errors of this function are known to first order only, which is not enough.
    Strong(usize),
    /// The matrix has a pole of higher order, or another zero is too close.
    NotSimple,
    /// Another zero lies between the same points.
    Together,
    /// The errors grow too much from the start of the cell on.
    Start,
}

impl std::fmt::Display for Why {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Singular(c) => write!(
                f,
                "is a singular point of the solution of function {c} that is not among the walls"
            ),
            Self::Strong(c) => write!(
                f,
                "is so strong that the errors of function {c} behind it are not known: its change by the errors changes the functions at this zero once more; choose another way, or functions for which the matrix has no pole there"
            ),
            Self::NotSimple => f.write_str(
                "is not a simple pole of the matrix, or another zero is too close to it, so that the errors behind it are not known; choose another way, or functions for which the matrix has simple poles",
            ),
            Self::Together => f.write_str(
                "can change the solution, and another zero lies next to it, so that the errors behind them are not known; choose another way",
            ),
            Self::Start => f.write_str(
                "is so close to the start of a cell that the errors there grow by more than binary64 numbers can show; choose another way, or functions for which the matrix has no pole there",
            ),
        }
    }
}

/// What the zeros of denominators add to the errors of one lane in one cell.
struct Jumps {
    /// By function: the inherited errors, and the own ones.
    sizes: [Vec<f64>; 2],
    /// The same for the probes, by place.
    list: Vec<Jump>,
    /// Whether a zero among them is not resolved.
    close: bool,
}

/// A sample and the point at which it was taken.
struct Sample {
    x: Rational,
    values: SampleValues,
    lost_bits: u32,
}

struct Solved {
    cell: SolvedCell,
    /// The points of the check, and the samples at the nodes after the start and there.
    after: Vec<Rational>,
    samples: Vec<SampleValues>,
    /// Largest relative error, 0 if that of the earlier cells hides its own.
    own: f64,
    /// Digits per point.
    rate: f64,
    /// The reserve of points that it needed.
    reserve: f64,
    /// Zeros of denominators next to which all solutions of a lane are regular, with the
    /// highest power of the distance in a solution of every block by itself.
    regular: Vec<(usize, (Rational, Rational), Vec<usize>)>,
    /// Whether the points ran out while the errors still fell.
    short: bool,
}

enum Outcome {
    Solved(Box<Solved>),
    Split,
}

/// Sizes on which the errors of a lane are judged.
fn judged(scales: &[f64], resolution: f64) -> Vec<f64> {
    let largest = scales.iter().copied().fold(0.0, f64::max);
    scales.iter().map(|s| s.max(largest * resolution)).collect()
}

/// Product in which an exact zero wins over an infinite factor.
fn times(factor: f64, x: f64) -> f64 {
    if x == 0.0 { 0.0 } else { factor * x }
}

/// Distance of a point of the line from a complex number, with its own exponent.
fn distance(x: &Rational, zero: &(Rational, Rational)) -> Float {
    let real = Float::with_val(64, Rational::from(x - &zero.0));
    real.hypot(&Float::with_val(64, &zero.1))
}

/// Relative error of the entries of samples taken with `bits` bits.
fn relative(samples: &[Sample], bits: u32) -> Float {
    let lost = samples.iter().map(|sample| sample.lost_bits).max();
    Float::with_val(PLACE_BITS, 1) << (8 + lost.unwrap_or(0).min(4096) as i32 - bits as i32)
}

/// Refuse functions whose errors have no binary64 number. `exponents` are those
/// of the largest value of every function.
fn representable(exponents: &[Option<i32>], options: &CollocationOptions) -> Result<()> {
    const LEAST: i32 = -1020;
    let Some(top) = exponents.iter().copied().flatten().max() else {
        return Ok(());
    };
    let digits = (f64::from(options.digits) * std::f64::consts::LOG2_10).ceil() as i32;
    for (component, exponent) in exponents.iter().enumerate() {
        let Some(exponent) = *exponent else { continue };
        // Below the resolution next to the largest function only the value counts.
        let error = if exponent < top - options.bits() as i32 {
            exponent
        } else {
            exponent - digits
        };
        if error < LEAST || exponent > 1000 {
            return Err(Error::Unsupported(format!(
                "function {component} has the size 2^{exponent}, for which binary64 numbers cannot hold the errors: multiply it by a power of two in the equations and the start values"
            )));
        }
    }
    Ok(())
}

/// The refusal of a supplier that did not take the samples it was asked for.
fn count_of_reports(count: usize, asked: usize) -> Error {
    Error::InvalidInput(format!(
        "the supplier reports {count} samples instead of {asked}"
    ))
}

/// The least errors of every function at the nodes `after` a place, as in
/// [`largest_errors`].
fn least_errors(solution: &Solution, after: &[bool]) -> [Vec<f64>; 2] {
    let least = |errors: &[f64]| {
        let least = |errors: &[f64]| {
            let errors = errors.iter().zip(after).filter(|(_, after)| **after);
            errors
                .map(|(error, _)| *error)
                .fold(f64::INFINITY, f64::min)
        };
        errors.chunks(after.len()).map(least).collect::<Vec<_>>()
    };
    let own = least(&solution.defect).into_iter().zip(&solution.tail);
    [
        least(&solution.inherited),
        own.map(|(defect, tail)| defect + tail).collect(),
    ]
}

/// The largest errors of every function in a cell: those from the boundary, and all others.
fn largest_errors(solution: &Solution) -> [Vec<f64>; 2] {
    let n = solution.defect.len() / solution.tail.len();
    let largest = |errors: &[f64]| {
        let worst = |errors: &[f64]| errors.iter().copied().fold(0.0, worse);
        errors.chunks(n).map(worst).collect::<Vec<_>>()
    };
    let own = largest(&solution.defect).into_iter().zip(&solution.tail);
    [
        largest(&solution.inherited),
        own.map(|(defect, tail)| defect + tail).collect(),
    ]
}

impl Run<'_> {
    fn resolution(&self) -> f64 {
        super::arithmetic::scaled(1.0, -(self.bits as i32))
    }

    /// Refuse a pole of the matrix at the start of the way: start values cannot
    /// tell the solutions there apart. Costs a sample unless the source knows
    /// that there is none. Stored points without the start leave it open.
    fn regular_start(&mut self) -> Result<()> {
        let start = Rational::new();
        if let Some(points) = self.connection.points()
            && !points.contains(&start)
        {
            self.start_tested = false;
            return Ok(());
        }
        if let Some(zeros) = &self.zeros
            && zeros.keys().all(|zero| distance(&start, zero) > AT_A_POLE)
        {
            return Ok(());
        }
        let refused = || {
            Err(Error::Unsupported(
                "the matrix has a pole, a zero of a denominator, at the start of the way, x = 0: the start values do not determine the solution".into(),
            ))
        };
        if self.zeros.is_some() {
            return refused();
        }
        let entries = self.connection.pattern().entries().len();
        let lanes = self.plan.lanes.values.len();
        let mut values = [SampleValues::new(entries, lanes, self.bits)?];
        let reports = self.connection.sample_many(
            std::slice::from_ref(&start),
            self.bits,
            1,
            self.context,
            &mut values,
        )?;
        let [report] = reports[..] else {
            return Err(count_of_reports(reports.len(), 1));
        };
        if report.pole {
            return refused();
        }
        // The values are not used, but a sample that nobody took shows no pole.
        values[0]
            .check(entries, lanes, self.bits)
            .map_err(|error| super::at_point(error, &start))
    }

    /// Samples at `points`, or next to those at which the matrix has a pole.
    /// With `apart` also those next to a known zero of a denominator, where the
    /// matrix is so large that nothing is left of the estimates in binary64.
    /// The places of poles come back if the points are stored, where nothing can be
    /// taken next to them.
    fn samples(
        &self,
        cell: &Cell,
        points: &[Rational],
        apart: bool,
        bits: u32,
    ) -> Result<(Vec<Sample>, Vec<Rational>)> {
        let entries = self.connection.pattern().entries().len();
        let lanes = self.plan.lanes.values.len();
        let middle = Rational::from(&cell.from + &cell.to) / 2u32;
        // Small next to the distances of the points.
        let mut step = Rational::from(&cell.to - &cell.from) >> 14u32;
        if !apart {
            let mut sorted = points.iter().collect::<Vec<_>>();
            sorted.sort_unstable();
            let distances = sorted
                .windows(2)
                .map(|pair| Rational::from(pair[1] - pair[0]));
            step = distances.fold(
                step,
                |step, x| if x > 0 { step.min(x >> 6u32) } else { step },
            );
        }
        let mut places = points.to_vec();
        let mut samples = points.iter().map(|_| None).collect::<Vec<_>>();
        let mut missing = (0..points.len()).collect::<Vec<_>>();
        for _ in 0..8 {
            self.context.cancellation.check()?;
            let asked = missing
                .iter()
                .map(|&index| places[index].clone())
                .collect::<Vec<_>>();
            let mut values = asked
                .iter()
                .map(|_| SampleValues::new(entries, lanes, bits))
                .collect::<Result<Vec<_>>>()?;
            let reports = self.connection.sample_many(
                &asked,
                bits,
                self.plan.options.threads,
                self.context,
                &mut values,
            )?;
            if reports.len() != asked.len() {
                return Err(count_of_reports(reports.len(), asked.len()));
            }
            let mut poles = Vec::new();
            let width = Rational::from(&cell.to - &cell.from);
            let limit = Float::with_val(64, &width) * AT_A_POLE;
            let on_zero = |x: &Rational| {
                apart
                    && self
                        .zeros
                        .iter()
                        .flat_map(BTreeMap::keys)
                        .any(|zero| distance(x, zero) <= limit)
            };
            for ((index, values), mut report) in missing.into_iter().zip(values).zip(reports) {
                report.pole |= on_zero(&places[index]);
                if report.pole && points[index] == 1 {
                    return Err(Error::Unsupported(
                        "the matrix has a pole, a zero of a denominator, at the end of the way, x = 1: the solution can be singular there".into(),
                    ));
                }
                if report.pole {
                    poles.push(index);
                } else {
                    values
                        .check(entries, lanes, bits)
                        .map_err(|error| super::at_point(error, &places[index]))?;
                    let words = self.words.max(words_for(bits).unwrap_or(0));
                    samples[index] = Some(Sample {
                        x: places[index].clone(),
                        values: values.resized(words),
                        lost_bits: report.lost_bits,
                    });
                }
            }
            missing = poles;
            if missing.is_empty() {
                break;
            }
            if self.connection.points().is_some() {
                let poles = missing.iter().map(|&index| points[index].clone()).collect();
                return Ok((samples.into_iter().flatten().collect(), poles));
            }
            for &index in &missing {
                if points[index] > middle {
                    places[index] -= &step;
                } else {
                    places[index] += &step;
                }
            }
            step *= Rational::from((9, 8));
        }
        if let Some(&index) = missing.first() {
            return Err(Error::Numerical(format!(
                "the supplier reports a pole at x = {} and at every place tried next to it",
                places[index].to_f64()
            )));
        }
        Ok((samples.into_iter().flatten().collect(), Vec::new()))
    }

    fn quality(&self, solutions: &[Solution], scales: &[Vec<f64>]) -> Quality {
        let mut quality = Quality {
            own: 0.0,
            tail: 0.0,
            hidden: true,
            open: 0.0,
        };
        for (solution, scales) in solutions.iter().zip(scales) {
            let open = solution.open.iter().map(|open| open.largest);
            quality.open = open.fold(quality.open, worse);
            let n = solution.defect.len() / solution.tail.len();
            let sizes = solution.scale.iter().zip(scales).map(|(a, b)| a.max(*b));
            let sizes = judged(&sizes.collect::<Vec<_>>(), self.resolution());
            for (c, &size) in sizes.iter().enumerate() {
                let largest =
                    |errors: &[f64]| errors[c * n..(c + 1) * n].iter().copied().fold(0.0, worse);
                let own = ratio(largest(&solution.defect) + solution.tail[c], size);
                quality.own = worse(quality.own, own);
                quality.tail = worse(quality.tail, ratio(solution.tail[c], size));
                quality.hidden &= own <= 0.1 * ratio(largest(&solution.inherited), size);
            }
        }
        quality
    }

    /// Whether the errors of a cell are small next to the solution, block by block.
    /// `sizes` are the largest values so far, or what the functions of earlier
    /// blocks can change if this is more: a function whose terms cancel is no larger
    /// than its errors, and they are known all the same.
    fn estimates_hold(&self, cell: &SolvedCell, sizes: &mut [Vec<f64>]) -> bool {
        let n = cell.nodes.len();
        let mut hold = true;
        for (solution, sizes) in cell.lanes.iter().zip(sizes) {
            for (c, size) in sizes.iter_mut().enumerate() {
                *size = size.max(solution.scale[c]).max(solution.driven[c]);
            }
            for block in &self.layout.blocks {
                let (mut error, mut size) = (0.0, 0.0_f64);
                for &c in &block.components {
                    let defect = &solution.defect[c * n..(c + 1) * n];
                    let own = defect.iter().copied().fold(0.0, worse) + solution.tail[c];
                    error = worse(error, own);
                    size = size.max(sizes[c]);
                }
                hold &= ratio(error, size) <= LARGEST_ERROR;
            }
        }
        hold
    }

    /// The largest relative error that a cell may add.
    fn target(&self) -> f64 {
        10_f64.powi(-(self.plan.options.digits as i32)) * 10_f64.powf(-self.reserve)
    }

    /// Solve one cell, with more points until the errors are below the target.
    fn cell(
        &mut self,
        number: usize,
        planned: &PlannedCell,
        start: &Start,
        scales: &[Vec<f64>],
        may_split: bool,
    ) -> Result<Outcome> {
        let options = &self.plan.options;
        let (cell, checks) = (&planned.cell, options.check_points);
        let all = options.max_points + checks;
        let mut points = cell_points(cell, self.connection, &self.left_out, all);
        let mut largest = points.len().saturating_sub(checks);
        if largest < 3 {
            return Err(Error::InvalidInput("too few points for a cell".into()));
        }
        if self.connection.points().is_some() && points[0] != cell.to {
            return Err(Error::InvalidInput(
                "the stored points do not reach the end of the way".into(),
            ));
        }
        let may_split = may_split && self.connection.points().is_none();
        let whole = 10_f64.powi(-(options.digits as i32));
        let target = self.target();
        let mut samples: Vec<SampleValues> = Vec::new();
        let more = (self.reserve / planned.rate).ceil() as usize;
        let mut count = (planned.points + more).min(largest);
        // The error and the number of points when the polynomials had converged.
        let mut converged: Option<(f64, usize)> = None;
        // What was open of the growth of errors with fewer points.
        let mut before: Option<(f64, usize)> = None;
        loop {
            self.context.cancellation.check()?;
            let missing = samples.len()..count + checks;
            let (new, poles) = self.samples(cell, &points[missing.clone()], true, self.bits)?;
            if !poles.is_empty() {
                // The others are chosen anew, with the gap that these leave.
                self.left_out.extend(poles);
                self.samples -= samples.len();
                samples.clear();
                points = cell_points(cell, self.connection, &self.left_out, all);
                largest = points.len().saturating_sub(checks);
                if largest < 3 {
                    return Err(Error::InvalidInput(
                        "too few stored points without a pole".into(),
                    ));
                }
                count = count.min(largest);
                continue;
            }
            for (index, sample) in missing.zip(new) {
                points[index] = sample.x;
                samples.push(sample.values);
                self.lost_bits = self.lost_bits.max(sample.lost_bits);
                self.samples += 1;
            }
            let mut nodes = vec![cell.from.clone()];
            nodes.extend_from_slice(&points[..count]);
            let after = &points[count..samples.len()];
            let none = vec![Vec::new(); start.len()];
            let solutions = self.solve(number, cell, &nodes, after, &samples, start, &none)?;
            let quality = self.quality(&solutions, scales);
            let rate = (-quality.tail.log10() / count as f64).clamp(0.0, 9.9);
            let reserve = planned.rate * count as f64 + (2.0 * quality.own).log10();
            let solved = |solutions, own, short| {
                Ok(Outcome::Solved(Box::new(Solved {
                    cell: SolvedCell {
                        cell: cell.clone(),
                        nodes,
                        words: self.words,
                        lanes: solutions,
                        jumps: Vec::new(),
                    },
                    after: points[count..samples.len()].to_vec(),
                    samples: std::mem::take(&mut samples),
                    own,
                    rate,
                    reserve,
                    short,
                    regular: Vec::new(),
                })))
            };
            // Without this the coefficients tell nothing about the rest, and neither
            // do the other numbers: the solution can be another function.
            let known = quality.open <= LARGEST_OPEN;
            let falls = quality.tail <= LEAST_FALL && known;
            if falls && (quality.own <= 0.5 * target || quality.hidden) {
                return solved(solutions, quality.own, false);
            }
            // Rounding, sample errors and errors of earlier cells are noise: against
            // them neither more points nor shorter cells help. It is left if the
            // polynomials have converged and the errors have fallen, since the
            // last coefficients reached the target, by less than half of what the
            // points promise. Below one digit chance decides, not the points.
            if falls && quality.tail <= whole {
                let (own, points) = *converged.get_or_insert((quality.own, count));
                let promised = 0.5 * rate * (count - points) as f64;
                if promised >= 1.0 && quality.own > own * 10_f64.powf(-promised) {
                    return solved(solutions, 0.0, false);
                }
            }
            let missing = (quality.own / (0.3 * target)).log10().clamp(0.0, 1000.0);
            let extra = (missing / rate.max(0.1)).ceil() as usize + 1;
            let extra = if known { extra } else { extra.max(count / 3) };
            let hopeless = count >= 24 && count + extra > 2 * options.max_points;
            // Shorter cells are cheaper than points that will not be enough.
            let grows = !known
                && before
                    .replace((quality.open, count))
                    .is_some_and(|(open, points)| {
                        let fall = (open / quality.open).log10() / (count - points) as f64;
                        let more = (quality.open / LARGEST_OPEN).log10() / fall;
                        // Also if it is not a number.
                        !(fall > 0.0 && more <= (largest - count) as f64)
                    });
            let hopeless = hopeless || grows;
            if count == largest || (hopeless && may_split) {
                if may_split {
                    return Ok(Outcome::Split);
                }
                if falls && quality.tail <= whole {
                    return solved(solutions, 0.0, true);
                }
                let middle = Rational::from(&cell.from + &cell.to) / 2u32;
                let zeros = self.zeros.iter().flat_map(BTreeMap::keys);
                let nearest = zeros.min_by(|a, b| {
                    let [a, b] = [a, b].map(|zero| distance(&middle, zero));
                    a.total_cmp(&b)
                });
                let nearest = nearest.map_or(String::new(), |zero| {
                    format!(
                        "; the nearest zero of a denominator is x = {:.6e} + {:.1e} i",
                        zero.0.to_f64(),
                        zero.1.to_f64()
                    )
                });
                let lost = f64::from(self.lost_bits) * std::f64::consts::LOG10_2;
                let cause = if !known {
                    "solutions with other start values, which show how the errors grow, need more points or cells than the options allow, or a singular point".into()
                } else if lost >= 1.0 {
                    format!(
                        "the samples are worse than asked for by {lost:.0} digits, or a singular point"
                    )
                } else {
                    "the solution needs more points or cells than the options allow, or a singular point".into()
                };
                return Err(Error::Accuracy(format!(
                    "no convergence for x between {:.6e} and {:.6e} with {count} points ({rate:.2} digits per point), so that no error is known: {cause} of the solution that is not among the walls lies on or next to the way{nearest}",
                    cell.from.to_f64(),
                    cell.to.to_f64()
                )));
            }
            count = (count + extra.clamp(3, 40)).min(largest);
        }
    }

    /// Solve a cell again with at least 60 % more points, from the end of the cell before in this
    /// repeat. `points` are those that have `samples`, the first `count` of them those of the
    /// solution. The repeat ends if there are not so many points or they cannot be solved.
    fn again(
        &mut self,
        number: usize,
        cell: &Cell,
        (mut points, count): (Vec<Rational>, usize),
        mut samples: Vec<SampleValues>,
        start: &Start,
    ) -> Result<Repeat> {
        self.context.cancellation.check()?;
        let count = more_points(count);
        let all = count + self.plan.options.check_points;
        let more = cell_points(cell, self.connection, &self.left_out, all);
        points.extend(more.into_iter().skip(points.len()));
        if points.len() < all {
            return Ok(Repeat::Ended(ValueTest::TooFewPoints));
        }
        let missing = samples.len()..all;
        let (new, poles) = match self.samples(cell, &points[missing.clone()], true, self.bits) {
            Ok(samples) => samples,
            Err(error) => return Repeat::failed(error),
        };
        if let Some(pole) = poles.first() {
            return Repeat::failed(Error::Numerical(format!(
                "the matrix has a pole at the stored point x = {:.6}",
                pole.to_f64()
            )));
        }
        // The next cells of the transport itself do not depend on the repeat.
        let lost_bits = self.lost_bits;
        for (index, sample) in missing.zip(new) {
            points[index] = sample.x;
            samples.push(sample.values);
            self.lost_bits = self.lost_bits.max(sample.lost_bits);
            self.samples += 1;
        }
        let mut nodes = vec![cell.from.clone()];
        nodes.extend_from_slice(&points[..count]);
        let none = vec![Vec::new(); start.len()];
        let solutions = self.solve(
            number,
            cell,
            &nodes,
            &points[count..all],
            &samples,
            start,
            &none,
        );
        self.lost_bits = lost_bits;
        let lanes = match solutions {
            Ok(lanes) => lanes,
            Err(error) => return Repeat::failed(error),
        };
        let mut solved = SolvedCell {
            cell: cell.clone(),
            nodes,
            words: self.words,
            lanes,
            jumps: Vec::new(),
        };
        Ok(Repeat::At(solved.end(number, self.carried)))
    }

    /// Look at every zero of a denominator that is closer to the cell than the points around
    /// it.
    ///
    /// Next to a pole at which all solutions are regular the matrix is large, but the points
    /// lose nothing, see [`super::regular`]. Any other zero can change the solution, and the
    /// errors with which it comes into the cell, by an integral that the points do not see. To
    /// first order it follows from what is left of the equations at a few places next to the
    /// zero, for the solution and for every probe, see [`Close`]. The part that the errors do
    /// not explain and that is not far below the target is refused, or the cell is divided
    /// (`true`) if that can still resolve the place; the others go into the errors.
    /// What is beyond first order is an estimate and has to be small next to the errors, else
    /// the same holds. One such zero is allowed in a cell, and no other one between the same
    /// two points.
    ///
    /// Farther zeros can limit the rate of the cell. The points resolve them, but the defect
    /// is largest next to them and not at the points of the check, so that the equations are
    /// tested there with the shape of [`defect_shape`].
    fn near_zeros(
        &mut self,
        number: usize,
        solved: &mut Solved,
        start: &Start,
        scales: &[Vec<f64>],
        may_split: bool,
    ) -> Result<bool> {
        let near = &self.near(&solved.cell.cell, &solved.cell.nodes, solved.rate)[..];
        if near.is_empty() {
            return Ok(false);
        }
        let SolvedCell {
            cell, nodes, lanes, ..
        } = &solved.cell;
        // Sizes of the functions, and with the errors, for what acts on both.
        let sizes = lanes.iter().zip(scales).map(|(solution, scales)| {
            let sizes = solution.scale.iter().zip(scales).map(|(a, b)| a.max(*b));
            judged(&sizes.collect::<Vec<_>>(), self.resolution())
        });
        let sizes = sizes.collect::<Vec<_>>();
        let with_errors = lanes.iter().zip(&sizes).map(|(solution, sizes)| {
            let [inherited, own] = largest_errors(solution);
            let errors = inherited.iter().zip(&own).map(|(a, b)| a + b);
            let sizes = sizes
                .iter()
                .zip(errors)
                .map(|(size, error)| size.max(error));
            sizes.collect::<Vec<_>>()
        });
        let looks = self.looks(cell, near, &with_errors.collect::<Vec<_>>())?;
        let shapes = near.iter().filter_map(|near| match &near.kind {
            Kind::Resolved(shape) => Some(&shape.places),
            Kind::Close(_) => None,
        });
        let places = shapes.flatten().cloned().collect::<Vec<_>>();
        let (samples, _) = self.samples(cell, &places, false, self.bits)?;
        self.samples += samples.len();
        for sample in &samples {
            self.lost_bits = self.lost_bits.max(sample.lost_bits);
        }
        let grid = Grid::new(cell, nodes, self.words);
        let width = Rational::from(&cell.to - &cell.from);
        let (mut looks, mut samples) = (looks.iter(), &samples[..]);
        let mut first = 0;
        let tests = near.iter().map(|near| {
            let (look, samples) = match &near.kind {
                Kind::Resolved(shape) => {
                    let (own, others) = samples.split_at(shape.places.len());
                    samples = others;
                    (None, own)
                }
                Kind::Close(_) => {
                    let look = looks.next().expect("one for every such zero");
                    (Some(look), &look.samples[..])
                }
            };
            let harmless = |look: &Look| {
                let mut lanes = look.seen.iter();
                lanes.all(|seen| matches!(seen, Seen::Harmless { .. }))
            };
            let rows = samples.iter().filter(|_| !look.is_some_and(harmless));
            let rows = rows.map(|sample| grid.between(cell, &sample.x)).collect();
            let after = nodes.iter().map(|x| *x > near.next || *x == cell.to);
            first += samples.len();
            Test {
                near,
                look,
                samples,
                first: first - samples.len(),
                rows,
                after: after.collect(),
                step: grid.step(cell, &near.next),
            }
        });
        let tests = tests.collect::<Vec<_>>();
        for (test, look) in tests.iter().filter_map(|test| Some((test, test.look?))) {
            for (lane, seen) in look.seen.iter().enumerate() {
                if let Seen::Harmless { power: 1.., .. } = seen {
                    let degree = if test.near.paired { 2 } else { 1 };
                    let powers = look.powers[lane].iter().map(|power| degree * power);
                    let zero = test.near.zero.clone();
                    solved.regular.push((lane, zero, powers.collect()));
                }
            }
        }
        let mut all = Vec::with_capacity(lanes.len());
        for (lane, solution) in lanes.iter().enumerate() {
            let jumps = self.jumps((number, lane), cell, nodes, &tests, solution, &sizes[lane]);
            match jumps {
                Ok(jumps) => all.push(jumps),
                Err(obstacle) if may_split && obstacle.divide => return Ok(true),
                Err(Obstacle { near, why, .. }) => {
                    return Err(Error::Unsupported(format!(
                        "a zero of a denominator of the matrix at x = {:.6e}, at the distance {:.1e} from the way, {why}",
                        near.zero.0.to_f64(),
                        near.away.to_f64()
                    )));
                }
            }
        }
        // Behind a zero that the points do not resolve the errors go through the cell once
        // more with their jumps. So they do where the equations turn the reserve for the
        // others into more than a small change of an error; it can fall behind a jump, so the
        // smallest one there decides. A small change is added to the errors.
        let samples_at = &solved.samples[..nodes.len() - 1];
        let mut matters = all.iter().any(|jumps| jumps.close);
        let mut follows = Vec::new();
        for (lane, (solution, jumps)) in lanes.iter().zip(&all).enumerate() {
            if matters || jumps.list.is_empty() {
                follows.push(None);
                continue;
            }
            let reach = self.reach(samples_at, lane, &width);
            let after = |node: usize| jumps.list.iter().any(|jump| jump.after[node]);
            let after = (0..nodes.len()).map(after).collect::<Vec<_>>();
            let errors = least_errors(solution, &after);
            let driven = [0, 1].map(|kind| self.driven(&reach, &jumps.sizes[kind]));
            let mut pairs = driven.iter().flatten().zip(errors.iter().flatten());
            // Also if it is not a number.
            matters = pairs.any(|(driven, error)| !(*driven <= 0.1 * error));
            follows.push(Some((driven, after)));
        }
        if !matters {
            for (jumps, follow) in all.iter_mut().zip(follows) {
                if let Some((driven, after)) = follow {
                    self.follow(number, jumps, &driven, after);
                }
            }
        }
        let again = if matters {
            let lists = all.iter().map(|jumps| jumps.list.clone());
            let lists = lists.collect::<Vec<_>>();
            let (after, samples) = (&solved.after, &solved.samples);
            Some(self.solve(number, cell, nodes, after, samples, start, &lists)?)
        } else {
            None
        };
        let count = self.carried.count();
        let n = nodes.len();
        for (lane, (solution, jumps)) in solved.cell.lanes.iter_mut().zip(all).enumerate() {
            for (c, node) in (0..jumps.sizes[0].len()).flat_map(|c| (0..n).map(move |j| (c, j))) {
                let place = c * n + node;
                solution.inherited[place] += jumps.sizes[0][c];
                solution.defect[place] += jumps.sizes[1][c];
                if again.is_some() {
                    continue;
                }
                for (part, probes) in solution.probes.iter_mut().enumerate() {
                    for jump in &jumps.list {
                        let change = &jump.probes[part][c * count..][..count];
                        let probes = probes[place * count..][..count].iter_mut();
                        probes.zip(change).for_each(|(p, change)| *p += change);
                    }
                }
            }
            if let Some(again) = &again {
                let again = &again[lane];
                let larger = |old: &mut Vec<f64>, new: &[f64]| {
                    old.iter_mut()
                        .zip(new)
                        .for_each(|(a, b)| *a = worse(*a, *b));
                };
                larger(&mut solution.inherited, &again.inherited);
                larger(&mut solution.defect, &again.defect);
                solution.probes.clone_from(&again.probes);
            }
            solved.cell.jumps.push(jumps.list);
        }
        if solved.own > 0.0 {
            solved.own = solved.own.max(self.quality(&solved.cell.lanes, scales).own);
        }
        Ok(false)
    }

    /// What the samples next to the zeros that the points of a cell do not resolve show, for
    /// functions of these `sizes` by lane.
    ///
    /// If all solutions are regular at a zero up to a small number `left`, they can still
    /// change by more: the denominator is smaller there than at the points around it, and
    /// that of other such zeros between the same points can be so too. The samples get enough
    /// bits to bring `left` times all these ratios below a hundredth of the target of a cell,
    /// divided by the number of zeros. What follows from it can grow on the way to the end, so
    /// they get [`FURTHER`] bits more if they can.
    fn looks(&mut self, cell: &Cell, near: &[Near], sizes: &[Vec<f64>]) -> Result<Vec<Look>> {
        const ROUNDS: usize = 3;
        let zeros = self.zeros.as_ref().map_or(1, |zeros| zeros.len().max(1));
        let share = 0.01 * self.target() / zeros as f64;
        let near = near.iter().filter_map(|near| match &near.kind {
            Kind::Close(influence) => Some((near, influence)),
            Kind::Resolved(_) => None,
        });
        let near = near.collect::<Vec<_>>();
        let mut views = Vec::with_capacity(near.len());
        for &(near, influence) in &near {
            let close = self.close(cell, near, influence, 0);
            views.push(self.view(cell, close, 0, sizes)?);
        }
        // How much a function can change, relative to its size.
        let change = |views: &[View], index: usize, lane: usize| {
            let Solutions::Regular { left, .. } = &views[index].lanes[lane].solutions else {
                return None;
            };
            let depth =
                views
                    .iter()
                    .zip(&near)
                    .map(|(view, other)| match view.lanes[lane].solutions {
                        Solutions::Regular { power, .. } if other.0.meets(near[index].0) => {
                            power as f64 * view.close.depth()
                        }
                        _ => 0.0,
                    });
            Some(left.clone() << depth.sum::<f64>().ceil() as i32)
        };
        let wish = share * 0.5_f64.powi(FURTHER as i32);
        for round in 1..ROUNDS {
            let mut wanted = Vec::new();
            for (index, view) in views.iter().enumerate() {
                let (mut more, mut shorter) = (0, false);
                for (lane, seen) in view.lanes.iter().enumerate() {
                    match change(&views, index, lane) {
                        Some(change) if change <= wish => {}
                        Some(change) if seen.rounded => {
                            let missing = (change / wish).get_exp().unwrap_or(0);
                            more = more.max(missing.max(0) as u32 + 10);
                        }
                        Some(change) if change <= share => {}
                        // A real zero on the way has no length of its own.
                        Some(_) => shorter |= near[index].0.away.is_zero(),
                        // A pole, or a zero that these bits do not show to be none.
                        None if seen.rounded && seen.simple && round == 1 => {
                            more = more.max(2 * self.bits);
                        }
                        None => {}
                    }
                }
                if shorter || more > 0 && view.bits < MOST_BITS {
                    wanted.push((index, view.more + more, shorter));
                }
            }
            if wanted.is_empty() {
                break;
            }
            for (index, more, shorter) in wanted {
                let (near, influence) = near[index];
                let length = if shorter {
                    round as u32
                } else {
                    views[index].length
                };
                let close = self.close(cell, near, influence, length);
                views[index] = self.view(cell, close, more, sizes)?;
            }
        }
        let entries = self.connection.pattern().entries();
        let looks = views.iter().enumerate().map(|(index, view)| {
            let seen = sizes.iter().enumerate().map(|(lane, sizes)| {
                let change = change(&views, index, lane);
                if let Some(change) = change.as_ref().filter(|change| **change <= share)
                    && let Solutions::Regular { power, .. } = view.lanes[lane].solutions
                {
                    let change = change.to_f64();
                    return Seen::Harmless {
                        power,
                        changes: sizes.iter().map(|size| size * change).collect(),
                    };
                }
                let at = view.samples.iter().map(|sample| &sample.values);
                let relative = relative(&view.samples, view.bits).to_f64();
                let strength = view.close.strength(
                    &view.fit,
                    &at.collect::<Vec<_>>(),
                    entries.len(),
                    lane,
                    relative,
                );
                // A pole that is much too weak to matter.
                let mut changes = vec![0.0; sizes.len()];
                let terms = entries
                    .iter()
                    .zip(strength.first.iter().zip(&strength.rounding));
                for (&(row, column), (first, rounding)) in terms {
                    let size = sizes[column as usize];
                    add(&mut changes[row as usize], times(*first + rounding, size));
                }
                if changes
                    .iter()
                    .zip(sizes)
                    .all(|(change, size)| *change <= share * size)
                {
                    return Seen::Harmless { power: 0, changes };
                }
                Seen::Pole {
                    strength,
                    sharp: change.is_none(),
                    simple: view.lanes[lane].simple,
                }
            });
            seen.collect::<Vec<_>>()
        });
        let looks = looks.collect::<Vec<_>>();
        let looks = views.into_iter().zip(looks).map(|(view, seen)| Look {
            close: view.close,
            fit: view.fit,
            samples: view.samples,
            seen,
            powers: view.lanes.into_iter().map(|lane| lane.powers).collect(),
        });
        Ok(looks.collect())
    }

    /// The places next to a zero. `length` makes those next to a real zero on the way lie
    /// closer to it.
    fn close(&self, cell: &Cell, near: &Near, influence: &Influence, length: u32) -> (Close, u32) {
        let unit = if near.away.is_zero() {
            Rational::from(&near.around[1] - &near.around[0]) >> (12 * (length + 1))
        } else {
            near.away.to_rational().expect("a finite distance")
        };
        let place = Place {
            zero: &near.zero,
            paired: near.paired,
            zeros: self.zeros.as_ref().expect("the zero is one of them"),
            next: &near.next,
            ends: [&cell.from, &cell.to],
            around: near.around.each_ref(),
            influence,
        };
        (Close::new(&place, unit), length)
    }

    /// The samples at these places, with `more` bits than the first power of the denominator
    /// needs, and what they show.
    fn view(
        &mut self,
        cell: &Cell,
        (close, length): (Close, u32),
        more: u32,
        sizes: &[Vec<f64>],
    ) -> Result<View> {
        let bits = self.bits + 2 * close.depth().ceil() as u32 + 64 + FURTHER + more;
        let bits = bits.min(MOST_BITS);
        let (samples, _) = self.samples(cell, &close.places, false, bits)?;
        self.samples += samples.len();
        let lost = samples.iter().map(|sample| sample.lost_bits).max();
        self.lost_bits = self.lost_bits.max(lost.unwrap_or(0));
        let points = samples.iter().map(|sample| &sample.x).collect::<Vec<_>>();
        let fit = close.fit(&points, bits);
        let at = samples
            .iter()
            .map(|sample| &sample.values)
            .collect::<Vec<_>>();
        let entries = self.connection.pattern().entries();
        let relative = relative(&samples, bits);
        let lanes = sizes.iter().enumerate().map(|(lane, sizes)| {
            let exponent = |size: &f64| {
                if *size > 0.0 {
                    size.log2().round() as i32
                } else {
                    0
                }
            };
            let scale = sizes.iter().map(exponent).collect::<Vec<_>>();
            let expansion = close.expansion(&fit, &at, entries, lane, &scale, &relative);
            let solutions = expansion.solutions();
            let powers = self.layout.blocks.iter().map(|block| match solutions {
                Solutions::Regular { power: 1.., .. } => {
                    expansion.power_of(block.components.len(), &block.inside)
                }
                _ => 0,
            });
            Verdict {
                powers: powers.collect(),
                solutions,
                rounded: expansion.rounding >= expansion.misfit,
                simple: expansion.simple,
            }
        });
        let lanes = lanes.collect();
        Ok(View {
            close,
            length,
            bits,
            more,
            fit,
            samples,
            lanes,
        })
    }

    /// The largest moduli of the entries at the nodes times the width of the cell.
    fn reach(&self, samples: &[SampleValues], lane: usize, width: &Rational) -> Vec<f64> {
        let (width, entries) = (width.to_f64(), self.connection.pattern().entries().len());
        let largest = |entry: usize| {
            let moduli = samples.iter().map(|sample| sample.modulus(entry, lane));
            moduli.fold(0.0, worse) * width
        };
        (0..entries).map(largest).collect()
    }

    /// What `changes` of the functions can change in every function over the rest of the
    /// cell, to first order.
    fn driven(&self, reach: &[f64], changes: &[f64]) -> Vec<f64> {
        let mut driven = vec![0.0; changes.len()];
        let entries = self.connection.pattern().entries().iter();
        for (&(row, column), reach) in entries.zip(reach) {
            driven[row as usize] += times(*reach, changes[column as usize]);
        }
        driven
    }

    /// Add small changes that follow from `jumps` in every function to them.
    fn follow(&self, number: usize, jumps: &mut Jumps, driven: &[Vec<f64>; 2], after: Vec<bool>) {
        let mut probes = self.no_probes(driven[0].len());
        for (c, (inherited, own)) in driven[0].iter().zip(&driven[1]).enumerate() {
            add(&mut jumps.sizes[0][c], *inherited);
            add(&mut jumps.sizes[1][c], *own);
            self.own_probes(&mut probes, (number, usize::MAX), c, inherited + own);
        }
        jumps.list.push(Jump {
            after,
            // The errors do not go through this cell again.
            step: Vec::new(),
            probes,
        });
    }

    fn no_probes(&self, dimension: usize) -> Probes {
        [(); 2].map(|()| vec![0.0; dimension * self.carried.count()])
    }

    /// Add an error of the transport itself, with a direction of its own among the functions.
    /// `place` is the number of the cell and that of the zero.
    fn own_probes(&self, probes: &mut Probes, place: (usize, usize), c: usize, error: f64) {
        let first = c * self.carried.count() + self.carried.boundary;
        for (probe, value) in probes[0][first..][..PROBES].iter_mut().enumerate() {
            *value += error * weight(Origin::Zero, place.0, place.1, 1 + c, PROBES + probe);
        }
    }

    /// Both sides of the equations of one lane at a place, for the solution and for its
    /// probes. `number` is that of the cell, `rows` are the weights of the nodes for the
    /// values and the derivatives.
    fn rest(
        &self,
        (number, place): (usize, usize),
        sample: &Sample,
        rows: &(Vec<Float>, Vec<Float>),
        lane: usize,
        solution: &Solution,
    ) -> Rest {
        let (weights, slopes) = rows;
        let (dimension, n) = (solution.tail.len(), weights.len());
        let relative = super::arithmetic::scaled(
            1.0,
            8 + sample.lost_bits.min(4096) as i32 - self.bits as i32,
        );
        let along = |row: &[Float], c: usize| {
            let mut sum = Complex::new(64 * self.words as u32);
            for (j, weight) in row.iter().enumerate() {
                sum += solution.values.get(c * n + j) * weight;
            }
            sum
        };
        let values = (0..dimension).map(|c| along(weights, c));
        let values = values.collect::<Vec<_>>();
        let mut rest = (0..dimension).map(|c| along(slopes, c)).collect::<Vec<_>>();
        // The probes at this place, `[component * count + probe]`, and their derivatives.
        let count = self.carried.count();
        let [weights, slopes] = [weights, slopes].map(|row| {
            let row = row.iter().map(Float::to_f64);
            row.collect::<Vec<_>>()
        });
        let probes = |row: &[f64], part: usize| {
            let mut sums = vec![0.0; dimension * count];
            for (index, errors) in solution.probes[part].chunks(count).enumerate() {
                let (c, weight) = (index / n, row[index % n]);
                let sums = sums[c * count..][..count].iter_mut();
                sums.zip(errors)
                    .for_each(|(sum, error)| *sum += weight * error);
            }
            sums
        };
        let mut at_place = [0, 1].map(|part| probes(&weights, part));
        // Between the nodes the polynomials have errors that no probe has at a node.
        for (c, value) in values.iter().enumerate() {
            let between = solution.tail[c] + relative * super::modulus(value);
            let probes = &mut at_place[0][c * count + self.carried.boundary..][..PROBES];
            for (probe, sum) in probes.iter_mut().enumerate() {
                *sum += between * weight(Origin::Tail, number, c, 1 + place, PROBES + probe);
            }
        }
        // The entries can be far outside of the range of binary64.
        let entries = self.connection.pattern().entries();
        let values_at = |entry: usize| sample.values.get(entry, lane);
        let exponent = (0..entries.len())
            .filter_map(|entry| {
                let a = values_at(entry);
                a.real().get_exp().max(a.imag().get_exp())
            })
            .fold(0, i32::max);
        let mut probe_rests = [0, 1].map(|part| {
            let slopes = probes(&slopes, part).into_iter();
            slopes
                .map(|slope| super::arithmetic::scaled(slope, -exponent))
                .collect::<Vec<_>>()
        });
        let [inherited, own] = largest_errors(solution);
        let mut noise = [(); 2].map(|()| vec![Float::new(PLACE_BITS); dimension]);
        for (entry, &(row, column)) in entries.iter().enumerate() {
            let (row, column) = (row as usize, column as usize);
            let a = values_at(entry);
            let size = Float::with_val(PLACE_BITS, a.abs_ref());
            let own = own[column] + relative * super::modulus(&values[column]);
            for (noise, error) in noise.iter_mut().zip([own, own + inherited[column]]) {
                noise[row] += Float::with_val(PLACE_BITS, &size * error);
            }
            let short = |part: &Float| Float::with_val(PLACE_BITS, part >> exponent).to_f64();
            let (x, y) = (short(a.real()), short(a.imag()));
            for probe in 0..count {
                let (from, to) = (column * count + probe, row * count + probe);
                let (u, v) = (at_place[0][from], at_place[1][from]);
                probe_rests[0][to] -= x * u - y * v;
                probe_rests[1][to] -= x * v + y * u;
            }
            rest[row] -= a * &values[column];
        }
        Rest {
            solution: rest,
            noise,
            errors: [
                own.clone(),
                own.iter().zip(&inherited).map(|(a, b)| a + b).collect(),
            ],
            probes: probe_rests,
            exponent,
        }
    }

    /// What the zeros next to a cell add to the errors of one lane, or one that nothing
    /// explains or of which only the first order is known.
    fn jumps<'a>(
        &self,
        (number, lane): (usize, usize),
        cell: &Cell,
        nodes: &[Rational],
        tests: &[Test<'a>],
        solution: &Solution,
        sizes: &[f64],
    ) -> std::result::Result<Jumps, Obstacle<'a>> {
        // How much shorter cells can become to leave a zero behind.
        const SHORTER: u32 = 1 << 12;
        let (carried, count) = (self.carried, self.carried.count());
        let whole = 10_f64.powi(-(self.plan.options.digits as i32));
        let width = Float::with_val(PLACE_BITS, Rational::from(&cell.to - &cell.from));
        let dimension = sizes.len();
        let mut jumps = Jumps {
            sizes: [(); 2].map(|()| vec![0.0; dimension]),
            list: Vec::new(),
            close: false,
        };
        let mut unexplained = vec![0.0; dimension];
        let mut pole: Option<&Near> = None;
        for (place, test) in tests.iter().enumerate() {
            let near = test.near;
            let seen = test.look.map(|look| (look, &look.seen[lane]));
            let strength = match seen {
                Some((_, Seen::Harmless { power, changes })) => {
                    if self.lost_from_start(cell, near, *power, 1) {
                        return Err(Obstacle {
                            near,
                            why: Why::Start,
                            divide: !self.lost_from_start(cell, near, *power, SHORTER),
                        });
                    }
                    // However small it is here, the equations can make it larger later.
                    let mut probes = self.no_probes(dimension);
                    for (c, change) in changes.iter().enumerate() {
                        add(&mut jumps.sizes[1][c], *change);
                        self.own_probes(&mut probes, (number, place), c, *change);
                    }
                    if changes.iter().any(|change| *change != 0.0) {
                        jumps.list.push(Jump {
                            after: test.after.clone(),
                            step: test.step.clone(),
                            probes,
                        });
                    }
                    continue;
                }
                Some((
                    look,
                    Seen::Pole {
                        strength,
                        sharp,
                        simple,
                    },
                )) => {
                    let on_way = near.away.is_zero();
                    let divide = near.leaves(&width, SHORTER);
                    if !simple {
                        let why = Why::NotSimple;
                        return Err(Obstacle { near, why, divide });
                    }
                    if on_way {
                        let strongest = (0..strength.first.len())
                            .max_by(|&a, &b| strength.first[a].total_cmp(&strength.first[b]));
                        let row = strongest.map_or(0, |e| self.connection.pattern().entries()[e].0);
                        return Err(Obstacle {
                            near,
                            why: Why::Singular(row as usize),
                            divide: !sharp,
                        });
                    }
                    let others = tests.iter().filter(|other| other.look.is_some());
                    let mut others = others.map(|other| other.near);
                    let beside =
                        others.find(|other| !std::ptr::eq(*other, near) && other.meets(near));
                    if let Some(other) = beside.or(pole) {
                        let apart = Rational::from(&near.next - &other.next).abs();
                        let apart = apart > Rational::from(&cell.to - &cell.from) / SHORTER;
                        return Err(Obstacle {
                            near,
                            why: Why::Together,
                            divide: apart || divide || other.leaves(&width, SHORTER),
                        });
                    }
                    pole = Some(near);
                    Some((look, strength))
                }
                None => None,
            };
            let rests = test.samples.iter().zip(&test.rows).enumerate();
            let rests = rests.map(|(index, (sample, rows))| {
                self.rest((number, test.first + index), sample, rows, lane, solution)
            });
            let rests = rests.collect::<Vec<_>>();
            let (gains, beyond) = match (strength, &near.kind) {
                (Some((look, strength)), _) => self.at_pole(look, strength, &rests, solution),
                (None, Kind::Resolved(shape)) => {
                    let gains = (0..dimension).map(|c| self.resolved(test, shape, &rests, c));
                    (gains.collect(), vec![0.0; dimension])
                }
                (None, Kind::Close(_)) => unreachable!("a look for every such zero"),
            };
            let mut probes = self.no_probes(dimension);
            let mut first = vec![0.0; dimension];
            for (c, gain) in gains.iter().enumerate() {
                let ((change, size), needed) = gain.solution;
                if needed == 2 {
                    add(&mut unexplained[c], size);
                    if strength.is_some() && ratio(unexplained[c], sizes[c]) > 0.1 * whole {
                        return Err(Obstacle {
                            near,
                            why: Why::Singular(c),
                            divide: near.leaves(&width, 256),
                        });
                    }
                }
                // What only the inherited errors explain is one of them.
                let kind = usize::from(needed != 1);
                add(&mut jumps.sizes[kind][c], size);
                add(&mut first[c], size);
                // A factor for the whole jump keeps its direction among the functions, on
                // which it depends how much the equations enlarge it.
                let factor = |probe: usize| match (kind, carried.sum) {
                    (0, true) => f64::from(u8::from(probe + 1 == carried.boundary)),
                    (0, false) if probe < carried.boundary => {
                        weight(Origin::Zero, number, place, 0, probe)
                    }
                    (1, _) if probe >= carried.boundary => {
                        let probe = probe - carried.boundary + PROBES;
                        weight(Origin::Zero, number, place, 0, probe)
                    }
                    _ => 0.0,
                };
                for probe in 0..count {
                    let own = gain.probes.get(probe).map_or((0.0, 0.0), |change| change.0);
                    let factor = factor(probe);
                    probes[0][c * count + probe] = times(factor, change.0) + own.0;
                    probes[1][c * count + probe] = times(factor, change.1) + own.1;
                }
                let of_probes = carried.errors(gain.probes.iter().map(|change| change.1));
                for (total, size) in jumps.sizes.iter_mut().zip(of_probes) {
                    add(&mut total[c], size);
                    add(&mut first[c], size);
                }
            }
            if strength.is_some() {
                // The errors at the next point behind the zero.
                let node = nodes.iter().position(|x| *x == near.around[1]);
                let (node, n) = (node.unwrap_or(0), nodes.len());
                let known = |c: usize| {
                    let place = c * n + node;
                    solution.inherited[place] + solution.defect[place] + solution.tail[c]
                };
                let too_large = |c: &usize| {
                    let allowed = 0.1 * (known(*c) + first[*c]).max(whole * sizes[*c]);
                    // Also if it is not a number.
                    !(beyond[*c] <= allowed)
                };
                if let Some(function) = (0..dimension).find(too_large) {
                    return Err(Obstacle {
                        near,
                        why: Why::Strong(function),
                        divide: near.leaves(&width, SHORTER),
                    });
                }
                for (c, change) in beyond.into_iter().enumerate() {
                    add(&mut jumps.sizes[1][c], change);
                    self.own_probes(&mut probes, (number, place), c, change);
                }
            }
            if probes.iter().flatten().any(|change| *change != 0.0) {
                jumps.close |= strength.is_some();
                jumps.list.push(Jump {
                    after: test.after.clone(),
                    step: test.step.clone(),
                    probes,
                });
            }
        }
        Ok(jumps)
    }

    /// Whether errors at the start of a cell `shorter` times shorter grow by more than the
    /// probes show on the way to the next points, if solutions have this power of the
    /// denominator.
    fn lost_from_start(&self, cell: &Cell, near: &Near, power: usize, shorter: u32) -> bool {
        let gap = Rational::from(&near.around[1] - &near.around[0]);
        if power == 0 || Rational::from(&near.next - &cell.from) >= gap {
            return false;
        }
        let from_start = distance(&cell.from, &near.zero);
        let more = Rational::from(&near.around[1] - &cell.from) / shorter;
        let behind = distance(&Rational::from(&cell.from + more), &near.zero);
        let power = if near.paired { 2 * power } else { power };
        // Also if the zero is the start.
        !(behind.ln() - from_start.ln() <= LARGEST_GROWTH.ln() / power as f64)
    }

    /// What a pole that the points do not resolve adds to every function, and an estimate of
    /// what is beyond first order in the same errors.
    fn at_pole(
        &self,
        look: &Look,
        strength: &Strength,
        rests: &[Rest],
        solution: &Solution,
    ) -> (Vec<Gain>, Vec<f64>) {
        let (close, fit) = (&look.close, &look.fit);
        let count = self.carried.count();
        let entries = self.connection.pattern().entries();
        let dimension = solution.scale.len();
        // What errors of this size leave there.
        let mut noise = rests[0].errors.clone();
        for (entry, &(row, column)) in entries.iter().enumerate() {
            let (row, column) = (row as usize, column as usize);
            let rounding = times(strength.rounding[entry], solution.scale[column]);
            for (noise, errors) in noise.iter_mut().zip(&rests[0].errors) {
                add(
                    &mut noise[row],
                    times(strength.first[entry], errors[column]),
                );
                add(&mut noise[row], rounding);
            }
        }
        let parts = (0..dimension).map(|c| {
            let values = rests.iter().map(|rest| rest.solution[c].clone());
            fit.parts(&values.collect::<Vec<_>>())
        });
        let parts = parts.collect::<Vec<_>>();
        let mut beyond = close.beyond(strength, entries, &parts);
        let exponents = rests.iter().map(|rest| rest.exponent).collect::<Vec<_>>();
        let short = fit.short(&exponents);
        let of_probe = |probe: usize| {
            let parts = (0..dimension).map(|c| {
                let index = c * count + probe;
                let values = rests
                    .iter()
                    .map(|rest| (rest.probes[0][index], rest.probes[1][index]));
                short.parts(&values.collect::<Vec<_>>())
            });
            parts.collect::<Vec<Parts>>()
        };
        let of_probes = (0..count).map(of_probe).collect::<Vec<_>>();
        let more = of_probes
            .iter()
            .map(|parts| close.beyond(strength, entries, parts));
        let more = more.collect::<Vec<_>>();
        let gains = parts.iter().enumerate().map(|(c, parts)| {
            let (jump, size) = close.change(parts);
            let needed = (0..2).find(|kind| size <= noise[*kind][c]).unwrap_or(2);
            let errors = self.carried.errors(more.iter().map(|more| more[c]));
            add(&mut beyond[c], errors[0] + errors[1]);
            Gain {
                solution: ((jump, size), needed),
                probes: of_probes
                    .iter()
                    .map(|parts| close.change(&parts[c]))
                    .collect(),
            }
        });
        let gains = gains.collect();
        (gains, beyond)
    }

    /// What a singular point at a zero that the points resolve would add to a function. The
    /// probes see that themselves.
    fn resolved(&self, test: &Test<'_>, shape: &DefectShape, rests: &[Rest], c: usize) -> Gain {
        let mut needed = 0;
        let mut parts = Vec::with_capacity(rests.len());
        for (sample, rest) in test.samples.iter().zip(rests) {
            let away = distance(&sample.x, &test.near.zero);
            let left = Complex::with_val(PLACE_BITS, &rest.solution[c] * &away);
            let size = Float::with_val(PLACE_BITS, left.abs_ref());
            let explained = |kind: &usize| {
                let noise = Float::with_val(PLACE_BITS, &rest.noise[*kind][c] * &away);
                size <= noise + rest.errors[*kind][c]
            };
            needed = needed.max((0..2).find(explained).unwrap_or(2));
            let away = away.to_f64();
            parts.push((left.real().to_f64() / away, left.imag().to_f64() / away));
        }
        Gain {
            solution: (jump(shape, &parts), needed),
            probes: Vec::new(),
        }
    }

    /// The zeros of denominators to be tested in a cell.
    fn near(&mut self, cell: &Cell, nodes: &[Rational], rate: f64) -> Vec<Near> {
        let (from, to) = (&cell.from, &cell.to);
        let mut sorted = nodes.iter().collect::<Vec<_>>();
        sorted.sort_unstable();
        let mut gaps = None;
        let mut result = Vec::new();
        let Some(zeros) = &self.zeros else {
            return result;
        };
        for zero in zeros.keys() {
            let conjugate = (zero.0.clone(), Rational::from(-&zero.1));
            let paired = zero.1 != 0 && zeros.contains_key(&conjugate);
            let next = (&zero.0).clamp(from, to);
            let above = sorted.partition_point(|x| *x <= next).min(sorted.len() - 1);
            let gap = Rational::from(sorted[above] - sorted[above - 1]);
            let away = distance(next, zero);
            let resolved = away >= gap;
            // Whether the zero, if it is singular, can be what limits the rate. A weak
            // one leaves the first coefficients to fall faster.
            let pair = (zero.0.to_f64(), zero.1.to_f64());
            if resolved && cell.digits_per_point(&[pair]) >= 1.5 * rate {
                continue;
            }
            self.tested += 1;
            if paired && zero.1 < 0 {
                continue;
            }
            let gaps = gaps.get_or_insert_with(|| Gaps::new(cell, nodes));
            let far = Rational::from(&away.to_rational().expect("a finite distance") * 3u32);
            let left = |x: &&&Rational| ***x < *next && Rational::from(next - **x) >= far;
            let right = |x: &&&Rational| ***x > *next && Rational::from(**x - next) >= far;
            let around = [
                sorted.iter().rev().find(left).map_or(from, |x| *x).clone(),
                sorted.iter().find(right).map_or(to, |x| *x).clone(),
            ];
            result.push(Near {
                zero: zero.clone(),
                paired,
                next: next.clone(),
                away,
                around,
                kind: if resolved {
                    Kind::Resolved(defect_shape(gaps, zero))
                } else {
                    Kind::Close(gaps.influence(zero, next))
                },
            });
        }
        result
    }

    #[allow(clippy::too_many_arguments)]
    fn solve(
        &self,
        number: usize,
        cell: &Cell,
        nodes: &[Rational],
        after: &[Rational],
        samples: &[SampleValues],
        start: &Start,
        jumps: &[Vec<Jump>],
    ) -> Result<Vec<Solution>> {
        let grid = Grid::new(cell, nodes, self.words);
        let slopes = nodes
            .iter()
            .map(|x| grid.slope(cell, x))
            .collect::<Vec<_>>();
        let count = nodes.len() - 1;
        let row = |values: &[rug::Float]| {
            let mut row = Words::new(self.words, values.len());
            for (index, value) in values.iter().enumerate() {
                row.set(index, value);
            }
            row
        };
        let checks = after
            .iter()
            .zip(&samples[count..])
            .map(|(x, sample)| {
                let (values, derivatives) = grid.between(cell, x);
                Check {
                    sample,
                    values: row(&values),
                    derivatives: row(&derivatives),
                    slope: grid.slope(cell, x),
                }
            })
            .collect::<Vec<_>>();
        let samples = samples[..count].iter().collect::<Vec<_>>();
        let gaps = match self.connection.points() {
            Some(_) => grid.gaps(cell, after),
            None => 1.0,
        };
        let lanes = self.plan.lanes.values.len();
        parallel::map(self.plan.options.threads, lanes, |lane| {
            self.context.cancellation.check()?;
            let problem = Problem {
                layout: &self.layout,
                grid: &grid,
                samples: &samples,
                slopes: &slopes,
                checks: &checks,
                lane,
                lanes,
                start: &start[lane].point.values,
                inherited: &start[lane].point.inherited,
                earlier: &start[lane].point.defect,
                probes: &start[lane].probes,
                jumps: &jumps[lane],
                carried: self.carried,
                cell: number,
                bits: self.bits,
                sample_error: super::arithmetic::scaled(
                    1.0,
                    1 + self.lost_bits.min(4096) as i32 - self.bits as i32,
                ),
                gaps,
                zeros_known: self.zeros.is_some(),
                long: self.long,
                context: self.context,
            };
            dispatch!(self.words, solve(&problem))
        })
        .into_iter()
        .collect()
    }
}

/// Check that start values belong to a plan and a source.
fn validate(
    source: &dyn ConnectionSource,
    start: &LaneBoundary,
    plan: &CollocationPlan,
) -> Result<()> {
    let refuse = |why: &str| Err(Error::InvalidInput(why.into()));
    if source.identity() != plan.identity || start.identity != plan.identity {
        return refuse("the source, the plan and the start values belong to different equations");
    }
    if start.point != plan.line.from {
        return refuse("the start values belong to another point than the plan");
    }
    if start.lanes != plan.lanes {
        return refuse(
            "the start values and the plan have different lanes, or another order of them",
        );
    }
    let (lanes, dimension) = (plan.lanes.values.len(), source.dimension());
    if lanes == 0
        || dimension == 0
        || start.values.len() != lanes
        || start.errors.len() != lanes
        || start.values.iter().any(|lane| lane.len() != dimension)
        || start.errors.iter().any(|lane| lane.len() != dimension)
    {
        return refuse("start values and errors are needed for every lane and function");
    }
    let finite = |value: &Complex| value.real().is_finite() && value.imag().is_finite();
    if !start.values.iter().flatten().all(finite)
        || !start
            .errors
            .iter()
            .flatten()
            .all(|e| e.is_finite() && *e >= 0.0)
    {
        return refuse("start values and errors must be finite, errors not negative");
    }
    for lane in &start.values {
        let exponents = lane
            .iter()
            .map(|value| value.real().get_exp().max(value.imag().get_exp()))
            .collect::<Vec<_>>();
        representable(&exponents, &plan.options)?;
    }
    Ok(())
}

/// Transport `start` along the way of `plan`. Points are added, and cells split,
/// until the estimated errors are below the target; a way on which this does not
/// happen is refused with [`Error::Accuracy`], or the report states
/// `target_met: false` if only the start values or the arithmetic are too poor.
///
/// Errors of the samples, of the rounding and of the polynomials of one cell grow
/// on the rest of the way like those of the start values. Where they miss the
/// target at the end, the whole transport is repeated, at most twice, with as many
/// more digits in the arithmetic as were missing and in every cell as the way
/// costs, if the supplier can give them.
///
/// The stated errors belong to the values, provided the points resolve the true solution.
/// [`CollocationReport::error_growth`] says whether the growth of the equations between the
/// points was tested, and [`CollocationReport::value_test`] whether the values were.
///
/// The result is the same, bit by bit, for every number of threads.
pub fn transport(
    source: &dyn ConnectionSource,
    start: &LaneBoundary,
    plan: &CollocationPlan,
    context: &RunContext,
) -> Result<LaneTransport> {
    let largest = |errors: &[f64]| errors.iter().copied().fold(0.0, worse);
    let digits = f64::from(plan.options.digits);
    let (mut best, mut own, mut known) = transport_with(source, start, plan, context, false, 0.0)?;
    let mut plan = plan.clone();
    for _ in 0..REPETITIONS {
        // Every cell was good by itself, or the transport would have been refused:
        // what is missing at the end is the growth on the way.
        let defect = largest(&best.report.defect);
        let missing = defect.log10() + digits;
        if best.report.target_met
            || matches!(
                best.report.shortfall,
                Some(Shortfall::Points | Shortfall::ClosePoles | Shortfall::Unsettled)
            )
            || !(-1.0..100.0).contains(&missing)
            || known && largest(&best.report.inherited).log10() > -digits
        {
            break;
        }
        plan.options.guard_digits += missing.ceil() as u32 + 2;
        if plan.options.validate().is_err() {
            break;
        }
        // A cell can have been better than it had to be and still be the cause:
        // then the growth of its errors counts and not what is missing.
        let growth = if own > 0.0 {
            (defect / own).log10()
        } else {
            0.0
        };
        let reserve = growth.max(missing).clamp(0.0, 100.0) + 1.0;
        match transport_with(source, start, &plan, context, false, reserve) {
            Ok((next, errors, reliable)) => {
                let samples = best.report.samples + next.report.samples;
                let better = largest(&next.report.defect) < defect;
                // Errors that say nothing cannot be compared.
                let better = reliable && (better || !known);
                if better {
                    (best, own, known) = (next, errors, reliable);
                }
                best.report.samples = samples;
                // If every cell ended in noise, none can give more digits.
                if !better || own == 0.0 {
                    break;
                }
            }
            Err(Error::Accuracy(_) | Error::Limit(_)) => break,
            Err(error) => return Err(error),
        }
    }
    if !known {
        return Err(Error::Accuracy(format!(
            "the errors of a cell reach the size of the solution, so that no error is known: the equations enlarge errors so much that {} bits do not suffice; raise guard_digits, or max_cells for shorter cells",
            best.report.working_bits
        )));
    }
    Ok(best)
}

/// Relative decimal digits that the start values need so that their errors alone
/// stay below the target of `plan`, from a transport to few digits. Small
/// functions inherit the errors of large ones, which can take ten digits. Costs
/// about as many samples as five digits need.
pub fn required_start_digits(
    source: &dyn ConnectionSource,
    start: &LaneBoundary,
    plan: &CollocationPlan,
    context: &RunContext,
) -> Result<f64> {
    let digits = plan.options.digits;
    let mut start = start.clone();
    for (values, errors) in start.values.iter().zip(&mut start.errors) {
        for (value, error) in values.iter().zip(errors) {
            *error = super::error_number(&(super::long_modulus(value) * 1e-20));
        }
    }
    let mut options = plan.options.clone();
    options.digits = 5;
    options.repeat = false;
    let plan = super::plan(source, &start, &plan.line.to, &options)?;
    let report = transport(source, &start, &plan, context)?.report;
    let needed = report
        .start_digits
        .ok_or_else(|| Error::InvalidInput("all start values vanish".into()))?;
    Ok(needed + f64::from(digits) - 5.0)
}

/// One transport, the largest relative error of a cell that reached its target, and
/// whether the errors of all cells are known.
pub(super) fn transport_with(
    source: &dyn ConnectionSource,
    start: &LaneBoundary,
    plan: &CollocationPlan,
    context: &RunContext,
    long: bool,
    reserve: f64,
) -> Result<(LaneTransport, f64, bool)> {
    validate(source, start, plan)?;
    let options = &plan.options;
    let connection = source.on_line(&plan.line, &plan.lanes)?;
    if connection.pattern().dimension() != source.dimension() {
        return Err(Error::InvalidInput(
            "the pattern of the connection has another dimension than the source".into(),
        ));
    }
    let bits = options.bits();
    let sum = options.start_errors.are_summed(source.dimension());
    // One more for changes that the inherited errors explain.
    let boundary = if sum { source.dimension() + 1 } else { PROBES };
    let carried = Carried { boundary, sum };
    let mut run = Run {
        plan,
        connection: &*connection,
        layout: Layout::new(connection.pattern()),
        context,
        words: words_for(bits).expect("validated with the options"),
        bits,
        long,
        reserve,
        samples: 0,
        lost_bits: 0,
        zeros: match connection.points() {
            Some(_) => None,
            None => connection.denominator_zeros().map(|zeros| {
                let mut orders = BTreeMap::new();
                for zero in zeros {
                    *orders.entry(zero).or_default() += 1;
                }
                orders
            }),
        },
        tested: 0,
        left_out: Vec::new(),
        start_tested: true,
        carried,
    };
    let mut error_growth = match run.zeros {
        Some(_) => ErrorGrowth::Tested,
        None => ErrorGrowth::NotTested,
    };
    if options.require_tested_growth && error_growth != ErrorGrowth::Tested {
        return Err(Error::Unsupported(
            "the source does not know the zeros of its denominators, so that the growth of the equations between the points cannot be tested, as the options require; give the matrix as rational functions".into(),
        ));
    }
    run.regular_start()?;
    let begin = || {
        let lanes = start.values.iter().zip(&start.errors);
        let lanes = lanes.map(|(values, errors)| StartLane {
            point: Point {
                values: values.clone(),
                inherited: errors.clone(),
                defect: vec![0.0; errors.len()],
            },
            probes: first_probes(errors, carried),
        });
        lanes.collect::<Vec<_>>()
    };
    let mut state = begin();
    // The repeat goes along with the transport, so that it can use its samples.
    let mut repeat = if options.repeat {
        Repeat::At(begin())
    } else {
        Repeat::Ended(ValueTest::NotTested)
    };
    let mut scales = start
        .values
        .iter()
        .map(|lane| lane.iter().map(super::modulus).collect::<Vec<_>>())
        .collect::<Vec<_>>();
    let mut waiting = plan.cells.iter().rev().cloned().collect::<Vec<_>>();
    let mut cells: Vec<SolvedCell> = Vec::new();
    let mut slowest = f64::INFINITY;
    let mut reserve_digits = 0.0_f64;
    let mut short = false;
    let mut largest_own = 0.0;
    let mut known = true;
    // Largest values and driving terms on the way so far.
    let mut sizes = scales.clone();
    let mut work = Work::default();
    let places = run.zeros.iter().flat_map(BTreeMap::keys);
    let places = places
        .map(|zero| (zero.0.to_f64(), zero.1.to_f64()))
        .collect::<Vec<_>>();
    // The halves of a cell, the first one last.
    let split = |cell: &Cell| {
        let [first, second] = halves(cell, &plan.zeros, &places).map(|(cell, rate)| {
            let points = first_points(rate, options);
            let rate = rate.min(LARGEST_RATE);
            PlannedCell { cell, rate, points }
        });
        [second, first]
    };
    while let Some(planned) = waiting.pop() {
        let may_split = cells.len() + waiting.len() + 2 <= options.max_cells;
        match run.cell(cells.len(), &planned, &state, &scales, may_split)? {
            Outcome::Split => waiting.extend(split(&planned.cell)),
            Outcome::Solved(mut solved) => {
                if run.near_zeros(cells.len(), &mut solved, &state, &scales, may_split)? {
                    waiting.extend(split(&planned.cell));
                    continue;
                }
                if !solved.shows_growth() {
                    // In shorter cells errors fall and grow less.
                    if may_split {
                        waiting.extend(split(&planned.cell));
                        continue;
                    }
                    if options.require_tested_growth {
                        return Err(Error::Accuracy(format!(
                            "for x between {:.6e} and {:.6e} errors fall or grow by more than binary64 numbers show, so that their growth cannot be tested, as the options require: allow more cells",
                            planned.cell.from.to_f64(),
                            planned.cell.to.to_f64()
                        )));
                    }
                    error_growth = ErrorGrowth::BeyondBinary64;
                }
                known &= run.estimates_hold(&solved.cell, &mut sizes);
                for lane in &solved.cell.lanes {
                    representable(&lane.exponents(), options)?;
                }
                let Solved {
                    mut cell,
                    after,
                    samples,
                    own,
                    rate,
                    reserve,
                    short: ran_out,
                    ..
                } = *solved;
                short |= ran_out;
                largest_own = worse(largest_own, own);
                reserve_digits = reserve_digits.max(reserve);
                slowest = slowest.min(rate);
                state = cell.end(cells.len(), run.carried);
                if let Repeat::At(from) = &repeat {
                    let points = ([&cell.nodes[1..], &after].concat(), cell.nodes.len() - 1);
                    repeat = run.again(cells.len(), &cell.cell, points, samples, from)?;
                }
                for (lane, scales) in cell.lanes.iter().zip(&mut scales) {
                    work.corrections = work.corrections.max(lane.work.corrections);
                    work.long_blocks += lane.work.long_blocks;
                    for (scale, own) in scales.iter_mut().zip(&lane.scale) {
                        *scale = scale.max(*own);
                    }
                }
                cells.push(cell);
            }
        }
    }
    let value_test = compare(&state, repeat);
    let last = cells.last().expect("a way has at least one cell");
    let ends = last.at(&last.cell.to);
    let dimension = source.dimension();
    let mut report = CollocationReport {
        samples: run.samples,
        cells: cells.len(),
        digits_per_point: slowest,
        last_coefficients: vec![0.0; dimension],
        defect: vec![0.0; dimension],
        inherited: vec![0.0; dimension],
        growth: Vec::new(),
        start_digits: None,
        lost_digits: f64::from(run.lost_bits) * std::f64::consts::LOG10_2,
        reserve_digits,
        denominator_zeros: run.zeros.as_ref().map(|_| run.tested),
        close_poles: match &run.zeros {
            Some(_) => ClosePoles::Tested,
            None if connection.has_denominators() => ClosePoles::ZerosNotFound,
            None => ClosePoles::NotTested,
        },
        left_out: run.left_out.clone(),
        start_tested: run.start_tested,
        corrections: work.corrections,
        long_blocks: work.long_blocks,
        working_bits: bits,
        probe_seed: PROBE_SEED,
        target_met: true,
        error_growth,
        value_test,
        shortfall: None,
    };
    let target = 10_f64.powi(-(options.digits as i32));
    for ((point, lane), scales) in ends.iter().zip(&last.lanes).zip(&scales) {
        let scales = judged(scales, run.resolution());
        for (c, &scale) in scales.iter().enumerate() {
            let tail = ratio(lane.tail[c], scale);
            let defect = ratio((point.defect[c] - lane.tail[c]).max(0.0), scale);
            let inherited = ratio(point.inherited[c], scale);
            report.last_coefficients[c] = worse(report.last_coefficients[c], tail);
            report.defect[c] = worse(report.defect[c], defect);
            report.inherited[c] = worse(report.inherited[c], inherited);
            // Not true for a sum that is not a number.
            report.target_met &= tail + defect + inherited <= target;
        }
    }
    if !report.target_met {
        let largest = |errors: &[f64]| errors.iter().copied().fold(0.0, worse);
        let own = worse(largest(&report.defect), largest(&report.last_coefficients));
        report.shortfall = Some(if largest(&report.inherited) >= own {
            Shortfall::StartValues
        } else if short {
            Shortfall::Points
        } else {
            Shortfall::Samples
        });
    } else if report.close_poles == ClosePoles::ZerosNotFound {
        report.target_met = false;
        report.shortfall = Some(Shortfall::ClosePoles);
    }
    if report.target_met && report.value_test.unsettled() {
        report.target_met = false;
        report.shortfall = Some(Shortfall::Unsettled);
    }
    // The errors at the end are proportional to those of the start.
    let stated = start
        .values
        .iter()
        .zip(&start.errors)
        .flat_map(|(values, errors)| {
            let largest = values.iter().map(super::modulus).fold(0.0, f64::max);
            let resolution = largest * run.resolution();
            values
                .iter()
                .zip(errors)
                .map(move |(v, &e)| ratio(e, super::modulus(v).max(resolution)))
        })
        .fold(0.0, worse);
    let inherited = report.inherited.iter().copied().fold(0.0, worse);
    if stated > 0.0 && inherited > 0.0 {
        report.growth = report.inherited.iter().map(|e| e / stated).collect();
        report.start_digits = Some(f64::from(options.digits) + (inherited / stated).log10());
    }
    let solution = LineSolution {
        start: start.clone(),
        line: plan.line.clone(),
        cells,
    };
    let result = LaneTransport {
        boundary: solution.at(&Rational::from(1))?,
        solution,
        report,
    };
    Ok((result, largest_own, known))
}
