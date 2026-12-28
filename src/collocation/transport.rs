//! The transport over the cells of a plan, its error estimate and its solution.
use super::arithmetic::{Words, dispatch, words_for};
use super::grid::{Cell, DefectShape, Gaps, Grid, defect_shape};
use super::planner::{
    CollocationOptions, CollocationPlan, LARGEST_RATE, PlannedCell, cell_points, first_points,
    halves,
};
use super::solver::{
    Carried, Check, Jump, Layout, Origin, PROBE_SEED, PROBES, Probes, Problem, Solution, Work,
    first_probes, solve, weight,
};
use super::{ConnectionSource, LaneBoundary, LineConnection, SampleValues, parallel};
use crate::{Error, Result, RunContext};
use rug::{Complex, Float, Rational};
use std::collections::{BTreeMap, BTreeSet};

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
    /// points around them and were tested with a sample of their own. `None` if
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
    /// target. They are estimates, so this is no proof. An error of the start values
    /// that is larger than stated and that the equations allow stays invisible, and so
    /// does a close pair of poles if `close_poles` says that none was tested.
    pub target_met: bool,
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
struct Point {
    values: Vec<Complex>,
    inherited: Vec<f64>,
    defect: Vec<f64>,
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
struct StartLane {
    point: Point,
    probes: Probes,
}

/// The start of a cell, by lane.
type Start = Vec<StartLane>;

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
    zeros: Option<Vec<(Rational, Rational)>>,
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
}

/// A zero of a denominator that is tested in a cell.
struct Near {
    zero: (Rational, Rational),
    /// The point of the cell that is next to it.
    next: Rational,
    /// Its distance from the cell.
    away: Float,
    /// Whether the points around it are closer to each other than to it.
    resolved: bool,
    /// Where the equations are tested.
    places: Vec<Rational>,
    /// Shape of the rest, if more than its value next to the zero is needed.
    shape: Option<DefectShape>,
    /// Factor on the integral over the shape, or on the distance times the rest.
    weight: f64,
}

impl Near {
    /// What a singular point at this zero adds to the solution on the way past it, and a
    /// modulus with a reserve. `parts` are the rests of [`Rest`] at the places; without a
    /// shape there is one, and it is multiplied by the distance.
    fn jump(&self, parts: &[(f64, f64)]) -> ((f64, f64), f64) {
        let modulus = |part: &(f64, f64)| part.0.hypot(part.1);
        let Some(shape) = &self.shape else {
            // A single pole or a pair leaves `pi` times the matrix times the solution.
            let jump = [parts[0].0, parts[0].1].map(|part| -std::f64::consts::PI * part);
            return ((jump[0], jump[1]), self.weight * modulus(&parts[0]));
        };
        let size = self.weight * shape.integral(parts);
        let direction = parts.iter().find(|part| modulus(part) > 0.0);
        let jump = direction.map_or((0.0, 0.0), |part| {
            let factor = -size / modulus(part);
            (times(factor, part.0), times(factor, part.1))
        });
        (jump, size)
    }
}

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

/// Which nodes lie behind a place, and [`Grid::step`] there.
type Step = (Vec<bool>, Vec<f64>);

/// What the zeros of denominators add to the errors of one lane in one cell.
struct Jumps {
    /// By function: the inherited errors, and the own ones.
    sizes: [Vec<f64>; 2],
    /// The same for the probes, by place.
    list: Vec<Jump>,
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

/// `error / scale`, zero for an exact zero.
fn ratio(error: f64, scale: f64) -> f64 {
    if error == 0.0 { 0.0 } else { error / scale }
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

/// Maximum that keeps a failure visible.
fn worse(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::INFINITY
    } else {
        a.max(b)
    }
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
            && zeros.iter().all(|zero| distance(&start, zero) > AT_A_POLE)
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
    ) -> Result<(Vec<Sample>, Vec<Rational>)> {
        let entries = self.connection.pattern().entries().len();
        let lanes = self.plan.lanes.values.len();
        let middle = Rational::from(&cell.from + &cell.to) / 2u32;
        // Small next to the distances of the points of a cell.
        let mut step = Rational::from(&cell.to - &cell.from) / (1u32 << 14);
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
                .map(|_| SampleValues::new(entries, lanes, self.bits))
                .collect::<Result<Vec<_>>>()?;
            let reports = self.connection.sample_many(
                &asked,
                self.bits,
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
                        .flatten()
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
                        .check(entries, lanes, self.bits)
                        .map_err(|error| super::at_point(error, &places[index]))?;
                    samples[index] = Some(Sample {
                        x: places[index].clone(),
                        values: values.resized(self.words),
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
        };
        for (solution, scales) in solutions.iter().zip(scales) {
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
        let target = whole * 10_f64.powf(-self.reserve);
        let mut samples: Vec<SampleValues> = Vec::new();
        let more = (self.reserve / planned.rate).ceil() as usize;
        let mut count = (planned.points + more).min(largest);
        // The error and the number of points when the polynomials had converged.
        let mut converged: Option<(f64, usize)> = None;
        loop {
            self.context.cancellation.check()?;
            let missing = samples.len()..count + checks;
            let (new, poles) = self.samples(cell, &points[missing.clone()], true)?;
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
                })))
            };
            // Without this the coefficients tell nothing about the rest, and neither
            // do the other numbers: the solution can be another function.
            let falls = quality.tail <= LEAST_FALL;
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
            let hopeless = count >= 24 && count + extra > 2 * options.max_points;
            if count == largest || (hopeless && may_split) {
                if may_split {
                    return Ok(Outcome::Split);
                }
                if falls && quality.tail <= whole {
                    return solved(solutions, 0.0, true);
                }
                let middle = Rational::from(&cell.from + &cell.to) / 2u32;
                let nearest = self.zeros.iter().flatten().min_by(|a, b| {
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
                let cause = if lost >= 1.0 {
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

    /// Take samples next to every zero of a denominator that is closer to the cell than
    /// the points around it, and compare both sides of the equations there.
    ///
    /// Next to a pole at which the solution is regular the matrix is large, but its
    /// product with the solution is not: what is left is the matrix times the errors of
    /// the solution. A singular point of the solution leaves a rest too, and changes the
    /// solution by its integral. For a zero much closer than the points are to each other
    /// this is `pi` times the distance times the rest next to it; otherwise the rest has
    /// the known shape of [`defect_shape`]. The two cannot be told apart below the size
    /// of the errors times the matrix, so the whole integral goes into the errors, for
    /// every zero. So does that of farther zeros that can limit the rate of the cell: the
    /// points resolve them, but the defect is largest next to them and not at the points
    /// of the check. A rest that the errors do not explain and that is not far below the
    /// target is refused, or the cell is divided (`true`) if that can still resolve the
    /// place.
    ///
    /// The errors with which the solution comes into the cell can excite a singular point
    /// in the same way, and the points do not see that either. Every probe is a solution
    /// with such errors, so the same integral is taken for each of them.
    fn near_zeros(
        &mut self,
        number: usize,
        solved: &mut Solved,
        start: &Start,
        scales: &[Vec<f64>],
        may_split: bool,
    ) -> Result<bool> {
        let near = self.near(&solved.cell.cell, &solved.cell.nodes, solved.rate);
        if near.is_empty() {
            return Ok(false);
        }
        let SolvedCell {
            cell, nodes, lanes, ..
        } = &solved.cell;
        // Every place once.
        let mut places = Vec::<Rational>::new();
        let mut index = BTreeMap::new();
        for place in near.iter().flat_map(|near| &near.places) {
            index.entry(place.clone()).or_insert_with(|| {
                places.push(place.clone());
                places.len() - 1
            });
        }
        let (samples, _) = self.samples(cell, &places, false)?;
        self.samples += samples.len();
        for sample in &samples {
            self.lost_bits = self.lost_bits.max(sample.lost_bits);
        }
        let grid = Grid::new(cell, nodes, self.words);
        let rows = samples
            .iter()
            .map(|sample| grid.between(cell, &sample.x))
            .collect::<Vec<_>>();
        let width = Rational::from(&cell.to - &cell.from);
        let step = |place: &Rational| {
            let after = nodes.iter().map(|x| x > place || *x == cell.to);
            (after.collect(), grid.step(cell, place))
        };
        let mut all = Vec::with_capacity(lanes.len());
        for (lane, solution) in lanes.iter().enumerate() {
            let sizes = solution.scale.iter().zip(&scales[lane]);
            let sizes = sizes.map(|(a, b)| a.max(*b)).collect::<Vec<_>>();
            let sizes = judged(&sizes, self.resolution());
            let places = samples.iter().zip(&rows).enumerate();
            let rests = places.map(|(place, (sample, rows))| {
                self.rest((number, place), sample, rows, lane, solution)
            });
            let rests = rests.collect::<Vec<_>>();
            match self.jumps(number, &near, &index, &samples, &rests, &sizes, &step) {
                Ok(jumps) => all.push(jumps),
                Err((near, _))
                    if may_split && near.away > Float::with_val(PLACE_BITS, &width) / 256u32 =>
                {
                    return Ok(true);
                }
                Err((near, c)) => {
                    return Err(Error::Unsupported(format!(
                        "a zero of a denominator of the matrix at x = {:.6e}, at the distance {:.1e} from the way, is a singular point of the solution of function {c} that is not among the walls",
                        near.zero.0.to_f64(),
                        near.away.to_f64()
                    )));
                }
            }
        }
        // Where the equations turn the jumps into more than a small change of an error, the
        // errors go through the cell once more.
        let matters = lanes.iter().zip(&all).enumerate();
        let mut matters = matters.map(|(lane, (solution, jumps))| {
            let errors = largest_errors(solution);
            self.driven(&solved.samples[..nodes.len() - 1], lane, &width, jumps)
                .iter()
                .zip(&errors)
                .any(|(driven, errors)| driven.iter().zip(errors).any(|(d, e)| *d > 0.1 * e))
        });
        let matters = matters.any(|matters| matters);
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

    /// What the jumps can change in every function over the rest of the cell, to first
    /// order: the largest moduli of the entries times the jumps.
    fn driven(
        &self,
        samples: &[SampleValues],
        lane: usize,
        width: &Rational,
        jumps: &Jumps,
    ) -> [Vec<f64>; 2] {
        let mut driven = [(); 2].map(|()| vec![0.0; jumps.sizes[0].len()]);
        let width = width.to_f64();
        let entries = self.connection.pattern().entries();
        for (entry, &(row, column)) in entries.iter().enumerate() {
            let (row, column) = (row as usize, column as usize);
            if jumps.sizes.iter().all(|sizes| sizes[column] == 0.0) {
                continue;
            }
            let largest = samples.iter().map(|sample| sample.modulus(entry, lane));
            let largest = largest.fold(0.0, worse);
            for (driven, sizes) in driven.iter_mut().zip(&jumps.sizes) {
                driven[row] += times(largest * width, sizes[column]);
            }
        }
        driven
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

    /// What the zeros `near` a cell add to the errors of one lane. The error is a zero
    /// whose rest nothing explains, with the function.
    #[allow(clippy::too_many_arguments)]
    fn jumps<'a>(
        &self,
        number: usize,
        near: &'a [Near],
        index: &BTreeMap<Rational, usize>,
        samples: &[Sample],
        rests: &[Rest],
        sizes: &[f64],
        step: &dyn Fn(&Rational) -> Step,
    ) -> std::result::Result<Jumps, (&'a Near, usize)> {
        let (carried, count) = (self.carried, self.carried.count());
        let whole = 10_f64.powi(-(self.plan.options.digits as i32));
        let dimension = sizes.len();
        let mut jumps = Jumps {
            sizes: [(); 2].map(|()| vec![0.0; dimension]),
            list: Vec::new(),
        };
        let mut unexplained = vec![0.0; dimension];
        for (place, near) in near.iter().enumerate() {
            let at = near.places.iter().map(|place| index[place]);
            let at = at.collect::<Vec<_>>();
            let away = at.iter().map(|&at| distance(&samples[at].x, &near.zero));
            let away = away.collect::<Vec<_>>();
            let mut probes = [(); 2].map(|()| vec![0.0; dimension * count]);
            for c in 0..dimension {
                // The least errors that explain the rest at every place: the own ones, with
                // the inherited ones, or none.
                let mut needed = 0;
                let mut parts = Vec::with_capacity(at.len());
                for (&at, away) in at.iter().zip(&away) {
                    let rest = Complex::with_val(PLACE_BITS, &rests[at].solution[c] * away);
                    let size = Float::with_val(PLACE_BITS, rest.abs_ref());
                    let explained = |kind: &usize| {
                        let noise = Float::with_val(PLACE_BITS, &rests[at].noise[*kind][c] * away);
                        size <= noise + rests[at].errors[*kind][c]
                    };
                    needed = needed.max((0..2).find(explained).unwrap_or(2));
                    let part = (rest.real().to_f64(), rest.imag().to_f64());
                    let away = near.shape.as_ref().map_or(1.0, |_| away.to_f64());
                    parts.push((part.0 / away, part.1 / away));
                }
                let (jump, size) = near.jump(&parts);
                if needed == 2 {
                    unexplained[c] = worse(unexplained[c], size + unexplained[c]);
                    if !near.resolved && ratio(unexplained[c], sizes[c]) > 0.1 * whole {
                        return Err((near, c));
                    }
                }
                // What only the inherited errors explain is one of them.
                let kind = usize::from(needed != 1);
                jumps.sizes[kind][c] = worse(jumps.sizes[kind][c], size + jumps.sizes[kind][c]);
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
                    probes[0][c * count + probe] += times(jump.0, factor(probe));
                    probes[1][c * count + probe] += times(jump.1, factor(probe));
                }
                if !near.resolved {
                    self.probe_jumps(near, &at, &away, rests, c, &mut probes, &mut jumps.sizes);
                }
            }
            if probes.iter().flatten().any(|change| *change != 0.0) {
                let (after, step) = step(&near.next);
                let step = Jump {
                    after,
                    step,
                    probes,
                };
                jumps.list.push(step);
            }
        }
        Ok(jumps)
    }

    /// The same jump of function `c` for every probe, which goes into `probes`, and the
    /// errors that follow, into `sizes`.
    #[allow(clippy::too_many_arguments)]
    fn probe_jumps(
        &self,
        near: &Near,
        at: &[usize],
        away: &[Float],
        rests: &[Rest],
        c: usize,
        probes: &mut Probes,
        sizes: &mut [Vec<f64>; 2],
    ) {
        let count = self.carried.count();
        let rest = |at: usize, probe: usize| {
            let index = c * count + probe;
            (rests[at].probes[0][index], rests[at].probes[1][index])
        };
        let mut moduli = Vec::with_capacity(count);
        for probe in 0..count {
            let parts = at.iter().zip(away).map(|(&at, away)| {
                let (rest, exponent) = (rest(at, probe), rests[at].exponent);
                let factor = match near.shape {
                    None => Float::with_val(PLACE_BITS, away << exponent).to_f64(),
                    Some(_) => super::arithmetic::scaled(1.0, exponent),
                };
                (times(factor, rest.0), times(factor, rest.1))
            });
            let (jump, size) = near.jump(&parts.collect::<Vec<_>>());
            probes[0][c * count + probe] += jump.0;
            probes[1][c * count + probe] += jump.1;
            moduli.push(size);
        }
        for (sizes, error) in sizes
            .iter_mut()
            .zip(self.carried.errors(moduli.into_iter()))
        {
            sizes[c] = worse(sizes[c], sizes[c] + error);
        }
    }

    /// The zeros of denominators to be tested in a cell, and where.
    fn near(&mut self, cell: &Cell, nodes: &[Rational], rate: f64) -> Vec<Near> {
        const BITS: u32 = PLACE_BITS;
        let (from, to) = (&cell.from, &cell.to);
        let mut sorted = nodes.iter().collect::<Vec<_>>();
        sorted.sort_unstable();
        let least = Float::with_val(BITS, Rational::from(to - from)) * AT_A_POLE;
        let mut gaps = None;
        let mut result = Vec::new();
        let zeros = self.zeros.iter().flatten().collect::<BTreeSet<_>>();
        for zero in &zeros {
            let conjugate = (zero.0.clone(), Rational::from(-&zero.1));
            let paired = zero.1 != 0 && zeros.contains(&conjugate);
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
            let beside = |x: &&Rational| {
                let along = Float::with_val(BITS, Rational::from(*x - next)).abs();
                along <= Float::with_val(BITS, &away * 4u32)
            };
            let shaped = resolved
                || zero.1 != 0
                    && away > least
                    && (Float::with_val(BITS, &away * 16u32) >= gap
                        || nodes[1..].iter().any(|x| beside(&x)));
            let (places, shape, weight) = if shaped {
                let gaps = gaps.get_or_insert_with(|| Gaps::new(cell, nodes));
                let shape = defect_shape(gaps, zero);
                // Twice, for what is not constant next to the pole.
                (shape.places.clone(), Some(shape), 2.0)
            } else {
                // On the way the distance does not matter: the rest falls with it.
                let step = if away < Float::with_val(BITS, &gap) >> 400 {
                    gap / 8u32
                } else {
                    away.to_rational().expect("a finite distance")
                };
                let mut place = next.clone();
                if zero.1 == 0 && *from <= zero.0 && zero.0 <= *to || nodes.contains(next) {
                    place += &step;
                    if place > *to {
                        place = next - step;
                    }
                }
                let both = if paired { 2.0 } else { 1.0 };
                (vec![place], None, both * std::f64::consts::PI)
            };
            result.push(Near {
                zero: (*zero).clone(),
                next: next.clone(),
                away,
                resolved,
                places,
                shape,
                weight,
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
                Some(Shortfall::Points | Shortfall::ClosePoles)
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
            None => connection.denominator_zeros(),
        },
        tested: 0,
        left_out: Vec::new(),
        start_tested: true,
        carried,
    };
    run.regular_start()?;
    let mut state = start
        .values
        .iter()
        .zip(&start.errors)
        .map(|(values, errors)| StartLane {
            point: Point {
                values: values.clone(),
                inherited: errors.clone(),
                defect: vec![0.0; errors.len()],
            },
            probes: first_probes(errors, carried),
        })
        .collect::<Vec<_>>();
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
    // The halves of a cell, the first one last.
    let split = |cell: &Cell| {
        let [first, second] = halves(cell, &plan.zeros).map(|(cell, rate)| {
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
                known &= run.estimates_hold(&solved.cell, &mut sizes);
                for lane in &solved.cell.lanes {
                    representable(&lane.exponents(), options)?;
                }
                let Solved {
                    mut cell,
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
    let last = cells.last().expect("a way has at least one cell");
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
        shortfall: None,
    };
    let target = 10_f64.powi(-(options.digits as i32));
    for ((StartLane { point, .. }, lane), scales) in state.iter().zip(&last.lanes).zip(&scales) {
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
