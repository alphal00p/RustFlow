//! The transport over the cells of a plan, its error estimate and its solution.
use super::arithmetic::{Words, dispatch, words_for};
use super::batch::{self, Batch};
use super::close::{Close, Place};
use super::grid::{Cell, DefectShape, Gaps, Grid, defect_shape};
use super::planner::{
    CollocationOptions, CollocationPlan, LARGEST_RATE, PlannedCell, StartErrors, cell_points,
    first_points, halves,
};
use super::regular::Solutions;
use super::repeats::{ErrorGrowth, REPEAT_CHECKS, Repeat, ValueTest, compare, more_points};
use super::solver::solve_together;
use super::solver::{
    Carried, Check, Jump, LARGEST_OPEN, Layout, Origin, PROBE_FACTOR, PROBE_SEED, PROBES, Probes,
    Problem, Solution, Work, first_probes, ratio, solve, weight, worse,
};
use super::{ConnectionSource, LaneBoundary, LineConnection, SampleValues, parallel};
use crate::wide::Way;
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

/// Largest growth of an error between the start of a cell and the points next to it. The
/// probes are binary64 numbers and lose more than that.
const LARGEST_GROWTH: f64 = 1e10;

/// Largest number of bits of the samples next to a zero of a denominator.
const MOST_BITS: u32 = 1024;

/// Highest power of the distance from a false pole in a solution that is accepted. What a cell
/// misses next to the zero grows behind it with this power, and the probes do not find all of it.
/// In tests the true errors were up to 1.02, 4 and 5 times the stated ones for the powers 2, 3 and
/// 4, and the longer the search the larger the ratio: no factor would be safe.
const LARGEST_POWER: usize = 1;
/// Bits by which what is left of the conditions for regular solutions has to be below the
/// share of a zero in the target, with all that the equations make of it up to the end of the
/// way.
const FURTHER: u32 = 40;

/// Attempts to reach this with more bits, and the largest growth for which there is another one.
const ATTEMPTS: usize = 3;
const LARGEST_GROWTH_LEFT: f64 = 1e150;

/// Bits by which the samples try to stay below it.
const MARGIN: u32 = 10;

/// How much shorter cells can become to leave a zero of a denominator behind.
const SHORTER: u32 = 1 << 12;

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
    /// The errors are below the target, but nobody knows whether a singular point lies between
    /// the points. See [`ClosePoles::ZerosNotFound`]: more digits do not help, another way or
    /// other functions can. See [`ClosePoles::NotTested`]: give the matrix as rational
    /// functions, or state that there is none with
    /// [`super::CollocationOptions::nothing_nearer`].
    ClosePoles,
    /// The errors are below the target, but on the way they fall, or fall and grow again, by more
    /// than binary64 numbers show, see [`ErrorGrowth::BeyondBinary64`]: raise `max_cells`, or divide
    /// the way if the points are stored. If this does not help, only another way does, or start
    /// values with errors of their own behind the fall. More digits do not help, and a repeat that
    /// agrees changes nothing.
    UntestedGrowth,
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
    /// The points are stored. All zeros are known, and the points are closer to each other
    /// than to every one of them.
    Resolved,
    /// The source states no zeros. `target_met` rests on a statement of the caller that nobody
    /// has tested, see [`super::CollocationOptions::nothing_nearer`].
    Stated,
    /// The source states no zeros, and the caller has not stated that there is none next to
    /// the way, or stored points are too far apart for the statement. Nothing was tested, and
    /// `target_met` is false.
    NotTested,
    /// The supplier has the denominators, but did not find their zeros. Then `target_met`
    /// is false.
    ZerosNotFound,
}

impl ClosePoles {
    /// Whether nobody knows what lies between the points.
    pub(super) fn open(self) -> bool {
        matches!(self, Self::NotTested | Self::ZerosNotFound)
    }
}

impl std::fmt::Display for ClosePoles {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::Tested => "close pairs of poles tested",
            Self::Resolved => {
                "no close pairs of poles: the stored points are closer to each other than to every zero of a denominator"
            }
            Self::Stated => {
                "close pairs of poles not tested: that there is none rests on the statement of the caller alone"
            }
            Self::NotTested => {
                "close pairs of poles not tested: the source states no zeros of its denominators that the transport could look at, and the values can be wrong by any amount without a sign of it if there is such a pair"
            }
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
    /// Errors from those of the start values. The tests of the errors look at the sum of all
    /// three: where this part is below a tenth of the sum it can be made of rounding, and `growth`
    /// and `start_digits` with it.
    pub inherited: Vec<f64>,
    /// How the errors of the start values were carried: [`StartErrors::SumOfModuli`] also if
    /// the options say `Estimated` and there are at most 64 functions. An estimate can be too
    /// small if these errors have a common cause.
    pub start_errors: StartErrors,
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
    /// unevenness. Too large, by up to 13 digits in tests, where noise or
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
    /// Whether the **estimate** of the errors, the sum of the three for every function, is below
    /// the target. This is no bound and no certificate, and it does not say that the estimate is
    /// right, see `error_growth`. It is false as well if nobody knows whether a singular point lies
    /// between the points, see `close_poles`, if `error_growth` is not [`ErrorGrowth::Tested`],
    /// whatever the source is, or if a repeat did not settle the values, see `value_test`. An error
    /// of the start values that is larger than stated and that the equations allow stays
    /// invisible, and so does a close pair of poles if `close_poles` says that a statement was not
    /// true.
    pub target_met: bool,
    /// Whether the growth of the equations between the points was tested, by an estimate. The
    /// stated errors belong to the values, provided the points resolve the true solution. They can
    /// be wrong by any factor after [`ErrorGrowth::BeyondBinary64`], and `target_met` is false then.
    /// **After [`ErrorGrowth::Tested`] they can still be too large by many orders of magnitude**:
    /// where functions fall and rise in a mixture, the estimate of what the transport adds itself
    /// was up to 2e7 times the true change. None was found that is too small by more than a tenth,
    /// which proves nothing.
    pub error_growth: ErrorGrowth,
    /// Whether the values agree with those of a repeat with more points, which is no proof
    /// that they are right. The values and their errors are always those of the first
    /// transport.
    pub value_test: ValueTest,
    /// What helps if the target was missed.
    pub shortfall: Option<Shortfall>,
}

/// The result of [`transport`].
#[derive(Clone, Debug)]
pub struct LaneTransport {
    /// The values at the target, with estimates of their absolute errors: no bounds, and they can
    /// be too large by many orders of magnitude, see [`CollocationReport::error_growth`].
    pub boundary: LaneBoundary,
    /// The solution on the whole way.
    pub solution: LineSolution,
    /// Evidence.
    pub report: CollocationReport,
    /// What the changes of the start values become at the target, from [`transport_with_shifts`]
    /// only.
    pub shifts: Option<EndShifts>,
    /// The same at the places of [`transport_with_shifts_at`], in their order.
    pub shifts_at: Vec<EndShifts>,
}

/// Number of sets of changes that a transport carries beside the values.
pub const SHIFTS: usize = PROBES;

/// Changes of the values of all functions in [`SHIFTS`] sets, each with real and imaginary part:
/// `[lane][function][set]`. One set holds one change of every function, of the size of its error,
/// so that a sum of functions changes by the sum of their changes and errors that cancel in it do
/// so here too. The moduli of errors cannot show that.
pub type Shifts = Vec<Vec<[[f64; 2]; SHIFTS]>>;

/// The shifts at the end of a transport or at a place on its way.
#[derive(Clone, Debug)]
pub struct EndShifts {
    /// What the given ones have become.
    pub inherited: Shifts,
    /// Those from the errors of the transport itself. Their signs are the same in every lane.
    pub own: Shifts,
}

/// The changes that a transport carries along, and where it gives them out on its way.
#[derive(Clone, Copy)]
pub(super) struct Given<'a> {
    shifts: &'a Shifts,
    places: &'a [Rational],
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
    /// Whether binary64 numbers show how errors grow from every node to the end. Without a
    /// measure for each of the `blocks` nothing is known.
    fn shows_growth(&self, blocks: usize) -> bool {
        self.cell.lanes.iter().all(|solution| {
            let mut hidden = solution.open.iter().flat_map(|open| &open.hidden);
            solution.open.len() == blocks && hidden.all(|hidden| *hidden <= 1.0)
        })
    }
}

impl SolvedCell {
    /// What the values at the nodes weigh in the one at `x`.
    fn weights(&self, x: &Rational) -> Vec<f64> {
        match self.nodes.iter().position(|node| node == x) {
            Some(place) => (0..self.nodes.len())
                .map(|j| f64::from(u8::from(j == place)))
                .collect(),
            None => {
                let grid = Grid::new(&self.cell, &self.nodes, self.words);
                let (weights, _) = grid.between(&self.cell, x);
                weights.iter().map(|w| w.to_f64()).collect()
            }
        }
    }

    /// The probes at `x` by lane, as long as [`Self::end`] has not taken them.
    fn probes(&self, number: usize, carried: Carried, x: &Rational) -> Vec<Probes> {
        let count = carried.count();
        let n = self.nodes.len();
        let weights = self.weights(x);
        // A step between two nodes counts from the lower one on: where it lies is not kept.
        let next = (0..n)
            .filter(|&i| self.nodes[i] >= *x)
            .min_by(|&i, &j| self.nodes[i].cmp(&self.nodes[j]));
        self.lanes
            .iter()
            .enumerate()
            .map(|(index, lane)| {
                let mut probes = [0, 1].map(|part| {
                    let errors = &lane.probes[part];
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
                for jump in self.jumps.get(index).into_iter().flatten() {
                    let seen = weights.iter().zip(&jump.after);
                    let seen = seen.map(|(weight, after)| weight * f64::from(u8::from(*after)));
                    let behind = next.is_none_or(|next| jump.after[next]);
                    let missing = f64::from(u8::from(behind)) - seen.sum::<f64>();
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
                probes
            })
            .collect()
    }

    /// The start of the next cell. The probes are taken out of the solution.
    fn end(&mut self, number: usize, carried: Carried) -> Start {
        let to = self.cell.to.clone();
        let points = self.at(&to);
        let probes = self.probes(number, carried, &to);
        // The end is a node, unless the matrix has a pole there.
        let weights = self.weights(&to);
        let n = self.nodes.len();
        self.jumps = Vec::new();
        self.lanes
            .iter_mut()
            .zip(points)
            .zip(probes)
            .map(|((lane, point), probes)| {
                lane.probes = Probes::default();
                let lost = std::mem::take(&mut lane.lost).map(|lost| {
                    let mut end = vec![0.0; lane.tail.len() * PROBES];
                    for (place, lost) in lost.chunks(PROBES).enumerate() {
                        let end = &mut end[place / n * PROBES..][..PROBES];
                        for (sum, lost) in end.iter_mut().zip(lost) {
                            *sum += lost * weights[place % n];
                        }
                    }
                    end
                });
                StartLane {
                    point,
                    probes,
                    lost,
                }
            })
            .collect()
    }
}

impl LineSolution {
    /// Values and estimates of their errors, no bounds, at any point `0 <= x <= 1` of
    /// the line, without another sample of the matrix. The report speaks of the end of the way:
    /// [`CollocationReport::target_met`] says nothing about a point before it, and
    /// [`CollocationReport::error_growth`] tests what errors do up to the end of every cell.
    /// Errors that grow and fall again inside a cell can be stated too small there.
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
    /// What rounding has taken from the probes, see [`Problem::lost`].
    lost: Probes,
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
    /// The same next to which it has no samples, because its points are stored.
    unseen: Vec<(Rational, Rational)>,
    /// Whether the growth of errors is measured. Not if nobody says what lies between the points:
    /// a pole there can look like growth, or hide it.
    growth_tested: bool,
    /// How many of them had a test of their own.
    tested: usize,
    /// Stored points at which the matrix has a pole.
    left_out: Vec<Rational>,
    /// Bits beyond [`FURTHER`] by which what is left next to a zero has to be smaller there,
    /// because it grows on the way.
    further: u32,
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
    Close,
}

impl Near {
    /// Power of the distance in the small denominator: a pair of conjugate zeros has two.
    fn degree(&self) -> usize {
        if self.paired { 2 } else { 1 }
    }

    /// Whether a cell so much shorter ends far enough from the zero.
    fn leaves(&self, width: &Float, shorter: u32) -> bool {
        self.away > Float::with_val(PLACE_BITS, width / shorter)
    }

    /// Whether cells so much shorter end between both, or far enough from one of them.
    fn parts(&self, other: &Self, width: &Rational) -> bool {
        let apart = Rational::from(&self.next - &other.next).abs();
        let short = Float::with_val(PLACE_BITS, width);
        apart > Rational::from(width / SHORTER)
            || self.leaves(&short, SHORTER)
            || other.leaves(&short, SHORTER)
    }
}

/// What the samples next to a zero show of all solutions in one lane.
enum Seen {
    /// All solutions are regular, and the points lose nothing there. The highest power of the
    /// small denominator in a solution, how much every function can change, and the same in
    /// units of what is allowed.
    Regular {
        power: usize,
        changes: Vec<f64>,
        parts: Vec<f64>,
    },
    /// The matrix has a pole there, or something that cannot be told from one. Whether these
    /// samples cannot get better but by shorter cells, and whether it is a simple one.
    Pole { sharp: bool, simple: bool },
}

/// The samples next to a zero that the points of a cell do not resolve.
struct Look {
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
}

/// The test of one zero next to a cell.
struct Test<'a> {
    near: &'a Near,
    look: Option<&'a Look>,
    /// Numbers of its samples among those next to all zeros that the points resolve.
    samples: Vec<usize>,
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
    /// The matrix has a pole there. Even if the solution hardly changes next to it, what the
    /// equations make of that behind it is not known.
    Pole,
    /// The matrix has a pole of higher order, or another zero is too close.
    NotSimple,
    /// All solutions are regular, but one starts with a power above [`LARGEST_POWER`].
    Power,
    /// The errors grow too much from the start of the cell on.
    Start,
}

impl std::fmt::Display for Why {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Pole => f.write_str(
                "can be a pole of the matrix and is closer to the way than the points to each other: what it changes, however small, can grow behind it, so that the errors there are not known; choose another way, or functions for which the matrix has no pole there",
            ),
            Self::NotSimple => f.write_str(
                "is not a simple pole of the matrix, or another zero is too close to it, so that the errors behind it are not known; choose another way, or functions for which the matrix has simple poles",
            ),
            Self::Power => write!(
                f,
                "is a false pole next to which a solution is as small as the power {} of the distance or a higher one: what a cell misses there grows too much behind it for its errors to be known; choose another way, or functions that are not so small there",
                LARGEST_POWER + 1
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
    /// What is left next to regular solutions, in units of what is allowed.
    left: Vec<Jump>,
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
    /// See [`Jumps::left`], by lane.
    left: Vec<Vec<Jump>>,
    /// Whether the points ran out while the errors still fell.
    short: bool,
}

enum Outcome {
    Solved(Box<Solved>),
    Split,
}

/// The largest distance of two neighbours among these points and the ends of the cell.
fn largest_gap(cell: &Cell, nodes: &[Rational]) -> f64 {
    let ends = [&cell.from, &cell.to];
    let mut sorted = nodes.iter().chain(ends).collect::<Vec<_>>();
    sorted.sort_unstable();
    let gaps = sorted.windows(2);
    let gaps = gaps.map(|pair| Rational::from(pair[1] - pair[0]).to_f64());
    gaps.fold(0.0, f64::max)
}

/// Sizes on which the errors of a lane are judged.
fn judged(scales: &[f64], resolution: f64) -> Vec<f64> {
    let largest = scales.iter().copied().fold(0.0, f64::max);
    scales.iter().map(|s| s.max(largest * resolution)).collect()
}

/// A sum that keeps a failure visible.
fn add(sum: &mut f64, more: f64) {
    *sum += more;
    if sum.is_nan() {
        *sum = f64::INFINITY;
    }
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
            let ones = vec![1.0; start.len()];
            let solutions =
                self.solve(number, cell, &nodes, after, &samples, start, &none, &ones)?;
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
                    left: Vec::new(),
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

    /// Solve a cell again with all its `points`, which have `samples`, and at least 60 % as many
    /// new ones, from the end of the cell before in this repeat, in which no cell had less than
    /// `fewest` new ones. The repeat ends if there are not so many points or they cannot be
    /// solved.
    fn again(
        &mut self,
        number: usize,
        cell: &Cell,
        mut points: Vec<Rational>,
        mut samples: Vec<SampleValues>,
        (start, fewest): (&Start, usize),
    ) -> Result<Repeat> {
        self.context.cancellation.check()?;
        let seen = samples.len();
        let count = more_points(seen);
        let all = count + REPEAT_CHECKS;
        let more = cell_points(cell, self.connection, &self.left_out, all);
        points.extend(more.into_iter().skip(points.len()));
        if points.len() < all {
            return Ok(Repeat::Ended(ValueTest::TooFewPoints));
        }
        let missing = seen..all;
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
        let ones = vec![1.0; start.len()];
        let solutions = self.solve(
            number,
            cell,
            &nodes,
            &points[count..all],
            &samples,
            start,
            &none,
            &ones,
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
        let end = solved.end(number, self.carried);
        Ok(Repeat::At(end, fewest.min(count - seen)))
    }

    /// Look at every zero of a denominator that is closer to the cell than the points around
    /// it.
    ///
    /// Next to a pole at which all solutions are regular the matrix is large, but the points
    /// lose nothing, see [`super::regular`]. Any other zero can change the solution, and the
    /// errors with which it comes into the cell, by an integral that the points do not see and
    /// that can grow behind it. However small it is there, the zero is refused, or the cell is
    /// divided (`true`) if that can still resolve the place. So are two zeros with regular
    /// solutions in one cell, since what is left next to one can grow next to the other.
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
        // What one of them does can grow next to another one, and then in the rest of the cell,
        // by more than any test of a single one shows.
        let group = near.iter().filter(|near| matches!(near.kind, Kind::Close));
        let group = group.collect::<Vec<_>>();
        if group.len() > 1 {
            let width = Rational::from(&solved.cell.cell.to - &solved.cell.cell.from);
            let mut pairs = group.windows(2);
            if may_split && pairs.all(|pair| pair[0].parts(pair[1], &width)) {
                return Ok(true);
            }
            let places = group.iter().map(|near| {
                let (x, away) = (near.zero.0.to_f64(), near.away.to_f64());
                format!("x = {x:.6e} at the distance {away:.1e} from the way")
            });
            return Err(Error::Unsupported(format!(
                "a group of zeros of denominators of the matrix lies between the points of one cell, {}: what one of them changes can grow next to another one, so that the errors behind them are not known; allow more cells, choose another way, or functions for which the matrix has no poles there",
                places.collect::<Vec<_>>().join(", ")
            )));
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
            Kind::Close => None,
        });
        // Zeros can share their places.
        let places = shapes.flatten().cloned().collect::<BTreeSet<_>>();
        let places = places.into_iter().collect::<Vec<_>>();
        let (samples, _) = self.samples(cell, &places, false, self.bits)?;
        self.samples += samples.len();
        for sample in &samples {
            self.lost_bits = self.lost_bits.max(sample.lost_bits);
        }
        let grid = Grid::new(cell, nodes, self.words);
        // Weights of the nodes at every place, for values and derivatives.
        let rows = samples.iter().map(|sample| grid.between(cell, &sample.x));
        let rows = rows.collect::<Vec<_>>();
        let mut looks = looks.iter();
        let tests = near.iter().map(|near| {
            let number = |place: &Rational| places.binary_search(place).expect("its own place");
            let (samples, look) = match &near.kind {
                Kind::Resolved(shape) => (shape.places.iter().map(number).collect(), None),
                Kind::Close => (vec![], looks.next()),
            };
            let after = nodes.iter().map(|x| *x > near.next || *x == cell.to);
            Test {
                near,
                look,
                samples,
                after: after.collect(),
                step: grid.step(cell, &near.next),
            }
        });
        let tests = tests.collect::<Vec<_>>();
        for (test, look) in tests.iter().filter_map(|test| Some((test, test.look?))) {
            for (lane, seen) in look.seen.iter().enumerate() {
                if let Seen::Regular { power: 1.., .. } = seen {
                    let degree = test.near.degree();
                    let powers = look.powers[lane].iter().map(|power| degree * power);
                    let zero = test.near.zero.clone();
                    solved.regular.push((lane, zero, powers.collect()));
                }
            }
        }
        let mut all = Vec::with_capacity(lanes.len());
        for (lane, solution) in lanes.iter().enumerate() {
            let jumps = self.jumps((number, lane), cell, (&tests, &samples, &rows), solution);
            match jumps {
                Ok(jumps) => all.push(jumps),
                Err(obstacle) if may_split && obstacle.divide => return Ok(true),
                Err(Obstacle { near, why, divide }) => {
                    // It is the number of cells that is missing.
                    let more = if divide { ", or allow more cells" } else { "" };
                    return Err(Error::Unsupported(format!(
                        "a zero of a denominator of the matrix at x = {:.6e}, at the distance {:.1e} from the way, {why}{more}",
                        near.zero.0.to_f64(),
                        near.away.to_f64()
                    )));
                }
            }
        }
        // The errors go through the cell once more with their jumps, however small these are:
        // what the equations make of them on the way to the end is not known before.
        // So do the errors of the cell itself where a small denominator enlarges them.
        let factors = (0..lanes.len()).map(|lane| own_factor(&solved.regular, lane));
        let factors = factors.collect::<Vec<_>>();
        let matters = all.iter().any(|jumps| !jumps.list.is_empty())
            || factors.iter().any(|factor| *factor > 1.0);
        let again = if matters {
            let lists = all.iter().map(|jumps| jumps.list.clone());
            let lists = lists.collect::<Vec<_>>();
            let (after, samples) = (&solved.after, &solved.samples);
            Some(self.solve(number, cell, nodes, after, samples, start, &lists, &factors)?)
        } else {
            None
        };
        let n = nodes.len();
        for (lane, (solution, jumps)) in solved.cell.lanes.iter_mut().zip(all).enumerate() {
            for (c, node) in (0..jumps.sizes[0].len()).flat_map(|c| (0..n).map(move |j| (c, j))) {
                let place = c * n + node;
                solution.inherited[place] += jumps.sizes[0][c];
                solution.defect[place] += jumps.sizes[1][c];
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
            solved.left.push(jumps.left);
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
    /// change by more: the denominator is smaller there than at the points around it. The
    /// samples get enough bits to bring `left` times this ratio far below the target of a cell,
    /// see [`FURTHER`], divided by the number of zeros. If this fails, the zero counts as a
    /// pole. What the equations make of it later is found by [`Run::follow`].
    fn looks(&mut self, cell: &Cell, near: &[Near], sizes: &[Vec<f64>]) -> Result<Vec<Look>> {
        const ROUNDS: usize = 3;
        let zeros = self.zeros.as_ref().map_or(1, |zeros| zeros.len().max(1));
        let allowed = 0.01 * self.target() / zeros as f64 * 0.5_f64.powi(FURTHER as i32);
        let limit = allowed * 0.5_f64.powi(self.further as i32);
        let wish = limit * 0.5_f64.powi(MARGIN as i32);
        let near = near.iter().filter_map(|near| match &near.kind {
            Kind::Close => Some(near),
            Kind::Resolved(_) => None,
        });
        let near = near.collect::<Vec<_>>();
        let mut views = Vec::with_capacity(near.len());
        for near in &near {
            let close = self.close(cell, near, 0);
            views.push(self.view(cell, close, 0, sizes)?);
        }
        // How much a function can change, relative to its size.
        let change = |views: &[View], index: usize, lane: usize| {
            let Solutions::Regular { left, power, .. } = &views[index].lanes[lane].solutions else {
                return None;
            };
            let depth = *power as f64 * views[index].close.depth();
            Some(left.clone() << depth.ceil() as i32)
        };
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
                        Some(change) if change <= limit => {}
                        // A real zero on the way has no length of its own.
                        Some(_) => shorter |= near[index].away.is_zero(),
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
                let length = if shorter {
                    round as u32
                } else {
                    views[index].length
                };
                let close = self.close(cell, near[index], length);
                views[index] = self.view(cell, close, more, sizes)?;
            }
        }
        let looks = views.iter().enumerate().map(|(index, view)| {
            let seen = sizes.iter().enumerate().map(|(lane, sizes)| {
                let change = change(&views, index, lane);
                if let Some(change) = change.as_ref().filter(|change| **change <= limit)
                    && let Solutions::Regular { power, .. } = view.lanes[lane].solutions
                {
                    let part = Float::with_val(53, change / allowed).to_f64();
                    let change = change.to_f64();
                    return Seen::Regular {
                        power,
                        changes: sizes.iter().map(|size| size * change).collect(),
                        parts: sizes.iter().map(|size| size * part).collect(),
                    };
                }
                Seen::Pole {
                    sharp: change.is_none(),
                    simple: view.lanes[lane].simple,
                }
            });
            seen.collect::<Vec<_>>()
        });
        let looks = looks.collect::<Vec<_>>();
        let looks = views.into_iter().zip(looks).map(|(view, seen)| Look {
            seen,
            powers: view.lanes.into_iter().map(|lane| lane.powers).collect(),
        });
        Ok(looks.collect())
    }

    /// The places next to a zero. `length` makes those next to a real zero on the way lie
    /// closer to it.
    fn close(&self, cell: &Cell, near: &Near, length: u32) -> (Close, u32) {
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
        let bits = self.bits + 2 * close.depth().ceil() as u32 + 64 + FURTHER + MARGIN;
        let bits = bits + self.further + more;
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
            lanes,
        })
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

    /// Both sides of the equations of one lane at a place, for the solution. `rows` are the
    /// weights of the nodes for the values and the derivatives.
    fn rest(
        &self,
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
        let entries = self.connection.pattern().entries();
        let values_at = |entry: usize| sample.values.get(entry, lane);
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
            rest[row] -= a * &values[column];
        }
        Rest {
            solution: rest,
            noise,
            errors: [
                own.clone(),
                own.iter().zip(&inherited).map(|(a, b)| a + b).collect(),
            ],
        }
    }

    /// What the zeros next to a cell add to the errors of one lane, or one that nothing
    /// explains or of which only the first order is known.
    fn jumps<'a>(
        &self,
        (number, lane): (usize, usize),
        cell: &Cell,
        (tests, samples, rows): (&[Test<'a>], &[Sample], &[(Vec<Float>, Vec<Float>)]),
        solution: &Solution,
    ) -> std::result::Result<Jumps, Obstacle<'a>> {
        let rests = samples.iter().zip(rows);
        let rests = rests.map(|(sample, rows)| self.rest(sample, rows, lane, solution));
        let rests = rests.collect::<Vec<_>>();
        let (carried, count) = (self.carried, self.carried.count());
        let width = Float::with_val(PLACE_BITS, Rational::from(&cell.to - &cell.from));
        let dimension = solution.tail.len();
        let mut jumps = Jumps {
            sizes: [(); 2].map(|()| vec![0.0; dimension]),
            list: Vec::new(),
            left: Vec::new(),
        };
        for (place, test) in tests.iter().enumerate() {
            let near = test.near;
            let shape = match (&near.kind, test.look.map(|look| &look.seen[lane])) {
                (Kind::Resolved(shape), _) => shape,
                (
                    Kind::Close,
                    Some(Seen::Regular {
                        power,
                        changes,
                        parts,
                    }),
                ) => {
                    if near.degree() * power > LARGEST_POWER {
                        return Err(Obstacle {
                            near,
                            why: Why::Power,
                            divide: near.leaves(&width, SHORTER),
                        });
                    }
                    if self.lost_from_start(cell, near, *power, 1) {
                        return Err(Obstacle {
                            near,
                            why: Why::Start,
                            divide: !self.lost_from_start(cell, near, *power, SHORTER),
                        });
                    }
                    for (total, change) in jumps.sizes[1].iter_mut().zip(changes) {
                        add(total, *change);
                    }
                    // However small it is here, the equations can make it larger later.
                    let lists = [(&mut jumps.list, changes), (&mut jumps.left, parts)];
                    for (list, sizes) in lists {
                        let mut probes = self.no_probes(dimension);
                        for (c, size) in sizes.iter().enumerate() {
                            self.own_probes(&mut probes, (number, place), c, *size);
                        }
                        if sizes.iter().any(|size| *size != 0.0) {
                            list.push(Jump {
                                after: test.after.clone(),
                                step: test.step.clone(),
                                probes,
                            });
                        }
                    }
                    continue;
                }
                (Kind::Close, seen) => {
                    let (sharp, simple) = match seen {
                        Some(Seen::Pole { sharp, simple }) => (*sharp, *simple),
                        _ => (true, true),
                    };
                    return Err(Obstacle {
                        near,
                        why: if simple { Why::Pole } else { Why::NotSimple },
                        divide: near.leaves(&width, SHORTER) || near.away.is_zero() && !sharp,
                    });
                }
            };
            let own = test.samples.iter().map(|&i| (&samples[i], &rests[i]));
            let own = own.collect::<Vec<_>>();
            let gains = (0..dimension).map(|c| self.resolved(test, shape, &own, c));
            let mut probes = self.no_probes(dimension);
            for (c, ((change, size), needed)) in gains.enumerate() {
                // What only the inherited errors explain is one of them.
                let kind = usize::from(needed != 1);
                add(&mut jumps.sizes[kind][c], size);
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
                    let factor = factor(probe);
                    probes[0][c * count + probe] = times(factor, change.0);
                    probes[1][c * count + probe] = times(factor, change.1);
                }
            }
            if probes.iter().flatten().any(|change| *change != 0.0) {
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
        let power = near.degree() * power;
        // Also if the zero is the start.
        !(behind.ln() - from_start.ln() <= LARGEST_GROWTH.ln() / power as f64)
    }

    /// What a singular point at a zero that the points resolve would add to a function, and the
    /// errors that explain it instead (0: the own ones, 1: with the inherited ones, 2: none).
    /// The probes see that themselves.
    fn resolved(
        &self,
        test: &Test<'_>,
        shape: &DefectShape,
        rests: &[(&Sample, &Rest)],
        c: usize,
    ) -> (Change, usize) {
        let mut needed = 0;
        let mut parts = Vec::with_capacity(rests.len());
        for (sample, rest) in rests {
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
        (jump(shape, &parts), needed)
    }

    /// What the equations of a cell make of the changes that are left next to its zeros and
    /// next to those before it, in units of what is allowed: for the next cell, and the
    /// largest one over the size of its function. `start` has the values at the start, and
    /// `scales` are the sizes before the cell.
    fn follow(
        &self,
        number: usize,
        solved: &mut Solved,
        before: Option<Start>,
        start: &Start,
        scales: &[Vec<f64>],
    ) -> Result<(Start, f64)> {
        let none = self.no_probes(self.connection.pattern().dimension());
        let mut before = before.into_iter().flatten();
        let start = start.iter().map(|lane| {
            let nothing = vec![0.0; lane.point.values.len()];
            StartLane {
                point: Point {
                    values: lane.point.values.clone(),
                    inherited: nothing.clone(),
                    defect: nothing,
                },
                probes: before
                    .next()
                    .map_or_else(|| none.clone(), |lane| lane.probes),
                lost: nothing_lost(lane.point.values.len()),
            }
        });
        let start = start.collect::<Vec<_>>();
        let mut left = std::mem::take(&mut solved.left);
        left.resize_with(start.len(), Vec::new);
        let SolvedCell { cell, nodes, .. } = &solved.cell;
        let ones = vec![1.0; start.len()];
        let lanes = self.solve(
            number,
            cell,
            nodes,
            &solved.after,
            &solved.samples,
            &start,
            &left,
            &ones,
        )?;
        let mut largest = 0.0;
        for (solution, scales) in lanes.iter().zip(scales) {
            let sizes = solution.scale.iter().zip(scales).map(|(a, b)| a.max(*b));
            let sizes = judged(&sizes.collect::<Vec<_>>(), self.resolution());
            let errors = largest_errors(solution);
            for (c, size) in sizes.iter().enumerate() {
                largest = worse(largest, ratio(errors[0][c] + errors[1][c], *size));
            }
        }
        let mut followed = SolvedCell {
            cell: cell.clone(),
            nodes: nodes.clone(),
            words: self.words,
            lanes,
            jumps: left,
        };
        Ok((followed.end(number, self.carried), largest))
    }

    /// Refuse stored points that do not resolve a zero of a denominator.
    fn all_seen(&self, cell: &Cell, nodes: &[Rational]) -> Result<()> {
        let mut sorted = nodes.iter().collect::<Vec<_>>();
        sorted.sort_unstable();
        for zero in &self.unseen {
            let next = (&zero.0).clamp(&cell.from, &cell.to);
            let above = sorted.partition_point(|x| *x <= next).min(sorted.len() - 1);
            let away = distance(next, zero);
            if away < Rational::from(sorted[above] - sorted[above - 1]) {
                return Err(Error::Unsupported(format!(
                    "a zero of a denominator of the matrix at x = {:.6e}, at the distance {:.1e} from the way, is closer to the way than the stored points to each other, and there are no samples that show what it does; take a source that can be asked for samples, or choose another way",
                    zero.0.to_f64(),
                    away.to_f64()
                )));
            }
        }
        Ok(())
    }

    /// The zeros of denominators to be tested in a cell.
    fn near(&mut self, cell: &Cell, nodes: &[Rational], rate: f64) -> Vec<Near> {
        let (from, to) = (&cell.from, &cell.to);
        let mut sorted = nodes.iter().collect::<Vec<_>>();
        sorted.sort_unstable();
        let mut gaps = None;
        let mut used = BTreeSet::new();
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
                    let shape = defect_shape(gaps, zero, &used);
                    used.extend(shape.places.iter().cloned());
                    Kind::Resolved(shape)
                } else {
                    Kind::Close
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
        factors: &[f64],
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
        let problems = (0..lanes)
            .map(|lane| Problem {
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
                lost: &start[lane].lost,
                jumps: &jumps[lane],
                carried: self.carried,
                cell: number,
                bits: self.bits,
                sample_error: super::arithmetic::scaled(
                    1.0,
                    1 + self.lost_bits.min(4096) as i32 - self.bits as i32,
                ),
                gaps,
                own_factor: factors[lane],
                growth_tested: self.growth_tested,
                long: self.long,
                context: self.context,
            })
            .collect::<Vec<_>>();
        // The long way and the test of the growth of errors go lane by lane.
        let together = |problem: &Problem<'_>| {
            !problem.long && !(problem.growth_tested && problem.jumps.is_empty())
        };
        if together(&problems[0]) {
            let batch = Batch(Way::best());
            // On one thread: it is faster than the lanes on eight, and the numbers do not
            // depend on the threads.
            let mut solutions = Vec::with_capacity(lanes);
            for problems in problems.chunks(batch::LANES) {
                solutions.extend(dispatch!(self.words, solve_together(problems, batch))?);
            }
            return Ok(solutions);
        }
        parallel::map(self.plan.options.threads, lanes, |lane| {
            self.context.cancellation.check()?;
            dispatch!(self.words, solve(&problems[lane]))
        })
        .into_iter()
        .collect()
    }
}

/// Nothing that rounding took from the errors of the start.
fn nothing_lost(dimension: usize) -> Probes {
    [(); 2].map(|()| vec![0.0; dimension * PROBES])
}

/// The largest part of the stated errors at the end of a way that can be made of the rounding of
/// the solutions that carry them, over all functions and lanes.
fn largest_loss(end: &Start) -> f64 {
    let lanes = end.iter().flat_map(|StartLane { point, lost, .. }| {
        let [re, im] = lost;
        let functions = re.chunks(PROBES).zip(im.chunks(PROBES)).enumerate();
        functions.map(|(c, (re, im))| {
            let moduli = re.iter().zip(im).map(|(a, b)| a.hypot(*b));
            let lost = PROBE_FACTOR * moduli.fold(0.0, worse);
            ratio(lost, point.inherited[c] + point.defect[c])
        })
    });
    lanes.fold(0.0, worse)
}

/// Factor on the errors that a cell itself adds in a lane, next to zeros at which all solutions
/// are [regular](Solved::regular).
///
/// Where a solution starts like the k-th power of the distance, what the polynomials miss next to
/// the zero is enlarged behind it by the k-th power of a ratio of distances. The probes take their
/// size from the points and find most of this but perhaps not all: above [`LARGEST_POWER`] the
/// true errors were larger than the stated ones in tests. The factor `2^k` is a reserve, chosen and
/// not derived. The errors of the start values and of earlier cells need none: they are solutions
/// of the equations.
fn own_factor(regular: &[(usize, (Rational, Rational), Vec<usize>)], lane: usize) -> f64 {
    let of_lane = regular.iter().filter(|(of, ..)| *of == lane);
    let powers = of_lane.flat_map(|(_, _, powers)| powers).copied();
    2_f64.powi(powers.max().unwrap_or(0) as i32)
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
/// costs, if the supplier can give them. This is also done if the errors of the start
/// values miss the target by themselves, as long as the own error is above theirs.
///
/// The stated errors belong to the values, provided the points resolve the true solution.
/// [`CollocationReport::error_growth`] says whether the growth of the equations between the
/// points was tested, by an estimate, and [`CollocationReport::value_test`] whether a repeat
/// agrees. Neither makes the errors more than estimates: they are no bounds and no certificate,
/// and where an error matters it has to be tested by itself, by a transport from start values that
/// are changed by it.
///
/// If `start` is the end of another transport, its errors are taken as they are, whether that
/// one met its target or not: [`CollocationReport::target_met`] speaks of this transport alone,
/// and on a way in several transports each one has to meet its own target.
///
/// The result is the same, bit by bit, for every number of threads.
pub fn transport(
    source: &dyn ConnectionSource,
    start: &LaneBoundary,
    plan: &CollocationPlan,
    context: &RunContext,
) -> Result<LaneTransport> {
    repeated(source, start, None, plan, context)
}

/// [`transport`] with given changes of the start values, which it carries along in the place of
/// those that it makes from the errors of `start`; [`LaneTransport::shifts`] has them at the
/// target. They cost nothing beyond the estimate of the errors, and can go on into the next
/// transport, which an error for every function cannot without losing what cancels.
///
/// The inherited errors are estimated from these shifts, for any
/// [`CollocationOptions::start_errors`]. Shifts are binary64 numbers: with
/// [`ErrorGrowth::BeyondBinary64`] they say nothing.
pub fn transport_with_shifts(
    source: &dyn ConnectionSource,
    start: &LaneBoundary,
    shifts: &Shifts,
    plan: &CollocationPlan,
    context: &RunContext,
) -> Result<LaneTransport> {
    transport_with_shifts_at(source, start, shifts, &[], plan, context)
}

/// [`transport_with_shifts`] that also gives the shifts at `places`, points `0 <= x <= 1` of the way, in
/// [`LaneTransport::shifts_at`]; the values there are those of [`LineSolution::at`]. One transport then
/// makes start values for several others, each with its shifts.
///
/// [`CollocationReport::error_growth`] speaks of the ends of the cells. Errors that grow and fall
/// again inside a cell can lose more digits there than it says.
pub fn transport_with_shifts_at(
    source: &dyn ConnectionSource,
    start: &LaneBoundary,
    shifts: &Shifts,
    places: &[Rational],
    plan: &CollocationPlan,
    context: &RunContext,
) -> Result<LaneTransport> {
    let fits = shifts.len() == start.values.len()
        && shifts
            .iter()
            .zip(&start.values)
            .all(|(shifts, values)| shifts.len() == values.len());
    if !fits
        || !shifts
            .iter()
            .flatten()
            .flatten()
            .flatten()
            .all(|x| x.is_finite())
    {
        return Err(Error::InvalidInput(
            "finite shifts are needed for every lane and function of the start values".into(),
        ));
    }
    if places.iter().any(|x| *x < 0 || *x > 1) {
        return Err(Error::InvalidInput(
            "the places for shifts lie on the way, 0 <= x <= 1".into(),
        ));
    }
    let given = Given { shifts, places };
    repeated(source, start, Some(given), plan, context)
}

fn repeated(
    source: &dyn ConnectionSource,
    start: &LaneBoundary,
    given: Option<Given>,
    plan: &CollocationPlan,
    context: &RunContext,
) -> Result<LaneTransport> {
    let largest = |errors: &[f64]| errors.iter().copied().fold(0.0, worse);
    let digits = f64::from(plan.options.digits);
    let (mut best, mut own, mut known) =
        transport_with(source, start, given, plan, context, false, 0.0)?;
    let mut plan = plan.clone();
    for _ in 0..REPETITIONS {
        // Every cell was good by itself, or the transport would have been refused:
        // what is missing at the end is the growth on the way.
        let defect = largest(&best.report.defect);
        let missing = defect.log10() + digits;
        if best.report.target_met
            || matches!(
                best.report.shortfall,
                Some(
                    Shortfall::Points
                        | Shortfall::ClosePoles
                        | Shortfall::UntestedGrowth
                        | Shortfall::Unsettled
                )
            )
            || !(-1.0..100.0).contains(&missing)
            // The start values alone miss the target, and the own error is not above theirs.
            || known && largest(&best.report.inherited) > defect.max(10_f64.powf(-digits))
        {
            break;
        }
        // The supplier can have given more bits than the options ask for.
        let used = plan.options.digits_of(best.report.working_bits);
        plan.options.guard_digits = plan
            .options
            .guard_digits
            .max(used.saturating_sub(plan.options.digits))
            + missing.ceil() as u32
            + 2;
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
        match transport_with(source, start, given, &plan, context, false, reserve) {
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
/// about as many samples as five digits need. The number can be too small where
/// [`CollocationReport::error_growth`] of a transport is not tested.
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
    given: Option<Given>,
    plan: &CollocationPlan,
    context: &RunContext,
    long: bool,
    reserve: f64,
) -> Result<(LaneTransport, f64, bool)> {
    let mut further = 0;
    let mut samples = 0;
    let mut followed = Followed::default();
    let mut last = f64::INFINITY;
    for _ in 0..ATTEMPTS {
        let (mut result, own, known);
        (result, own, known, followed) =
            attempt(source, start, given, plan, context, long, reserve, further)?;
        samples += result.report.samples;
        if followed.largest <= 1.0 {
            result.report.samples = samples;
            return Ok((result, own, known));
        }
        // With a lower limit a zero needs more bits, or counts as a pole.
        if !(followed.largest <= LARGEST_GROWTH_LEFT && followed.largest < 0.5 * last) {
            break;
        }
        last = followed.largest;
        further += followed.largest.log2().ceil() as u32 + 4;
    }
    let mut zeros = followed.zeros;
    zeros.dedup();
    let zeros = zeros
        .iter()
        .map(|zero| format!("x = {:.6e}", zero.0.to_f64()));
    Err(Error::Unsupported(format!(
        "what the test of a zero of a denominator leaves open can grow too much up to the end of the way, by a factor of {:.1e} over what is allowed, so that the errors there are not known; the zeros are at {}; choose another way, or functions for which the matrix has no pole there",
        followed.largest,
        zeros.collect::<Vec<_>>().join(", ")
    )))
}

/// What the changes that are left next to zeros with regular solutions grow to.
#[derive(Default)]
struct Followed {
    /// The largest one on the way in units of what is allowed.
    largest: f64,
    zeros: Vec<(Rational, Rational)>,
}

/// Given shifts as the probes for errors of the boundary.
fn given_probes(shifts: &[[[f64; 2]; SHIFTS]], carried: Carried) -> Probes {
    [0, 1].map(|part| {
        let of = |shift: &[[f64; 2]; SHIFTS]| {
            let mut probes = vec![0.0; carried.count()];
            probes
                .iter_mut()
                .zip(shift)
                .for_each(|(probe, shift)| *probe = shift[part]);
            probes
        };
        shifts.iter().flat_map(of).collect()
    })
}

/// [`SHIFTS`] probes of every lane and function, from the number `first` on.
fn part_of(probes: &Probes, carried: Carried, first: usize) -> Vec<[[f64; 2]; SHIFTS]> {
    let [real, imaginary] = probes;
    let rows = real
        .chunks(carried.count())
        .zip(imaginary.chunks(carried.count()));
    rows.map(|(real, imaginary)| {
        std::array::from_fn(|set| [real[first + set], imaginary[first + set]])
    })
    .collect()
}

/// The shifts from the probes of all lanes.
fn shifts_from<'a>(lanes: impl Iterator<Item = &'a Probes> + Clone, carried: Carried) -> EndShifts {
    let part = |first| lanes.clone().map(|p| part_of(p, carried, first)).collect();
    EndShifts {
        inherited: part(0),
        own: part(carried.boundary),
    }
}

/// One transport with this number of bits for [`Run::further`].
#[allow(clippy::too_many_arguments)]
fn attempt(
    source: &dyn ConnectionSource,
    start: &LaneBoundary,
    given: Option<Given>,
    plan: &CollocationPlan,
    context: &RunContext,
    long: bool,
    reserve: f64,
    further: u32,
) -> Result<(LaneTransport, f64, bool, Followed)> {
    validate(source, start, plan)?;
    let options = &plan.options;
    let connection = source.on_line(&plan.line, &plan.lanes)?;
    if connection.pattern().dimension() != source.dimension() {
        return Err(Error::InvalidInput(
            "the pattern of the connection has another dimension than the source".into(),
        ));
    }
    let least = options.bits();
    let words = words_for(least).expect("validated with the options");
    let most = 64 * words as u32;
    let bits = connection.suited_bits(least, most).clamp(least, most);
    let sum = given.is_none() && options.start_errors.are_summed(source.dimension());
    // One more for changes that the inherited errors explain.
    let boundary = if sum { source.dimension() + 1 } else { PROBES };
    let carried = Carried { boundary, sum };
    let zeros = match connection.points() {
        Some(_) => None,
        None => connection.denominator_zeros().map(|zeros| {
            let mut orders = BTreeMap::new();
            for zero in zeros {
                *orders.entry(zero).or_default() += 1;
            }
            orders
        }),
    };
    let mut close_poles = match &zeros {
        Some(_) => ClosePoles::Tested,
        None if connection.has_denominators() => ClosePoles::ZerosNotFound,
        None if connection.points().is_some() && connection.denominator_zeros().is_some() => {
            ClosePoles::Resolved
        }
        None if options.nothing_nearer.is_some() => ClosePoles::Stated,
        None => ClosePoles::NotTested,
    };
    let mut run = Run {
        plan,
        connection: &*connection,
        layout: Layout::new(connection.pattern()),
        context,
        words,
        bits,
        long,
        reserve,
        samples: 0,
        lost_bits: 0,
        unseen: match connection.points() {
            Some(_) => connection.denominator_zeros().unwrap_or_default(),
            None => Vec::new(),
        },
        growth_tested: !close_poles.open(),
        zeros,
        tested: 0,
        left_out: Vec::new(),
        further,
        start_tested: true,
        carried,
    };
    let mut error_growth = match run.growth_tested {
        true => ErrorGrowth::Tested,
        false => ErrorGrowth::NotTested,
    };
    if options.require_tested_growth && error_growth != ErrorGrowth::Tested {
        return Err(Error::Unsupported(
            "the source does not know the zeros of its denominators, so that the growth of the equations between the points cannot be tested, as the options require; give the matrix as rational functions, or state with nothing_nearer that no singular point is near".into(),
        ));
    }
    run.regular_start()?;
    let begin = || {
        let lanes = start.values.iter().zip(&start.errors);
        let lanes = lanes.enumerate().map(|(lane, (values, errors))| StartLane {
            point: Point {
                values: values.clone(),
                inherited: errors.clone(),
                defect: vec![0.0; errors.len()],
            },
            probes: match given {
                Some(given) => given_probes(&given.shifts[lane], carried),
                None => first_probes(errors, carried),
            },
            lost: nothing_lost(errors.len()),
        });
        lanes.collect::<Vec<_>>()
    };
    let mut state = begin();
    let places_of_shifts = given.map_or(&[][..], |given| given.places);
    let at_start = |x: &Rational| {
        (*x == 0).then(|| shifts_from(state.iter().map(|lane| &lane.probes), carried))
    };
    let mut shifts_at = places_of_shifts.iter().map(at_start).collect::<Vec<_>>();
    // The repeat goes along with the transport, so that it can use its samples.
    let mut repeat = if options.repeat {
        Repeat::At(begin(), usize::MAX)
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
    let mut left: Option<Start> = None;
    let mut followed = Followed::default();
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
        // Stored points are not divided among cells.
        let may_split =
            connection.points().is_none() && cells.len() + waiting.len() + 2 <= options.max_cells;
        match run.cell(cells.len(), &planned, &state, &scales, may_split)? {
            Outcome::Split => waiting.extend(split(&planned.cell)),
            Outcome::Solved(mut solved) => {
                run.all_seen(&solved.cell.cell, &solved.cell.nodes)?;
                // Whether points as far apart as these would see everything beyond the distance.
                let apart = largest_gap(&solved.cell.cell, &solved.cell.nodes);
                if close_poles == ClosePoles::Stated
                    && !options
                        .nothing_nearer
                        .is_some_and(|distance| apart <= distance)
                {
                    if may_split {
                        waiting.extend(split(&planned.cell));
                        continue;
                    }
                    // Then a pole between two points can look like growth, or hide it.
                    if options.require_tested_growth {
                        return Err(Error::Unsupported(
                            "two points are farther apart than the distance that nothing_nearer states, so that the growth of the equations between them cannot be tested, as the options require; allow more cells, or store more points".into(),
                        ));
                    }
                    close_poles = ClosePoles::NotTested;
                    if error_growth == ErrorGrowth::Tested {
                        error_growth = ErrorGrowth::NotTested;
                    }
                }
                if run.near_zeros(cells.len(), &mut solved, &state, &scales, may_split)? {
                    waiting.extend(split(&planned.cell));
                    continue;
                }
                if run.growth_tested && !solved.shows_growth(run.layout.blocks.len()) {
                    // In shorter cells errors fall and grow less.
                    if may_split {
                        waiting.extend(split(&planned.cell));
                        continue;
                    }
                    if options.require_tested_growth {
                        return Err(Error::Accuracy(format!(
                            "for x between {:.6e} and {:.6e} errors fall or grow by more than binary64 numbers show, so that their growth cannot be tested, as the options require: allow more cells, or divide the way if the points are stored",
                            planned.cell.from.to_f64(),
                            planned.cell.to.to_f64()
                        )));
                    }
                    error_growth = ErrorGrowth::BeyondBinary64;
                }
                if left.is_some() || solved.left.iter().any(|left| !left.is_empty()) {
                    if solved.left.iter().any(|left| !left.is_empty()) {
                        let zeros = solved.regular.iter().map(|(_, zero, _)| zero.clone());
                        followed.zeros.extend(zeros);
                    }
                    let before = left.take();
                    let (next, largest) =
                        run.follow(cells.len(), &mut solved, before, &state, &scales)?;
                    followed.largest = worse(followed.largest, largest);
                    left = Some(next);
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
                for (x, found) in places_of_shifts.iter().zip(&mut shifts_at) {
                    if *x > cell.cell.from && *x <= cell.cell.to {
                        let probes = cell.probes(cells.len(), run.carried, x);
                        *found = Some(shifts_from(probes.iter(), run.carried));
                    }
                }
                state = cell.end(cells.len(), run.carried);
                if let Repeat::At(from, fewest) = &repeat {
                    let points = [&cell.nodes[1..], &after].concat();
                    let from = (from, *fewest);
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
    // An error can fall below the rounding of others in one cell and grow again in a later one.
    if error_growth == ErrorGrowth::Tested && !(largest_loss(&state) <= LARGEST_OPEN) {
        if options.require_tested_growth {
            return Err(Error::Accuracy(
                "on the way errors fall below the rounding of binary64 numbers and grow again, so that the stated errors at the end would be made of rounding, and the options require tested ones: choose another way, or divide it and supply values with errors in between".into(),
            ));
        }
        error_growth = ErrorGrowth::BeyondBinary64;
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
        start_errors: match sum {
            true => StartErrors::SumOfModuli,
            false => StartErrors::Estimated,
        },
        growth: Vec::new(),
        start_digits: None,
        lost_digits: f64::from(run.lost_bits) * std::f64::consts::LOG10_2,
        reserve_digits,
        denominator_zeros: run.zeros.as_ref().map(|_| run.tested),
        close_poles,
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
    } else if report.close_poles.open() {
        report.target_met = false;
        report.shortfall = Some(Shortfall::ClosePoles);
    } else if report.error_growth != ErrorGrowth::Tested {
        // A repeat compares the values and does not see how errors grow.
        report.target_met = false;
        report.shortfall = Some(Shortfall::UntestedGrowth);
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
        shifts: given.map(|_| shifts_from(state.iter().map(|lane| &lane.probes), carried)),
        shifts_at: shifts_at
            .into_iter()
            .map(|found| found.expect("the cells cover the way"))
            .collect(),
    };
    Ok((result, largest_own, known, followed))
}
