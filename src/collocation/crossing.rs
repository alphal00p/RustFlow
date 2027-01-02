//! A way over a true threshold, with samples at real points alone.
//!
//! [`transport`](super::transport) refuses a way that meets a wall. If the wall is a threshold at
//! which the solutions are `A + (x - x0)^p B` with one known exponent `p` and regular `A` and
//! `B`, then the samples of the equations on both sides fix both parts, see
//! [`threshold`](super::solver::threshold), and nothing has to be known at complex points. The
//! caller states the exponent and on which side of the real points the solution is to be
//! continued.
//!
//! **What the samples show and what they do not:** with a wrong exponent, a wrong place or a
//! logarithm the two parts are not regular, the results from two sets of nodes differ and the
//! target is missed, which is an error. The side is not tested by anything: the other one gives
//! the values of another function.
use super::arithmetic::{Words, dispatch, words_for};
use super::grid::{Cell, Grid, free_points};
use super::planner::{LARGEST_RATE, LEAST_RATE, best_cell, restriction, wall_zeros};
use super::solver::threshold::{Passed, Test, Threshold, pass};
use super::solver::{Layout, worse};
use super::{
    CollocationOptions, ConnectionSource, ExactPoint, LaneBoundary, Line, LineConnection,
    SampleValues, Wall, plan, transport,
};
use crate::{Error, Result, RunContext};
use rug::{Complex, Float, Rational, ops::Pow};

/// A threshold on the way, and how the solution passes it.
#[derive(Clone, Debug, PartialEq)]
pub struct Crossing {
    /// Name of the wall.
    pub wall: String,
    /// The exponent `p` in every lane. Whole powers do not matter, see [`Self::order`].
    pub power: Vec<Rational>,
    /// The solution behaves at worst like `(x - x0)^(p - order)`. One more than needed costs
    /// about a digit, one too few is noticed: the target is missed.
    pub order: u32,
    /// Whether the form of the wall has a small positive imaginary part, as the square of a
    /// momentum has, or a negative one.
    pub above: bool,
    /// If the digits of the options are not reached, values with at least this many are given all
    /// the same, with `target_met: false` in the report and their errors. `None`: an error.
    pub least_digits: Option<u32>,
}

/// A wall that a way meets.
#[derive(Clone, Debug, PartialEq)]
pub struct Meeting {
    pub wall: String,
    /// The place on the way.
    pub at: Rational,
    /// Whether the form of the wall grows along the way.
    pub rising: bool,
    /// The nearest zero of another wall, by its distance from the place as part of the way.
    pub nearest: Option<(String, f64)>,
}

/// The values behind a threshold.
#[derive(Clone, Debug)]
pub struct Crossed {
    /// Its errors are estimates, see [`CrossingReport`].
    pub boundary: LaneBoundary,
    pub report: CrossingReport,
}

/// What a way over a threshold has taken and reached. All errors are relative to the largest
/// modulus of the value at the start of the cell and of both parts at its end.
#[derive(Clone, Debug, Default)]
pub struct CrossingReport {
    /// Place of the threshold on the way.
    pub at: f64,
    /// Ends of the cell with the threshold; the rest of the way was an ordinary transport.
    pub cell: (f64, f64),
    /// Samples in all, and those of them in the cell.
    pub samples: usize,
    pub points: usize,
    pub working_bits: u32,
    /// The most bits that a sample of the cell has stated as lost.
    pub lost_bits: u32,
    /// Largest difference between the solution with all nodes and two others with four less: one
    /// with samples that were made worse by 4 bits and by those that they state as lost, and, when
    /// that one meets the target, one with samples at other places. An estimate of the own error.
    pub own: f64,
    /// Largest error from those of the start.
    pub inherited: f64,
    /// What the tests contradict in the start of both parts, over the start values.
    pub misfit: f64,
    /// Smallest pivot of the conditions on these starts.
    pub pivot: f64,
    /// Largest share of the part with the exponent in a value at the end.
    pub second: f64,
    /// Blocks that needed a factorisation in long numbers.
    pub long_blocks: usize,
    /// Digits per point of the rule, without surfaces that are no walls.
    pub rate: f64,
    pub target_met: bool,
}

/// Points at which the equations of the cell are tested only.
const TESTS: usize = 4;
/// Nodes that the second solution has less.
const LESS: usize = 4;
/// Bits for what the conditions at the threshold lose.
const CONDITIONS: u32 = 24;
/// Parts of the way before and behind the threshold that are tried as cells of their own.
const PARTS: u32 = 8;
/// Digits per point to begin with: surfaces that are no walls make the rate of the rule too good.
const LIKELY_RATE: f64 = 0.4;
const ROUNDS: usize = 12;
/// Bits by which the samples of the second solution are worse than they are stated to be. Both
/// solutions have the same samples, so their difference would not show what these have wrong.
const WORSE: u32 = 4;
/// Points keep this distance from the threshold, as part of the cell: what a sample has wrong
/// grows with the square of the inverse distance.
const DISTANCE: (u32, u32) = (1, 256);
/// How far from the points `x` those of the solution at other places are: this times `x (1 - x)`.
const ELSEWHERE: (u32, u32) = (1, 512);
/// Digits that every further point has to win, besides one digit in all.
const LEAST_GAIN: f64 = 0.05;

/// The walls that the real way between two points meets, each at one place.
pub fn meetings(
    source: &dyn ConnectionSource,
    from: &ExactPoint,
    to: &ExactPoint,
) -> Result<Vec<Meeting>> {
    let line = Line {
        from: from.clone(),
        to: to.clone(),
    };
    line.validate()?;
    let mut found = vec![];
    for wall in source.walls() {
        if wall_zeros(std::slice::from_ref(wall), &line).is_err() {
            let (at, rising) = place(wall, &line)?;
            found.push(Meeting {
                wall: wall.name.clone(),
                at,
                rising,
                nearest: None,
            });
        }
    }
    for index in 0..found.len() {
        let at = found[index].at.to_f64();
        let mut nearest: Option<(String, f64)> = None;
        for wall in source
            .walls()
            .iter()
            .filter(|w| w.name != found[index].wall)
        {
            let zeros = match found.iter().find(|m| m.wall == wall.name) {
                Some(other) => vec![(other.at.to_f64(), 0.0)],
                None => wall_zeros(std::slice::from_ref(wall), &line)?,
            };
            for zero in zeros {
                let distance = (zero.0 - at).hypot(zero.1);
                if nearest.as_ref().is_none_or(|n| distance < n.1) {
                    nearest = Some((wall.name.clone(), distance));
                }
            }
        }
        found[index].nearest = nearest;
    }
    Ok(found)
}

/// Where a wall has its zero on a line, and whether its form grows there.
fn place(wall: &Wall, line: &Line) -> Result<(Rational, bool)> {
    let form = restriction(wall, line)?;
    let real = form.iter().all(|c| c.1.is_zero());
    let degree = form.iter().rposition(|c| !c.0.is_zero());
    if !real || degree != Some(1) {
        return Err(Error::Unsupported(format!(
            "the form of the wall {} is not real and linear on the way",
            wall.name
        )));
    }
    let number = |c: &symbolica::prelude::Rational| -> Result<Rational> {
        c.to_string()
            .parse()
            .map_err(|_| Error::InvalidInput(format!("wall {}: no number", wall.name)))
    };
    let (constant, slope) = (number(&form[0].0)?, number(&form[1].0)?);
    let at = Rational::from(-constant / &slope);
    if at <= 0 || at >= 1 {
        return Err(Error::InvalidInput(format!(
            "the way does not pass the wall {} between its ends",
            wall.name
        )));
    }
    Ok((at, slope > 0))
}

/// Carry `start` to `target` on a straight real way that passes one threshold.
pub fn cross(
    source: &dyn ConnectionSource,
    start: &LaneBoundary,
    target: &ExactPoint,
    crossing: &Crossing,
    options: &CollocationOptions,
    context: &RunContext,
) -> Result<Crossed> {
    options.validate()?;
    let invalid = |why: &str| Err(Error::InvalidInput(why.into()));
    let line = Line {
        from: start.point.clone(),
        to: target.clone(),
    };
    line.validate()?;
    if start.identity != source.identity() {
        return invalid("the start values belong to other equations or another basis");
    }
    let lanes = start.lanes.values.len();
    let n = source.dimension();
    if crossing.power.len() != lanes || start.values.len() != lanes || start.errors.len() != lanes {
        return invalid("every lane needs an exponent, values and errors");
    }
    if start.values.iter().any(|v| v.len() != n) || start.errors.iter().any(|e| e.len() != n) {
        return invalid("the start has another number of functions than the source");
    }
    if crossing.power.iter().any(Rational::is_integer) {
        return invalid("with a whole exponent both parts are the same: logarithms are not done");
    }
    if line
        .from
        .0
        .values()
        .chain(line.to.0.values())
        .any(|x| x.1 != 0)
    {
        return invalid("a way over a threshold goes from a real point to a real point");
    }
    let Some(wall) = source.walls().iter().find(|w| w.name == crossing.wall) else {
        return invalid("the source has no wall with the name of the threshold");
    };
    let (at, rising) = place(wall, &line)?;
    let others = source
        .walls()
        .iter()
        .filter(|w| w.name != wall.name)
        .cloned();
    let zeros = wall_zeros(&others.collect::<Vec<_>>(), &line)?;
    let (from, to) = ends(&at, &zeros, options);
    let (mut samples, mut start) = (0, start.clone());
    if from > 0 {
        let first = plan(source, &start, &line.at(&from), options)?;
        let first = transport(source, &start, &first, context)?;
        samples += first.report.samples;
        start = first.boundary;
    }
    let inner = Line {
        from: line.at(&from),
        to: line.at(&to),
    };
    let connection = source.on_line(&inner, &start.lanes)?;
    let width = Rational::from(&to - &from);
    let scaled = |x: f64| (x - from.to_f64()) / width.to_f64();
    let inside = zeros.iter().map(|z| (scaled(z.0), z.1 / width.to_f64()));
    let (cell, rate) = best_cell(Rational::new(), 1.into(), &inside.collect::<Vec<_>>());
    let way = Way {
        connection: &*connection,
        cell,
        rate: rate.min(LARGEST_RATE),
        at: Rational::from(&at - &from) / &width,
        above: crossing.above == rising,
        crossing,
        options,
        context,
    };
    let (mut boundary, mut report) = way.pass(&start)?;
    boundary.point = inner.to;
    samples += report.samples;
    if to < 1 {
        let last = plan(source, &boundary, target, options)?;
        let last = transport(source, &boundary, &last, context)?;
        samples += last.report.samples;
        boundary = last.boundary;
    }
    report.samples = samples;
    report.at = at.to_f64();
    report.cell = (from.to_f64(), to.to_f64());
    Ok(Crossed { boundary, report })
}

/// Ends of the cell with the threshold, such that the whole way needs the fewest points.
fn ends(at: &Rational, zeros: &[(f64, f64)], options: &CollocationOptions) -> (Rational, Rational) {
    let rate = |from: &Rational, to: &Rational, zeros: &[(f64, f64)]| {
        best_cell(from.clone(), to.clone(), zeros)
            .1
            .min(LARGEST_RATE)
    };
    let (zero, one) = (Rational::new(), Rational::from(1));
    if rate(&zero, &one, zeros) >= LEAST_RATE {
        return (zero, one);
    }
    let mut all = zeros.to_vec();
    all.push((at.to_f64(), 0.0));
    let digits = f64::from(options.digits + options.reserve_digits);
    let mut best = (f64::INFINITY, zero.clone(), one.clone());
    for a in 0..PARTS {
        for b in 0..PARTS {
            let from = Rational::from(at * a) / PARTS;
            let to = Rational::from(&one - Rational::from(&one - at) * b / PARTS);
            // Samples of the cell with the threshold serve two systems of equations, which cost
            // little: every point counts once. Each cell has points that only test.
            let mut cost = digits / rate(&from, &to, zeros) + 8.0;
            if a > 0 {
                cost += digits / rate(&zero, &from, &all) + 16.0;
            }
            if b > 0 {
                cost += digits / rate(&to, &one, &all) + 16.0;
            }
            if cost < best.0 {
                best = (cost, from, to);
            }
        }
    }
    (best.1, best.2)
}

/// Relative and absolute errors of `all` from another solution: the largest one over the scale,
/// the largest one from the start, and by lane and function.
fn compare(layout: &Layout, all: &Passed, other: &Passed, bits: u32) -> (f64, f64, Vec<Vec<f64>>) {
    let (mut own, mut inherited) = (0.0, 0.0);
    // By function, over the lanes: a single difference can be small by accident, so the functions
    // of a block, which have their errors together, get the largest one.
    let mut changes = vec![0.0; all.values.first().map_or(0, Vec::len)];
    for (lane, (values, others)) in all.values.iter().zip(&other.values).enumerate() {
        for (c, (value, other)) in values.iter().zip(others).enumerate() {
            let scale = all.scale[lane][c];
            if scale > 0.0 {
                let change = Complex::with_val(bits, value - other);
                let change = Float::with_val(64, change.abs_ref()).to_f64();
                changes[c] = worse(changes[c], change / scale);
                inherited = worse(inherited, all.inherited[lane][c] / scale);
            }
        }
    }
    for block in &layout.blocks {
        let largest = block
            .components
            .iter()
            .map(|&c| changes[c])
            .fold(0.0, worse);
        block.components.iter().for_each(|&c| changes[c] = largest);
        own = worse(own, largest);
    }
    let errors = all
        .scale
        .iter()
        .zip(&all.inherited)
        .map(|(scale, inherited)| {
            let of = scale.iter().zip(inherited).zip(&changes);
            of.map(|((scale, inherited), change)| change * scale + inherited)
                .collect()
        });
    (own, inherited, errors.collect())
}

/// Samples at one point, with the further entries of the second part.
struct Taken {
    x: Rational,
    lost: u32,
    values: SampleValues,
    /// The same with the errors of [`WORSE`].
    spoiled: SampleValues,
}

struct Way<'a> {
    connection: &'a dyn LineConnection,
    cell: Cell,
    rate: f64,
    /// Place of the threshold in the cell, from 0 to 1.
    at: Rational,
    /// Whether the parameter of the way has a small positive imaginary part.
    above: bool,
    crossing: &'a Crossing,
    options: &'a CollocationOptions,
    context: &'a RunContext,
}

impl Way<'_> {
    fn pass(&self, start: &LaneBoundary) -> Result<(LaneBoundary, CrossingReport)> {
        let options = self.options;
        let pattern = self.connection.pattern();
        let first = Layout::new(pattern);
        // The second part has further entries of its own on the diagonal.
        let mut second = Layout::new(pattern);
        let entries = pattern.entries().len();
        for block in &mut second.blocks {
            for (row, &component) in block.components.iter().enumerate() {
                let own = entries + component;
                match block.inside.iter_mut().find(|e| e.0 == row && e.1 == row) {
                    Some(entry) => entry.2 = own,
                    None => block.inside.push((row, row, own)),
                }
            }
            block.inside.sort_unstable();
        }
        let digits = f64::from(options.digits);
        let target = 10_f64.powf(-digits);
        let need = digits + 3.0;
        let mut count = (need / self.rate.min(LIKELY_RATE)).ceil() as usize + LESS + TESTS;
        count = count.min(options.max_points).max(2 * (LESS + TESTS));
        let mut bits = options.bits() + CONDITIONS;
        // Samples at the places of the way and at other ones, for a solution that has nothing in
        // common with the first but the equations.
        let mut samples: Vec<Taken> = vec![];
        let mut others: Vec<Taken> = vec![];
        let mut taken = 0;
        let mut rounds: Vec<(usize, f64)> = vec![];
        for _ in 0..ROUNDS {
            self.context.cancellation.check()?;
            let words = words_for(bits).ok_or_else(|| {
                Error::Accuracy(format!(
                    "the way over the wall {} needs more than 1024 bits",
                    self.crossing.wall
                ))
            })?;
            let suited = self.connection.suited_bits(bits, 64 * words as u32);
            bits = suited.clamp(bits, 64 * words as u32);
            if samples
                .first()
                .is_some_and(|s| s.values.words() * 64 < bits as usize)
            {
                samples.clear();
                others.clear();
            }
            let mut points = free_points(&self.cell, count);
            self.keep_away(&mut points);
            if points.len() < count {
                return Err(Error::Limit("the cell has no room for more points".into()));
            }
            let new = points[samples.len()..].to_vec();
            taken += new.len();
            samples.extend(self.samples(new, bits, start)?);
            let all = self.solve(
                &first,
                &second,
                &samples,
                samples.len() - TESTS,
                bits,
                start,
                false,
            )?;
            let less = self.solve(
                &first,
                &second,
                &samples,
                samples.len() - TESTS - LESS,
                bits,
                start,
                true,
            )?;
            let (mut own, mut inherited, mut errors) = compare(&first, &all, &less, bits);
            let mut apart =
                |own: &mut f64, inherited: &mut f64, errors: &mut Vec<Vec<f64>>| -> Result<()> {
                    let mut places = points.clone();
                    places.iter_mut().filter(|x| **x != 1).for_each(|x| {
                        let step = Rational::from(1 - &*x) * &*x * Rational::from(ELSEWHERE);
                        *x += step;
                    });
                    self.keep_away(&mut places);
                    let new = places[others.len()..].to_vec();
                    taken += new.len();
                    others.extend(self.samples(new, bits, start)?);
                    let other = self.solve(
                        &first,
                        &second,
                        &others,
                        count - TESTS - LESS,
                        bits,
                        start,
                        false,
                    )?;
                    let second_way = compare(&first, &all, &other, bits);
                    *own = worse(*own, second_way.0);
                    *inherited = worse(*inherited, second_way.1);
                    for (error, other) in errors
                        .iter_mut()
                        .flatten()
                        .zip(second_way.2.iter().flatten())
                    {
                        *error = worse(*error, *other);
                    }
                    Ok(())
                };
            let tested = own <= target;
            if tested {
                apart(&mut own, &mut inherited, &mut errors)?;
            }
            let missing = (own / target).log10().clamp(0.0, 400.0);
            // The error falls with the points, but not evenly: what counts is the gain since the
            // last round with a fifth less points. Without one more bits are tried once.
            let gained = |from: f64| (from / own).log10();
            let tried = rounds.last().is_some_and(|r: &(usize, f64)| r.0 == count);
            let mut rate = self.rate.min(0.5);
            let mut stuck = false;
            if let Some(&(points, from)) = rounds.iter().rfind(|r| 5 * r.0 <= 4 * count) {
                let more = (count - points) as f64;
                stuck = !(gained(from) > 1.0 + LEAST_GAIN * more);
                if !stuck {
                    rate = rate.min(gained(from) / more);
                }
            }
            let last = if stuck {
                tried
            } else {
                count >= options.max_points
            };
            let least = self
                .crossing
                .least_digits
                .map(|digits| 10_f64.powf(-f64::from(digits)));
            let enough =
                |own: f64| own <= target || last && least.is_some_and(|least| own <= least);
            if !tested && enough(own) {
                apart(&mut own, &mut inherited, &mut errors)?;
            }
            let report = CrossingReport {
                samples: taken,
                points: count,
                working_bits: bits,
                lost_bits: samples.iter().map(|s| s.lost).max().unwrap_or(0),
                own,
                inherited,
                misfit: all.misfit,
                pivot: all.pivot,
                second: all.second,
                long_blocks: all.long_blocks,
                rate: self.rate,
                target_met: own <= target,
                ..Default::default()
            };
            if enough(own) {
                let boundary = LaneBoundary {
                    values: all.values,
                    errors,
                    ..start.clone()
                };
                return Ok((boundary, report));
            }
            if last {
                return Err(self.missed(&report));
            }
            rounds.push((count, own));
            if stuck {
                bits += (missing * std::f64::consts::LOG2_10) as u32 + 16;
            } else {
                let add = (missing / rate).ceil().max(6.0) as usize;
                count = (count + add.min(count / 2)).min(options.max_points);
            }
        }
        Err(Error::Accuracy(format!(
            "the way over the wall {} does not settle",
            self.crossing.wall
        )))
    }

    fn missed(&self, report: &CrossingReport) -> Error {
        Error::Accuracy(format!(
            "with {} points in {} bits the two parts of the solution at the wall {} are good to {:.1e} only, not to {} digits: another singular surface of one part lies near, or the exponent or its order is wrong",
            report.points, report.working_bits, self.crossing.wall, report.own, self.options.digits
        ))
    }

    /// Move points that are too near to the threshold, always to the same place.
    fn keep_away(&self, points: &mut [Rational]) {
        let least = Rational::from(DISTANCE);
        for x in points.iter_mut().filter(|x| **x != 1) {
            let distance = Rational::from(&*x - &self.at);
            if Rational::from(distance.abs_ref()) < least {
                let moved = match distance > 0 {
                    true => Rational::from(&self.at + &least),
                    false => Rational::from(&self.at - &least),
                };
                if moved > 0 && moved < 1 {
                    *x = moved;
                }
            }
        }
    }

    /// Samples with the further entries of the second part.
    fn samples(
        &self,
        points: Vec<Rational>,
        bits: u32,
        start: &LaneBoundary,
    ) -> Result<Vec<Taken>> {
        let pattern = self.connection.pattern();
        let (entries, lanes) = (pattern.entries().len(), start.lanes.values.len());
        let mut diagonal = vec![None; pattern.dimension()];
        for (entry, &(row, column)) in pattern.entries().iter().enumerate() {
            if row == column {
                diagonal[row as usize] = Some(entry);
            }
        }
        let words = words_for(bits).expect("tested before");
        let mut out = vec![];
        for asked in points.chunks(32) {
            let mut places = asked.to_vec();
            let mut missing = (0..places.len()).collect::<Vec<_>>();
            let mut found = places.iter().map(|_| None).collect::<Vec<_>>();
            for round in 0..8_u32 {
                let at = missing
                    .iter()
                    .map(|&i| places[i].clone())
                    .collect::<Vec<_>>();
                let new = at.iter().map(|_| SampleValues::new(entries, lanes, bits));
                let mut values = new.collect::<Result<Vec<_>>>()?;
                let threads = self.options.threads;
                let reports =
                    self.connection
                        .sample_many(&at, bits, threads, self.context, &mut values)?;
                let mut poles = vec![];
                for ((&index, values), report) in missing.iter().zip(values).zip(reports) {
                    if report.pole && places[index] == 1 {
                        return Err(Error::Unsupported(
                            "the matrix has a pole at the end of the way".into(),
                        ));
                    }
                    if report.pole || places[index] == self.at {
                        poles.push(index);
                        continue;
                    }
                    values.check(entries, lanes, bits)?;
                    if values.imaginary.is_some() {
                        return Err(Error::Unsupported(
                            "the matrix is not real on the way".into(),
                        ));
                    }
                    found[index] = Some((values, report.lost_bits));
                }
                missing = poles;
                if missing.is_empty() {
                    break;
                }
                for &index in &missing {
                    places[index] *= Rational::from(1) - (Rational::from(round + 1) >> 24u32);
                }
            }
            for (x, sample) in places.into_iter().zip(found) {
                let Some(sample) = sample else {
                    return Err(Error::Numerical(
                        "a pole at every place tried near a point".into(),
                    ));
                };
                let (sample, lost) = sample;
                let sample = sample.resized(words).real;
                let distance = Rational::from(&x - &self.at);
                let whole = |sample: &Words| {
                    let mut real = Words::new(words, (entries + pattern.dimension()) * lanes);
                    for index in 0..entries * lanes {
                        real.copy(index, sample, index);
                    }
                    for (c, entry) in diagonal.iter().enumerate() {
                        for lane in 0..lanes {
                            let pole = Rational::from(&self.power(lane) / &distance);
                            let mut value = Float::with_val(64 * words as u32, -pole);
                            if let Some(entry) = entry {
                                value += sample.float(entry * lanes + lane);
                            }
                            real.set((entries + c) * lanes + lane, &value);
                        }
                    }
                    let written = vec![true; real.len()];
                    SampleValues {
                        lanes,
                        written,
                        real,
                        imaginary: None,
                    }
                };
                let values = whole(&sample);
                // One bit of every number turned over: an error of random sign.
                let place = bits.saturating_sub(lost.saturating_add(WORSE)).max(2) as usize;
                let mut spoiled = sample;
                for index in (0..entries * lanes)
                    .filter(|&i| !spoiled.is_zero(i))
                    .collect::<Vec<_>>()
                {
                    spoiled.spoil(index, words - 1 - place / 64, 63 - place as u32 % 64);
                }
                let spoiled = whole(&spoiled);
                out.push(Taken {
                    x,
                    lost,
                    values,
                    spoiled,
                });
            }
        }
        Ok(out)
    }

    fn power(&self, lane: usize) -> Rational {
        Rational::from(&self.crossing.power[lane] - self.crossing.order)
    }

    #[allow(clippy::too_many_arguments)]
    /// The solution with the first `nodes` samples as nodes and the next ones as tests.
    fn solve(
        &self,
        first: &Layout,
        second: &Layout,
        samples: &[Taken],
        nodes: usize,
        bits: u32,
        start: &LaneBoundary,
        spoiled: bool,
    ) -> Result<Passed> {
        let words = words_for(bits).expect("tested before");
        let mut places = vec![Rational::new()];
        places.extend(samples[..nodes].iter().map(|s| s.x.clone()));
        fn either(taken: &Taken, spoiled: bool) -> &SampleValues {
            if spoiled {
                &taken.spoiled
            } else {
                &taken.values
            }
        }
        let grid = Grid::new(&self.cell, &places, words);
        let row = |values: &[Float]| {
            let mut row = Words::new(words, values.len());
            for (index, value) in values.iter().enumerate() {
                row.set(index, value);
            }
            row
        };
        let tests = samples[nodes..nodes + TESTS].iter().map(|taken| {
            let (values, derivatives) = grid.between(&self.cell, &taken.x);
            Test {
                sample: either(taken, spoiled),
                values: row(&values),
                derivatives: row(&derivatives),
            }
        });
        let tests = tests.collect::<Vec<_>>();
        let long = bits + 64;
        let powers = (0..start.lanes.values.len()).map(|lane| {
            let power = Float::with_val(long, self.power(lane));
            let of = |x: Rational| Float::with_val(long, x).pow(&power);
            // From behind the threshold to before it, `x - x0` turns by half a circle.
            let angle = Float::with_val(long, rug::float::Constant::Pi) * &power;
            let (sin, cos) = angle.sin_cos(Float::new(long));
            let phase = Complex::with_val(long, (cos, if self.above { -sin } else { sin }));
            (of(self.at.clone()), of(Rational::from(1 - &self.at)), phase)
        });
        let powers = powers.collect::<Vec<_>>();
        let nodes = samples[..nodes]
            .iter()
            .map(|s| either(s, spoiled))
            .collect::<Vec<_>>();
        let problem = Threshold {
            grid: &grid,
            layouts: [first, second],
            samples: &nodes,
            tests: &tests,
            bits,
            start: &start.values,
            errors: &start.errors,
            powers: &powers,
            context: self.context,
        };
        dispatch!(words, pass(&problem))
    }
}
