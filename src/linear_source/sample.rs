//! The matrix on one line, and rows for given linear combinations at one point.
use super::coefficient::{Coefficient, OnLine, evaluate};
use super::complex::ComplexLine;
use super::lengths::{MOST, Plan, Rounded, Values, agreement, bits_of, limbs_for, rounded};
use super::limbs::{LANES, LIMB_BITS};
use super::loss::{IN_HAND, Lengths, MARGIN, Unknown, first_limbs, needed, worst};
use super::program::{Program, Target};
use super::surfaces::SurfaceOnLine;
use super::witness::point;
use super::{Random, SystemSource};
use crate::collocation::{
    BlockPattern, ConnectionSource, ExactPoint, LaneSet, Line, LineConnection, SampleReport,
    SampleValues, Wall, at_point, denominator_zeros, parallel,
};
use crate::{Error, Result, RunContext};
use rug::{Float, Rational};
use std::collections::BTreeMap;
use std::sync::{Mutex, OnceLock, PoisonError};

/// The most bits that a request may ask for.
const MOST_BITS: u32 = 1 << 20;
/// Points at which the loss is measured to guess the lengths for a line, in the
/// middle and near both ends. The others of a list are used if there is a pole at
/// the first.
const POINTS: [[(u32, u32); 3]; 3] = [
    [(377, 610), (144, 377), (1597, 1974)],
    [(1, 300), (2, 377), (5, 987)],
    [(299, 300), (375, 377), (982, 987)],
];

const POLE: SampleReport = SampleReport {
    lost_bits: 0,
    pole: true,
};

/// A linear combination of unknowns: every unknown with one factor for all
/// lanes, or with one for each.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Word(pub Vec<(u32, Vec<Rational>)>);

/// A word in terms of the free unknowns.
#[derive(Clone, Debug, PartialEq)]
pub struct LaneRow {
    /// `values[free][lane]`.
    pub values: Vec<Vec<Float>>,
}

/// The matrix of a [`SystemSource`] on one line.
pub(super) struct SystemLine<'a> {
    source: &'a SystemSource,
    pub plan: Plan<'a>,
    /// For two, four or eight points together, if their lanes fill one vector: the plan
    /// with all these lanes, and the entries that vanish.
    wide: Option<(Plan<'a>, Vec<bool>)>,
    /// The coefficients that depend on the point.
    moving: Vec<(u32, OnLine)>,
    /// The coefficients of the derivatives: sums of quotients.
    derived: Vec<(u32, Vec<(OnLine, OnLine)>)>,
    /// Entries that vanish at every point, for all lanes of the first entry, then
    /// of the next.
    pub(super) zero: Vec<bool>,
    /// Why there are no samples: a pivot vanishes at every point in some lane.
    special: Option<String>,
    /// The line, for the singular surfaces.
    way: (Vec<Rational>, Vec<Rational>),
    /// The singular surfaces with a formula on the line, if the source knows them.
    surfaces: Option<Vec<SurfaceOnLine>>,
    /// The losses from which the lengths are guessed.
    guess: OnceLock<std::result::Result<Guess, String>>,
}

/// Losses at points of a line in the order of the points.
#[derive(Clone, Debug)]
struct Guess(Vec<(f64, u32)>);

/// Bits by which the loss at other points is above the largest guess as a rule.
const SPREAD: u32 = 8;

impl Guess {
    /// Bits beyond the guess at one point. A length that is too short costs a second
    /// replay, one that is too long a quarter of one.
    const RESERVE: u32 = 4;

    /// The loss in the middle of the measured ones.
    fn usual(&self) -> u32 {
        let mut losses: Vec<u32> = self.0.iter().map(|x| x.1).collect();
        losses.sort_unstable();
        losses[losses.len() / 2]
    }

    /// The largest of the measured ones.
    fn largest(&self) -> u32 {
        self.0.iter().map(|x| x.1).max().unwrap_or(0)
    }

    /// The loss at a point: on straight lines between the measured ones.
    fn at(&self, x: f64) -> u32 {
        let after = self.0.partition_point(|point| point.0 < x);
        let loss = |index: usize| f64::from(self.0[index].1);
        let guess = if after == 0 {
            loss(0)
        } else if after == self.0.len() {
            loss(after - 1)
        } else {
            let (from, to) = (self.0[after - 1].0, self.0[after].0);
            let part = (x - from) / (to - from);
            loss(after - 1) + part * (loss(after) - loss(after - 1))
        };
        guess.ceil() as u32 + Self::RESERVE
    }
}

/// Refuse a number of bits beyond any use.
fn check_bits(bits: u32) -> Result<()> {
    if bits > MOST_BITS {
        return Err(Error::Limit(format!(
            "a linear system gives at most {MOST_BITS} bits, not {bits}"
        )));
    }
    Ok(())
}

impl SystemSource {
    /// Start and step of a line in the order of the variables.
    pub(super) fn way(&self, line: &Line) -> Result<(Vec<Rational>, Vec<Rational>)> {
        let (mut from, mut step) = (vec![], vec![]);
        for variable in &self.variables {
            let missing = || Error::InvalidInput(format!("a point has no value for {variable}"));
            let start = line.from.0.get(variable).ok_or_else(missing)?;
            let end = line.to.0.get(variable).ok_or_else(missing)?;
            if start.1 != 0 || end.1 != 0 {
                return Err(Error::Unsupported(
                    "words and relations of a linear system are formed at real points only".into(),
                ));
            }
            from.push(start.0.clone());
            step.push(Rational::from(&end.0 - &start.0));
        }
        Ok((from, step))
    }

    fn check_lanes(&self, lanes: &LaneSet) -> Result<()> {
        if lanes.parameter != self.parameter || lanes.values.is_empty() {
            return Err(Error::InvalidInput(format!(
                "the lanes must be values of {}",
                self.parameter
            )));
        }
        Ok(())
    }

    fn plan<'a>(
        &self,
        program: &'a Program,
        coefficients: &[OnLine],
        lanes: usize,
        numbers: usize,
    ) -> Plan<'a> {
        let fixed = |(number, on_line): (usize, &OnLine)| {
            let first =
                |polynomial: &Vec<Rational>| polynomial.first().cloned().unwrap_or_default();
            on_line
                .is_fixed()
                .then(|| (number as u32, on_line.0.iter().map(first).collect()))
        };
        let fixed = coefficients.iter().enumerate().filter_map(fixed).collect();
        Plan::new(program, fixed, lanes, numbers)
    }

    /// The target of a word. Its factors get the numbers from `next` on and go
    /// to `numbers`. The error says why the word cannot be reduced.
    fn target(
        &self,
        word: &Word,
        columns: &std::collections::HashMap<u32, u32>,
        lanes: usize,
        next: usize,
        numbers: &mut Values,
    ) -> Result<Target> {
        let kept = |unknown: u32| {
            Error::InvalidInput(format!(
                "the record did not keep unknown {unknown} for words"
            ))
        };
        let (mut terms, mut factors) = (vec![], vec![]);
        for (unknown, values) in &word.0 {
            let column = *columns.get(unknown).ok_or_else(|| kept(*unknown))?;
            if values.len() != 1 && values.len() != lanes {
                return Err(Error::InvalidInput(
                    "a word needs one factor for all lanes or one for each".into(),
                ));
            }
            let number = (next + numbers.len() + factors.len()) as u32;
            factors.push((number, values.clone()));
            terms.push((column, number));
        }
        let target = self.stored.program.reduction(terms);
        let target = target.map_err(|column| kept(self.stored.unknowns[column as usize]))?;
        numbers.extend(factors);
        Ok(target)
    }

    /// Rows for `words` in terms of the free unknowns at one point, good to
    /// `bits` bits relative to every value: what the elimination gives for the
    /// coefficients of an amplitude, for example. The words may contain the free
    /// unknowns, those named in [`RecordOptions::words`](super::RecordOptions)
    /// and all that they need.
    ///
    /// A word need not reduce term by term. What the equations leave of its
    /// unknowns may contain [others](super::RecordReport::open) than the free
    /// ones if these cancel in the word. This is decided modulo a prime with the
    /// exact numbers of the point, the lane and the word, for every lane; so the
    /// factors must be exact, a rounded one does not cancel. The same replay
    /// controls that the record left out nothing that the words need.
    ///
    /// The result has one item for every word, in the same order: its row, or
    /// the reason why this word is refused. The other words do not suffer.
    pub fn reduce_words(
        &self,
        at: &ExactPoint,
        lanes: &LaneSet,
        words: &[Word],
        bits: u32,
    ) -> Result<Vec<Result<LaneRow>>> {
        self.check_lanes(lanes)?;
        check_bits(bits)?;
        let line = Line {
            from: at.clone(),
            to: at.clone(),
        };
        let (from, step) = self.way(&line)?;
        let stored = &self.stored;
        let known = &stored.unknowns[..stored.program.known()];
        let columns = known.iter().copied().zip(0..).collect();
        let (start, count) = (stored.coefficients.len(), lanes.values.len());
        // The numbers of the words are values that belong to the point.
        let mut numbers = vec![];
        let mut targets: Vec<Result<Target>> = words
            .iter()
            .map(|word| self.target(word, &columns, count, start, &mut numbers))
            .collect();
        let good = |targets: &[Result<Target>]| -> Vec<Target> {
            targets.iter().flatten().cloned().collect()
        };
        let coefficients: Vec<OnLine> = stored
            .coefficients
            .iter()
            .map(|coefficient| coefficient.on_line(&from, &step, &lanes.values))
            .collect();
        let all = start + numbers.len();

        // Which columns stay, exactly.
        let program = stored.program.with_targets(&good(&targets));
        let plan = self.plan(&program, &coefficients, count, all);
        let random = Random::new(stored.seed);
        let mut exact = vec![];
        for lane in 0..count {
            let here = plan.exact(lane, &numbers, Some(&random));
            let here = here.ok_or_else(super::unlucky)?;
            if let Some(row) = here.zero_pivot {
                let why = self.no_pivot(row, "at the point", &lanes.values[lane]);
                return Err(Error::Numerical(why));
            }
            if !here.complete {
                return Err(Error::Numerical(
                    "the record does not reproduce the words modulo a prime".into(),
                ));
            }
            exact.push(here.zero);
        }
        let (mut next, mut zero) = (0.., vec![]);
        let open = stored.program.pivots + stored.program.free;
        for result in &mut targets {
            let Ok(target) = result else { continue };
            let mut own = vec![];
            target.entries.retain(|_| {
                let entry = next.next().expect("a counter has no end");
                let lanes = exact.iter().map(|zero: &Vec<bool>| zero[entry]);
                let stays = lanes.clone().any(|zero| !zero);
                own.extend(lanes.filter(|_| stays));
                stays
            });
            if let Some(&column) = target
                .entries
                .last()
                .filter(|&&column| column as usize >= open)
            {
                *result = Err(Error::Reduction(format!(
                    "the equations do not reduce the word to the free unknowns, unknown {} stays",
                    stored.unknowns[column as usize]
                )));
            } else {
                zero.extend(own);
            }
        }

        let program = stored.program.with_targets(&good(&targets));
        let mut plan = self.plan(&program, &coefficients, count, all);
        // No row is used for other bits. The rows with random changes shall be others then.
        plan.bits = bits;
        let settled = plan.settle(&numbers, &zero, bits, Lengths::new(bits, 0), None);
        let settled = settled.map_err(|unknown| match unknown {
            Unknown::Pivot(_) => Error::Accuracy(
                "the point is too close to one where a pivot of the elimination vanishes".into(),
            ),
            Unknown::Entry(_, lane) => Error::Accuracy(format!(
                "a factor of a word is not zero, but too far below the other numbers of the \
                 elimination for {} = {}",
                lanes.parameter, lanes.values[lane]
            )),
        })?;
        let values = settled.values;
        let mut values = values.chunks(count);
        let mut row = |target: Target| {
            let mut row = vec![vec![Float::new(LIMB_BITS); count]; stored.program.free];
            for (column, values) in target.entries.iter().zip(&mut values) {
                row[*column as usize - stored.program.pivots] = values.to_vec();
            }
            LaneRow { values: row }
        };
        Ok(targets
            .into_iter()
            .map(|target| target.map(&mut row))
            .collect())
    }

    pub(super) fn line<'a>(&'a self, line: &Line, lanes: &LaneSet) -> Result<SystemLine<'a>> {
        self.check_lanes(lanes)?;
        let (from, step) = self.way(line)?;
        let mut line = self.line_of(&self.stored.program, &from, &step, &step, lanes)?;
        if let Some(surfaces) = &self.surfaces {
            line.surfaces = Some(surfaces.on_line(&from, &step)?);
        }
        self.control_on_way(&from, &step, &self.somewhere(), &lanes.values[0])?;
        Ok(line)
    }

    /// A random point of a line. Exact statements there hold on the whole line.
    fn somewhere(&self) -> Rational {
        let random = Random::new(self.stored.seed);
        Rational::from((random.integer(&[5]) >> 2 | 1, 1_u64 << 62))
    }

    /// The line `from + x step` with the targets of `program`, and derivatives in some
    /// `direction`.
    pub(super) fn line_of<'a>(
        &'a self,
        program: &'a Program,
        from: &[Rational],
        step: &[Rational],
        direction: &[Rational],
        lanes: &LaneSet,
    ) -> Result<SystemLine<'a>> {
        let stored = &self.stored;
        let on_line = |coefficient: &Coefficient| coefficient.on_line(from, step, &lanes.values);
        let coefficients: Vec<OnLine> = stored.coefficients.iter().map(on_line).collect();
        let first = stored.coefficients.len() as u32;
        let derived = (first..).zip(&stored.derived).map(|(number, terms)| {
            let mut sums = std::collections::BTreeMap::<u32, OnLine>::new();
            for &(variable, numerator, denominator) in terms {
                let sum = sums.entry(denominator).or_insert(OnLine(vec![vec![]]));
                sum.add(
                    &direction[variable as usize],
                    &coefficients[numerator as usize],
                );
            }
            let quotient = |(denominator, numerator): (u32, OnLine)| {
                (numerator, coefficients[denominator as usize].clone())
            };
            (number, sums.into_iter().map(quotient).collect())
        });
        let derived: Vec<_> = derived.collect();
        let numbers = coefficients.len() + derived.len();
        let plan = self.plan(program, &coefficients, lanes.values.len(), numbers);
        let mut line = SystemLine {
            source: self,
            plan,
            wide: None,
            moving: (0..)
                .zip(coefficients)
                .filter(|(_, on_line)| !on_line.is_fixed())
                .collect(),
            derived,
            zero: vec![],
            special: None,
            way: (from.to_vec(), step.to_vec()),
            surfaces: None,
            guess: OnceLock::new(),
        };
        let values = line.values(&self.somewhere()).ok_or_else(|| {
            Error::InvalidInput(
                "a denominator of the derivatives vanishes on the whole line".into(),
            )
        })?;
        let mut zero = vec![];
        let exact = line.plan.exact_lanes(&values);
        for (lane, (value, exact)) in lanes.values.iter().zip(exact).enumerate() {
            let exact = exact.ok_or_else(super::unlucky)?;
            if let Some(row) = exact.zero_pivot {
                let why = self.no_pivot(row, "on the whole line", value);
                if lane == 0 {
                    // Neither can the record be controlled on this line.
                    return Err(Error::Numerical(why));
                }
                line.special.get_or_insert(why);
            }
            zero.push(exact.zero);
        }
        let entries = 0..line.plan.entries();
        line.zero = entries
            .flat_map(|entry| zero.iter().map(move |lane| lane[entry]))
            .collect();
        let together = line.plan.points_together();
        if line.plan.lanes < LANES && line.plan.lanes * together == LANES {
            let fixed = vec![&line.plan.fixed; together];
            let fixed = side_by_side(&fixed, line.plan.lanes);
            let mut plan = Plan::new(program, fixed, LANES, numbers);
            plan.period = line.plan.lanes;
            let entries = line.zero.chunks(line.plan.lanes);
            let zero = entries.flat_map(|lanes| lanes.repeat(together)).collect();
            line.wide = Some((plan, zero));
        }
        Ok(line)
    }

    /// The message for a pivot that vanishes, by its row in the program.
    fn no_pivot(&self, row: usize, place: &str, lane: &Rational) -> String {
        let lane = format!(" for {} = {lane}", self.parameter);
        format!(
            "the elimination divides by a number that vanishes {place}{lane}, the pivot of unknown \
             {}: the record is good, but not there; leave this value of the parameter out, go \
             another way, or record the equations in another order",
            self.stored.unknowns[row]
        )
    }
}

/// The values of a few points as those of one with the lanes of all.
fn side_by_side(points: &[&Values], lanes: usize) -> Values {
    let all = |index: usize| {
        let values = points.iter().flat_map(|values| {
            let values = &values[index].1;
            (0..lanes).map(move |lane| values[lane.min(values.len() - 1)].clone())
        });
        (points[0][index].0, values.collect())
    };
    (0..points[0].len()).map(all).collect()
}

impl SystemLine<'_> {
    /// [`Plan::settle_at_once`] for one point.
    fn at_once(
        &self,
        at: &Values,
        bits: u32,
        guess: u32,
        out: &mut SampleValues,
    ) -> Option<(usize, (u32, usize))> {
        if self.wide.is_none() {
            return self.plan.settle_at_once(at, &self.zero, bits, guess, out);
        }
        let mut limbs = first_limbs(bits, guess);
        loop {
            let losses = self.side_by_side(&[at], limbs, &mut [&mut *out])?;
            let needed = needed(bits, losses[0].0);
            if needed <= limbs {
                return Some((limbs, losses[0]));
            }
            limbs = needed;
        }
    }

    /// One replay for a few points whose lanes fill one vector: the largest loss of every point
    /// with its lane. The numbers of a point do not depend on the others.
    fn side_by_side(
        &self,
        at: &[&Values],
        limbs: usize,
        out: &mut [&mut SampleValues],
    ) -> Option<Vec<(u32, usize)>> {
        let (plan, zero) = self.wide.as_ref()?;
        let lanes = self.plan.lanes;
        // Places that stay free repeat the last point.
        let points: Vec<&Values> = (0..LANES / lanes)
            .map(|k| at[k.min(at.len() - 1)])
            .collect();
        let mut all = out[0].with_lanes(LANES);
        let values = side_by_side(&points, lanes);
        let losses = plan.settle_with(limbs, &values, zero, &mut all)?;
        for (point, out) in out.iter_mut().enumerate() {
            out.take_lanes(&all, point * lanes);
        }
        Some(losses.chunks(lanes).take(at.len()).map(worst).collect())
    }

    /// Exact values of everything that depends on the point; `None` at a zero of
    /// a denominator.
    pub(super) fn values(&self, x: &Rational) -> Option<Values> {
        let mut out: Values = vec![];
        for (number, on_line) in &self.moving {
            let lanes = on_line.0.iter();
            out.push((*number, lanes.map(|lane| evaluate(lane, x)).collect()));
        }
        let mut quotients = std::collections::HashMap::<&OnLine, Vec<Rational>>::new();
        for (number, terms) in &self.derived {
            let mut sum = vec![Rational::new()];
            for (numerator, denominator) in terms {
                if !quotients.contains_key(denominator) {
                    let lanes = denominator.0.iter().map(|lane| evaluate(lane, x));
                    let values: Vec<Rational> = lanes.collect();
                    if values.iter().any(|value| *value == 0) {
                        return None;
                    }
                    quotients.insert(denominator, values);
                }
                let denominators = &quotients[denominator];
                let lanes = numerator.0.len().max(denominators.len());
                if sum.len() < lanes {
                    sum.resize(lanes.max(self.plan.lanes), sum[0].clone());
                }
                for (lane, sum) in sum.iter_mut().enumerate() {
                    let numerator = evaluate(numerator.lane(lane), x);
                    *sum += numerator / &denominators[lane.min(denominators.len() - 1)];
                }
            }
            out.push((*number, sum));
        }
        Some(out)
    }

    /// The loss at points of the line that do not depend on the samples. It serves to
    /// guess lengths and is no statement on any sample.
    ///
    /// At the first of them one lane is also computed with ordinary numbers: a fault
    /// of the arithmetic with limbs, which its own lengths may share, is seen.
    fn guess(&self) -> Result<Guess> {
        if let Some(why) = &self.special {
            return Err(Error::Numerical(why.clone()));
        }
        let guess = self.guess.get_or_init(|| {
            let mut found: Vec<(f64, u32)> = vec![];
            let mut why = "the matrix has a pole at every point that was tried on this line".into();
            for points in POINTS {
                for point in points {
                    let Some(at) = self.values(&Rational::from(point)) else {
                        continue;
                    };
                    let x = Rational::from(point).to_f64();
                    if let Some(loss) = self.loss_at_once(&at, found.is_empty()) {
                        found.push((x, loss.map_err(str::to_owned)?));
                        break;
                    }
                    let guess = Lengths::new(0, 0);
                    let settled = match self.plan.settle(&at, &self.zero, 0, guess, None) {
                        Err(Unknown::Pivot(_)) => continue,
                        Err(Unknown::Entry(entry, lane)) => {
                            why = self.too_small(entry, lane);
                            continue;
                        }
                        Ok(settled) => settled,
                    };
                    if found.is_empty() && settled.limbs <= MOST {
                        let (limbs, lane) = (settled.limbs, settled.loss.1);
                        let other = self.plan.second_opinion(limbs, lane, &rounded(&at, limbs));
                        let values = settled.values.iter().skip(lane).step_by(self.plan.lanes);
                        let mut pairs = values.zip(&other).filter(|pair| !pair.0.is_zero());
                        if pairs.any(|(value, other)| agreement(value, other) < settled.good) {
                            return Err("two ways to compute the matrix do not agree".into());
                        }
                    }
                    found.push((x, settled.guess));
                    break;
                }
            }
            found.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
            (!found.is_empty()).then_some(Guess(found)).ok_or(why)
        });
        guess.clone().map_err(Error::Accuracy)
    }

    /// The loss at one point from a replay that carries it, `None` if that is not
    /// possible; the error says that it does not agree with ordinary numbers, if this
    /// is to be `controlled`.
    fn loss_at_once(
        &self,
        at: &Values,
        controlled: bool,
    ) -> Option<std::result::Result<u32, &'static str>> {
        // Enough for nearly every loss, and no longer than a sample.
        const LIMBS: u32 = 5;
        let guess = LIMB_BITS * LIMBS - MARGIN;
        let lanes = self.plan.lanes;
        let mut out = SampleValues::new(self.plan.entries(), lanes, LIMB_BITS * LIMBS).ok()?;
        let (limbs, (loss, lane)) = self.at_once(at, 0, guess, &mut out)?;
        if controlled {
            let good = bits_of(limbs).saturating_sub(loss + MARGIN);
            let other = self.plan.second_opinion(limbs, lane, &rounded(at, limbs));
            for (entry, other) in other.iter().enumerate() {
                let index = entry * lanes + lane;
                if !self.zero[index] && agreement(&out.real_part(index), other) < good {
                    return Some(Err("two ways to compute the matrix do not agree"));
                }
            }
        }
        Some(Ok(loss))
    }

    /// Why an entry cannot be computed.
    fn too_small(&self, entry: usize, lane: usize) -> String {
        let (row, column) = self.source.pattern.entries()[entry];
        format!(
            "entry ({row}, {column}) of the matrix is not zero in lane {lane}, but too far below the \
             other numbers of its elimination"
        )
    }
}

impl ConnectionSource for SystemSource {
    fn identity(&self) -> &str {
        &self.stored.identity
    }

    fn dimension(&self) -> usize {
        self.stored.program.free
    }

    fn walls(&self) -> &[Wall] {
        &self.walls
    }

    fn on_line<'a>(&'a self, line: &Line, lanes: &LaneSet) -> Result<Box<dyn LineConnection + 'a>> {
        let ends = line.from.0.values().chain(line.to.0.values());
        if ends.into_iter().all(|value| value.1 == 0) {
            return Ok(Box::new(self.line(line, lanes)?));
        }
        self.check_lanes(lanes)?;
        Ok(Box::new(ComplexLine::new(self, line, lanes)?))
    }
}

impl LineConnection for SystemLine<'_> {
    fn pattern(&self) -> &BlockPattern {
        &self.source.pattern
    }

    /// The zeros of the singular surfaces, if the source
    /// [has them](SystemSource::with_surfaces); at all others the solutions are regular.
    /// Without the surfaces nothing is known: the matrix has a pole where a pivot vanishes,
    /// and a pivot is only ever a number at one point. The denominators of the derivatives
    /// alone would promise too much.
    fn denominator_zeros(&self) -> Option<Vec<(Rational, Rational)>> {
        let all = self.surfaces.as_ref()?;
        let real = |power: &Rational| (power.clone(), Rational::new());
        let surfaces = all.iter().filter(|surface| surface.singular);
        let surfaces = surfaces.map(|s| (s.polynomial.iter().map(real).collect(), s.order));
        // Surfaces that meet add their orders.
        let mut zeros = denominator_zeros([surfaces.collect()])?;
        let others = self
            .source
            .zeros_without_formula(all, &self.way.0, &self.way.1)?;
        for (zero, order) in others.iter() {
            zeros.extend(std::iter::repeat_n(zero.clone(), *order));
        }
        Some(zeros)
    }

    fn has_denominators(&self) -> bool {
        self.surfaces.is_some()
    }

    /// As many as the limbs hold that `most` needs with the loss of this line, or one limb
    /// less if that still gives half of what is offered: the last bits of a word would often
    /// cost a limb, and a second replay at the points that lose a little more than others.
    fn suited_bits(&self, least: u32, most: u32) -> u32 {
        let Ok(guess) = self.guess() else {
            return least;
        };
        let taken = guess.largest() + SPREAD + IN_HAND;
        let shorter = bits_of(limbs_for(most + taken) - 1).saturating_sub(taken);
        if 2 * shorter >= least + most {
            shorter
        } else {
            most
        }
    }

    fn sample(&self, x: &Rational, bits: u32, out: &mut SampleValues) -> Result<SampleReport> {
        let reports = self.together(&[x], bits, &mut [out])?;
        Ok(reports[0])
    }

    /// Lanes that do not fill a vector share it with those of other points.
    fn sample_many(
        &self,
        points: &[Rational],
        bits: u32,
        threads: usize,
        context: &RunContext,
        out: &mut [SampleValues],
    ) -> Result<Vec<SampleReport>> {
        if points.len() != out.len() {
            return Err(Error::InvalidInput(
                "every point needs its own values".into(),
            ));
        }
        let most = points.len().div_ceil(threads.max(1)).max(1);
        let together = match self.wide {
            // They look for points with the same length among a few more.
            Some(_) => most.min(8 * self.plan.points_together()),
            None => self.plan.points_together().min(most),
        };
        // Points next to each other on the way need numbers of about the same length.
        let mut all: Vec<_> = points.iter().zip(out).enumerate().collect();
        if together > 1 {
            all.sort_by(|a, b| a.1.0.cmp(b.1.0));
        }
        let (mut groups, mut all) = (vec![], all.into_iter());
        loop {
            let (mut places, mut at, mut own) = (vec![], vec![], vec![]);
            for (place, (point, out)) in all.by_ref().take(together) {
                places.push(place);
                at.push(point);
                own.push(out);
            }
            if places.is_empty() {
                break;
            }
            groups.push(Mutex::new((places, at, own)));
        }
        let found = parallel::map(threads, groups.len(), |index| {
            context.cancellation.check()?;
            let mut group = groups[index].lock().unwrap_or_else(PoisonError::into_inner);
            let (_, points, out) = &mut *group;
            self.together(points, bits, out)
        });
        let mut reports = vec![POLE; points.len()];
        for (found, group) in found.into_iter().zip(groups) {
            let (places, ..) = group.into_inner().unwrap_or_else(PoisonError::into_inner);
            for (report, place) in found?.into_iter().zip(places) {
                reports[place] = report;
            }
        }
        Ok(reports)
    }
}

impl SystemLine<'_> {
    /// Points that start with the same length in the same replays, and those that need longer
    /// numbers again with each other. Each goes through the lengths that it has alone, so its
    /// numbers are the same. What is left has no report, also what starts with the longest limbs.
    fn in_shared_vectors(
        &self,
        regular: &[(usize, Values)],
        bits: u32,
        guess: impl Fn(usize) -> u32,
        out: &mut [&mut SampleValues],
        reports: &mut [SampleReport],
    ) {
        // Values of other precision cannot share a vector.
        let mut open = BTreeMap::<(usize, usize), Vec<&(usize, Values)>>::new();
        for item in regular {
            let limbs = first_limbs(bits, guess(item.0));
            if limbs < MOST {
                let key = (limbs, out[item.0].words());
                open.entry(key).or_default().push(item);
            }
        }
        while let Some(((limbs, words), mut items)) = open.pop_first() {
            items.sort_by_key(|item| item.0);
            for group in items.chunks(self.plan.points_together()) {
                let at: Vec<&Values> = group.iter().map(|item| &item.1).collect();
                let mut own: Vec<&mut SampleValues> = out
                    .iter_mut()
                    .enumerate()
                    .filter(|(point, _)| group.iter().any(|item| item.0 == *point))
                    .map(|(_, out)| &mut **out)
                    .collect();
                let Some(losses) = self.side_by_side(&at, limbs, &mut own) else {
                    continue;
                };
                for (item, (loss, _)) in group.iter().zip(losses) {
                    let needed = needed(bits, loss);
                    if needed <= limbs {
                        reports[item.0] = SampleReport::default();
                    } else {
                        open.entry((needed, words)).or_default().push(item);
                    }
                }
            }
        }
    }

    /// Samples at a few points in one replay. Every point is judged by itself, so
    /// its numbers do not depend on the others.
    fn together(
        &self,
        points: &[&Rational],
        bits: u32,
        out: &mut [&mut SampleValues],
    ) -> Result<Vec<SampleReport>> {
        check_bits(bits)?;
        let (entries, lanes) = (self.plan.entries(), self.plan.lanes);
        if !out.iter().all(|out| out.has_size(entries, lanes)) {
            return Err(Error::InvalidInput(format!(
                "the values have to have {entries} entries in {lanes} lanes"
            )));
        }
        let guess = self.guess()?;
        let lengths = Lengths::new(bits, guess.usual());
        let mut reports = vec![POLE; points.len()];
        let regular: Vec<(usize, Values)> = points
            .iter()
            .enumerate()
            .filter_map(|(point, x)| Some((point, self.values(x)?)))
            .collect();
        let guess = |point: usize| guess.at(points[point].to_f64());
        if self.wide.is_some() {
            self.in_shared_vectors(&regular, bits, guess, out, &mut reports);
        }
        for (point, at) in &regular {
            let point = *point;
            // With the longest limbs one replay often cannot state its loss. A point of few lanes
            // would try this with a whole vector; two replays below share it with others.
            let shares = self.wide.is_some() && first_limbs(bits, guess(point)) >= MOST;
            if reports[point].pole
                && !shares
                && self
                    .at_once(at, bits, guess(point), &mut *out[point])
                    .is_some()
            {
                reports[point] = SampleReport::default();
            }
        }
        let mut regular = regular;
        regular.retain(|(point, _)| reports[*point].pole);
        if regular.is_empty() {
            return Ok(reports);
        }
        let round = |(_, at): &(usize, Values)| rounded(at, lengths.value);
        let at: Vec<Rounded> = regular.iter().map(round).collect();
        let at: Vec<&Rounded> = at.iter().collect();
        let values = self.plan.tables(lengths.value, None, &at);
        let disturbed = self.plan.tables(lengths.disturbed, Some(bits), &at);
        for ((point, at), first) in regular.iter().zip(values.into_iter().zip(disturbed)) {
            let settled = self.plan.settle(at, &self.zero, bits, lengths, Some(first));
            // On the line all entries can be computed, so one that is unknown here is
            // next to a pole, though the longest numbers do not suffice to tell.
            let Ok(settled) = settled else { continue };
            let lanes = self.plan.lanes;
            for (index, value) in settled.values.iter().enumerate() {
                let set = out[*point].set_real(index / lanes, index % lanes, value);
                set.map_err(|error| at_point(error, points[*point]))?;
            }
            reports[*point] = SampleReport::default();
        }
        Ok(reports)
    }

    /// Every entry in the first lane at two points; nothing if one of them is a pole.
    pub(super) fn whole_matrix(
        &self,
        at: &[Rational; 2],
        bits: u32,
    ) -> Result<Option<[Vec<Float>; 2]>> {
        let entries = self.plan.entries();
        let empty = || SampleValues::new(entries, self.plan.lanes, bits + 64);
        let mut out = [empty()?, empty()?];
        let (points, mut own): (Vec<_>, Vec<_>) = at.iter().zip(&mut out).unzip();
        let reports = self.together(&points, bits, &mut own)?;
        if reports.iter().any(|report| report.pole) {
            return Ok(None);
        }
        let all = |values: &SampleValues| {
            let entries = 0..entries;
            entries
                .map(|entry| values.real_part(entry * self.plan.lanes))
                .collect()
        };
        Ok(Some([all(&out[0]), all(&out[1])]))
    }

    /// Every entry of a program in the first lane at `count` points for a fit, where all are
    /// regular: the points, and all values of the first entry, then of the next.
    pub(super) fn regular_values(
        &self,
        count: usize,
        bits: u32,
    ) -> Result<(Vec<Rational>, Vec<Vec<Float>>)> {
        let entries = self.plan.entries();
        let (mut points, mut values) = (vec![], vec![vec![]; entries]);
        let mut open: Vec<usize> = (0..count).collect();
        for shift in 0..8 {
            let mut left = vec![];
            // Points with numbers of the same length share their vectors.
            for some in open.chunks(8 * self.plan.points_together()) {
                let at: Vec<Rational> = some.iter().map(|&i| point(i, count, shift)).collect();
                let empty = at
                    .iter()
                    .map(|_| SampleValues::new(entries, self.plan.lanes, bits + 64));
                let mut out = empty.collect::<Result<Vec<_>>>()?;
                let (points_of, mut own): (Vec<_>, Vec<_>) = at.iter().zip(&mut out).unzip();
                let reports = self.together(&points_of, bits, &mut own)?;
                for (((x, value), report), &index) in
                    at.into_iter().zip(&out).zip(reports).zip(some)
                {
                    if report.pole {
                        left.push(index);
                    } else {
                        points.push(x);
                        for (entry, values) in values.iter_mut().enumerate() {
                            values.push(value.real_part(entry * self.plan.lanes));
                        }
                    }
                }
            }
            open = left;
        }
        match open.is_empty() {
            true => Ok((points, values)),
            false => Err(Error::Accuracy(
                "an entry has poles wherever it was tried".into(),
            )),
        }
    }
}
