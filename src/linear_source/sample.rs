//! The matrix on one line, and rows for given linear combinations at one point.
use super::coefficient::{Coefficient, OnLine, evaluate};
use super::lengths::{DOUBTFUL, Lost, MOST, Plan, Table, Values, bits_of, limbs_for};
use super::limbs::LIMB_BITS;
use super::program::{Program, Target};
use super::{Random, SystemSource};
use crate::collocation::{
    BlockPattern, ConnectionSource, ExactPoint, LaneSet, Line, LineConnection, SampleReport,
    SampleValues, Wall, at_point, parallel,
};
use crate::{Error, Result, RunContext};
use rug::{Float, Rational};
use std::sync::{Mutex, OnceLock, PoisonError};

/// Bits kept beyond those that are asked for, since the loss is measured at a
/// few points only.
const MARGIN: u32 = 8;
/// Bits that a pivot may lose beyond the measured points before the accuracy of
/// a sample is measured once more. Pivots vary by about ten bits on a line; this
/// has no visible effect on the entries.
const USUAL: u32 = 16;
/// Agreement of two lengths that is enough to measure the loss of the shorter.
const CONCLUSIVE: u32 = 40;
/// Numbers of limbs with which the loss on a line is measured.
const MEASURED: [usize; 8] = [4, 5, 6, 7, 9, 12, 24, 48];
/// Points at which the loss is measured, in the middle and near both ends. The
/// others of a list are used if there is a pole at the first.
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

/// What cancellations cost at the measured points of a line.
#[derive(Clone, Debug)]
struct Loss {
    /// Bits that the worst entry lost.
    bits: u32,
    /// The largest losses of the single pivots and entries.
    single: Lost,
    /// Smallest number of limbs for which this holds.
    fewest: usize,
}

/// The matrix of a [`SystemSource`] on one line.
pub(super) struct SystemLine<'a> {
    source: &'a SystemSource,
    pub plan: Plan<'a>,
    /// The coefficients that depend on the point.
    moving: Vec<(u32, OnLine)>,
    /// The coefficients of the derivatives: sums of quotients.
    derived: Vec<(u32, Vec<(OnLine, OnLine)>)>,
    loss: OnceLock<std::result::Result<Loss, String>>,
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
                    "a linear system is sampled at real points only".into(),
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
        let mut stays = vec![false; plan.entries()];
        let random = Random::new(stored.seed);
        for lane in 0..count {
            let zero = plan.controlled(lane, &numbers, &random).ok_or_else(|| {
                Error::Numerical(
                    "the record does not reproduce the words modulo a prime, or a pivot vanishes \
                     at the point"
                        .into(),
                )
            })?;
            for (stays, zero) in stays.iter_mut().zip(zero) {
                *stays |= !zero;
            }
        }
        let mut stays = stays.into_iter();
        let open = stored.program.pivots + stored.program.free;
        for result in &mut targets {
            let Ok(target) = result else { continue };
            target.entries.retain(|_| stays.next() == Some(true));
            if let Some(&column) = target
                .entries
                .last()
                .filter(|&&column| column as usize >= open)
            {
                *result = Err(Error::Reduction(format!(
                    "the equations do not reduce the word to the free unknowns, unknown {} stays",
                    stored.unknowns[column as usize]
                )));
            }
        }

        let program = stored.program.with_targets(&good(&targets));
        let plan = self.plan(&program, &coefficients, count, all);
        let first = limbs_for(bits + MARGIN);
        let values = verified(&plan, first + 1, first + 17, bits, &numbers).ok_or_else(|| {
            Error::Accuracy(format!(
                "cancellations leave less than {bits} good bits of a word, or a pivot vanishes at \
                 the point"
            ))
        })?;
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
        let stored = &self.stored;
        let on_line = |coefficient: &Coefficient| coefficient.on_line(&from, &step, &lanes.values);
        let coefficients: Vec<OnLine> = stored.coefficients.iter().map(on_line).collect();
        let first = stored.coefficients.len() as u32;
        let derived = (first..).zip(&stored.derived).map(|(number, terms)| {
            let mut sums = std::collections::BTreeMap::<u32, OnLine>::new();
            for &(variable, numerator, denominator) in terms {
                let sum = sums.entry(denominator).or_insert(OnLine(vec![vec![]]));
                sum.add(&step[variable as usize], &coefficients[numerator as usize]);
            }
            let quotient = |(denominator, numerator): (u32, OnLine)| {
                (numerator, coefficients[denominator as usize].clone())
            };
            (number, sums.into_iter().map(quotient).collect())
        });
        let derived: Vec<_> = derived.collect();
        let numbers = coefficients.len() + derived.len();
        let plan = self.plan(&stored.program, &coefficients, lanes.values.len(), numbers);
        // One exact control at a random point of the line.
        let random = Random::new(stored.seed);
        let x = Rational::from((random.integer(&[5]) >> 32 | 1, 1_u64 << 32));
        self.control_on_way(&from, &step, &x, &lanes.values[0])?;
        Ok(SystemLine {
            source: self,
            plan,
            moving: (0..)
                .zip(coefficients)
                .filter(|(_, on_line)| !on_line.is_fixed())
                .collect(),
            derived,
            loss: OnceLock::new(),
        })
    }
}

impl SystemLine<'_> {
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

    /// The loss at points of the line that do not depend on the samples. At the
    /// first of them one lane is also computed with ordinary numbers: a fault of
    /// the arithmetic with limbs, which its own lengths may share, is seen.
    fn loss(&self) -> Result<&Loss> {
        let loss = self.loss.get_or_init(|| {
            let measured = MEASURED.into_iter().find_map(|limbs| self.measure(limbs));
            measured.unwrap_or_else(|| {
                Err("cancellations leave no digits of the matrix on this line".into())
            })
        });
        loss.as_ref().map_err(|why| Error::Accuracy(why.clone()))
    }

    /// The loss with `limbs` limbs; `None` if they are too short.
    fn measure(&self, limbs: usize) -> Option<std::result::Result<Loss, String>> {
        let (plan, mut agreement, mut single) = (&self.plan, u32::MAX, None::<Lost>);
        for points in POINTS {
            let at = |point| {
                let values = self.values(&Rational::from(point))?;
                Some((plan.compare(limbs, &values)?, values))
            };
            let Some((compared, values)) = points.into_iter().find_map(at) else {
                continue;
            };
            if compared.agreement < CONCLUSIVE {
                return None;
            }
            if single.is_none() {
                let (_, lane) = compared.lost.worst(plan.lanes);
                let same = plan.second_opinion(limbs + 1, lane, &values, &compared.values);
                if same < CONCLUSIVE {
                    return Some(Err("two ways to compute the matrix do not agree".into()));
                }
            }
            agreement = agreement.min(compared.agreement);
            single = Some(match single {
                None => compared.lost,
                Some(single) => single.with(&compared.lost),
            });
        }
        let single = single?;
        // Limbs lose more than ordinary numbers: a loss that was measured with
        // these holds for these only. Of a pivot that is small at every point
        // one limb must be left.
        let fewest = if limbs > MOST { MOST + 1 } else { 0 };
        Some(Ok(Loss {
            bits: bits_of(limbs).saturating_sub(agreement),
            fewest: fewest.max(limbs_for(single.worst(plan.lanes).0) + 1),
            single,
        }))
    }
}

/// Entries at a point where the loss is not known, or not the usual one: longer
/// and longer numbers, up to `most` limbs, until two lengths agree well enough.
/// `None` near a pole.
fn verified(
    plan: &Plan,
    first: usize,
    most: usize,
    bits: u32,
    values: &Values,
) -> Option<Vec<Float>> {
    let mut limbs = first;
    let mut before: Option<Table> = None;
    while limbs <= most {
        let mut table = plan.table(limbs, values);
        let agreement = match (&before, &mut table) {
            (Some(before), Some(table)) => plan.agreement(before, table, values),
            _ => 0,
        };
        let more = before.map_or(0, |before| limbs - before.limbs);
        // What this length has beyond the agreement with the shorter one.
        let missing = (bits + MARGIN).saturating_sub(agreement.saturating_add(bits_of(more)));
        if agreement < CONCLUSIVE {
            // The longest limbs are tried before ordinary numbers.
            let next = limbs + limbs / 3;
            limbs = if limbs < MOST { next.min(MOST) } else { next };
        } else if missing == 0 {
            return table.map(|table| table.values);
        } else {
            // The loss is known now.
            limbs += missing.div_ceil(LIMB_BITS) as usize;
        }
        before = table;
    }
    None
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
        Ok(Box::new(self.line(line, lanes)?))
    }
}

impl LineConnection for SystemLine<'_> {
    fn pattern(&self) -> &BlockPattern {
        &self.source.pattern
    }

    /// Not known. The matrix has a pole where a pivot vanishes, and a pivot is only
    /// ever a number at one point. The denominators of the derivatives alone would
    /// promise too much.
    fn denominator_zeros(&self) -> Option<Vec<(Rational, Rational)>> {
        None
    }

    fn sample(&self, x: &Rational, bits: u32, out: &mut SampleValues) -> Result<SampleReport> {
        let (points, out) = (std::slice::from_ref(x), std::slice::from_mut(out));
        self.together(points, bits, out).map(|reports| reports[0])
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
        let together = self.plan.points_together().min(most);
        let groups = points.chunks(together).zip(out.chunks_mut(together));
        let groups: Vec<_> = groups.map(Mutex::new).collect();
        let reports = parallel::map(threads, groups.len(), |index| {
            context.cancellation.check()?;
            let mut group = groups[index].lock().unwrap_or_else(PoisonError::into_inner);
            let (points, out) = &mut *group;
            self.together(points, bits, out)
        });
        let reports = reports.into_iter().collect::<Result<Vec<_>>>()?;
        Ok(reports.into_iter().flatten().collect())
    }
}

impl SystemLine<'_> {
    /// Samples at a few points in one replay.
    fn together(
        &self,
        points: &[Rational],
        bits: u32,
        out: &mut [SampleValues],
    ) -> Result<Vec<SampleReport>> {
        let loss = self.loss()?;
        let limbs = limbs_for(bits + loss.bits + MARGIN).max(loss.fewest);
        let mut reports = vec![POLE; points.len()];
        let (mut regular, mut values) = (vec![], vec![]);
        for (point, x) in points.iter().enumerate() {
            if let Some(here) = self.values(x) {
                regular.push(point);
                values.push(here);
            }
        }
        let mut result = Ok(());
        let mut set = |point: usize, entry: usize, lane: usize, value: Float| {
            if result.is_ok() {
                let set = out[regular[point]].set_real(entry, lane, &value);
                result = set.map_err(|error| at_point(error, &points[regular[point]]));
            }
        };
        let lost = self.plan.replay_many(limbs, &values, &mut set);
        result?;
        for ((point, values), lost) in regular.into_iter().zip(&values).zip(lost) {
            let judged = self.judge(limbs, bits, values, lost, &mut out[point]);
            reports[point] = judged.map_err(|error| at_point(error, &points[point]))?;
        }
        Ok(reports)
    }

    /// Whether a replay with `limbs` limbs at one point is good, and a better one
    /// if not.
    fn judge(
        &self,
        limbs: usize,
        bits: u32,
        values: &Values,
        lost: Option<Lost>,
        out: &mut SampleValues,
    ) -> Result<SampleReport> {
        let (loss, lanes) = (self.loss()?, self.plan.lanes);
        let Some(lost) = lost.filter(|lost| lost.excess(&loss.single) <= USUAL) else {
            let most = (2 * limbs).max(MOST) + 1;
            let Some(verified) = verified(&self.plan, limbs, most, bits, values) else {
                return Ok(POLE);
            };
            for (index, value) in verified.iter().enumerate() {
                out.set_real(index / lanes, index % lanes, value)?;
            }
            return Ok(SampleReport::default());
        };
        // Entries that are small here, for example near one of their zeros.
        let room = bits_of(limbs) - (bits + loss.bits);
        let mut vanishing = std::collections::HashMap::new();
        let mut lost_bits = 0;
        for (entry, lane, more) in lost.entries_beyond(&loss.single, room, lanes) {
            let vanishes = more > DOUBTFUL && {
                let lane = vanishing.entry(lane);
                lane.or_insert_with_key(|&lane| self.plan.vanishing(lane, values))[entry]
            };
            if vanishes {
                out.set_real(entry, lane, &Float::new(LIMB_BITS))?;
            } else {
                lost_bits = lost_bits.max(more);
            }
        }
        Ok(SampleReport {
            lost_bits,
            pole: false,
        })
    }
}
