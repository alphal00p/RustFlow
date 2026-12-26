//! The matrix on one line, and rows for given linear combinations at one point.
use super::coefficient::{Coefficient, OnLine, evaluate};
use super::lengths::{DOUBTFUL, Lost, MOST, Plan, Values, bits_of, limbs_for};
use super::limbs::LIMB_BITS;
use super::program::Program;
use super::{Random, SystemSource};
use crate::collocation::{
    BlockPattern, ConnectionSource, ExactPoint, LaneSet, Line, LineConnection, SampleReport,
    SampleValues, Wall,
};
use crate::{Error, Result};
use rug::{Float, Rational};
use std::sync::OnceLock;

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
const MEASURED: [usize; 7] = [4, 5, 6, 7, 12, 24, 48];
/// Points at which the loss is measured, in the middle and near both ends. The
/// others of a list are used if there is a pole at the first.
const POINTS: [[(u32, u32); 3]; 3] = [
    [(377, 610), (144, 377), (1597, 1974)],
    [(1, 300), (2, 377), (5, 987)],
    [(299, 300), (375, 377), (982, 987)],
];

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

    /// Rows for `words` in terms of the free unknowns at one point, good to
    /// `bits` bits relative to every value: what the elimination gives for the
    /// coefficients of an amplitude, for example. The words may contain the free
    /// unknowns, those named in [`RecordOptions::words`](super::RecordOptions)
    /// and all that they need.
    pub fn reduce_words(
        &self,
        at: &ExactPoint,
        lanes: &LaneSet,
        words: &[Word],
        bits: u32,
    ) -> Result<Vec<LaneRow>> {
        self.check_lanes(lanes)?;
        let line = Line {
            from: at.clone(),
            to: at.clone(),
        };
        let (from, step) = self.way(&line)?;
        let stored = &self.stored;
        let start = stored.coefficients.len() as u32;
        let mut fixed_numbers = vec![];
        let mut targets = vec![];
        let mut column = vec![None; stored.dimension as usize];
        let known = stored.program.pivots + stored.program.free;
        for (index, &unknown) in stored.unknowns[..known].iter().enumerate() {
            column[unknown as usize] = Some(index as u32);
        }
        for word in words {
            let mut target = vec![];
            for (unknown, values) in &word.0 {
                let column = column.get(*unknown as usize).copied().flatten();
                let column = column.ok_or_else(|| {
                    Error::InvalidInput(format!("unknown {unknown} was not kept by the record"))
                })?;
                if values.len() != 1 && values.len() != lanes.values.len() {
                    return Err(Error::InvalidInput(
                        "a word needs one factor for all lanes or one for each".into(),
                    ));
                }
                let number = start + fixed_numbers.len() as u32;
                fixed_numbers.push((number, values.clone()));
                target.push((column, number));
            }
            targets.push(target);
        }
        let program = stored.program.with_targets(targets).ok_or_else(|| {
            Error::InvalidInput("a word contains unknowns that the record did not keep".into())
        })?;
        let coefficients: Vec<OnLine> = stored
            .coefficients
            .iter()
            .map(|coefficient| coefficient.on_line(&from, &step, &lanes.values))
            .collect();
        let numbers = start as usize + fixed_numbers.len();
        let plan = self.plan(&program, &coefficients, lanes.values.len(), numbers);
        let first = limbs_for(bits + MARGIN);
        for limbs in [0, 1, 2, 4, 8, 16].map(|more| first + more) {
            // The numbers of the words are values that belong to the point.
            let compared = plan.compare(limbs, &fixed_numbers);
            let Some(compared) = compared.filter(|compared| compared.agreement >= bits) else {
                continue;
            };
            let values = compared.values;
            let zero = Float::new(bits_of(limbs));
            let empty = vec![vec![zero; lanes.values.len()]; program.free];
            let mut rows = vec![LaneRow { values: empty }; words.len()];
            let mut item = 0;
            for (word, row) in rows.iter_mut().enumerate() {
                for &column in program.entries.get(program.pivots + word) {
                    let start = item * lanes.values.len();
                    let values = &values[start..start + lanes.values.len()];
                    row.values[column as usize - program.pivots] = values.to_vec();
                    item += 1;
                }
            }
            return Ok(rows);
        }
        Err(Error::Accuracy(format!(
            "cancellations leave less than {bits} good bits of a word, or a pivot vanishes at the \
             point"
        )))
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

    /// Entries at a point where the loss is not the usual one: longer and longer
    /// numbers, until two lengths agree well enough. `None` near a pole.
    fn verified(&self, first: usize, bits: u32, values: &Values) -> Option<Vec<Float>> {
        let lengths = [0, 1, 2, 4, 8].map(|more| first + more);
        let mut lengths = lengths.into_iter().filter(|&n| n <= (2 * first).max(MOST));
        lengths.find_map(|limbs| {
            let compared = self.plan.compare(limbs, values)?;
            // The longer numbers are better by one limb.
            let good = compared.agreement >= CONCLUSIVE
                && compared.agreement.saturating_add(LIMB_BITS) >= bits + MARGIN;
            good.then_some(compared.values)
        })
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
        Ok(Box::new(self.line(line, lanes)?))
    }
}

impl LineConnection for SystemLine<'_> {
    fn pattern(&self) -> &BlockPattern {
        &self.source.pattern
    }

    fn sample(&self, x: &Rational, bits: u32, out: &mut SampleValues) -> Result<SampleReport> {
        const POLE: SampleReport = SampleReport {
            lost_bits: 0,
            pole: true,
        };
        let loss = self.loss()?;
        let Some(values) = self.values(x) else {
            return Ok(POLE);
        };
        let limbs = limbs_for(bits + loss.bits + MARGIN).max(loss.fewest);
        let mut result = Ok(());
        let mut set = |entry: usize, lane: usize, value: Float| {
            if result.is_ok() {
                result = out.set_real(entry, lane, &value);
            }
        };
        let lost = self.plan.replay(limbs, &values, &mut set);
        result?;
        let lanes = self.plan.lanes;
        let Some(lost) = lost.filter(|lost| lost.excess(&loss.single) <= USUAL) else {
            let Some(verified) = self.verified(limbs, bits, &values) else {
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
                lane.or_insert_with_key(|&lane| self.plan.vanishing(lane, &values))[entry]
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
