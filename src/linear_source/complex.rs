//! The matrix of a recorded system on a line through complex points.
//!
//! The record holds the order of the elimination and nothing of its numbers, so the record of
//! a system serves complex points as it is. Only the replay needs other numbers, see
//! [`complex_replay`](super::complex_replay); where its longest limbs do not suffice, this
//! module replays with multi-precision numbers, one lane at a time, which is much slower. A
//! complex sample costs about five real ones with limbs. Use it for the part of a way that
//! has to leave the real points, for example around a threshold.
//!
//! The loss of an entry is measured as at real points, see [`loss`](super::loss): a shorter
//! replay changes every number of every row at random by more than its roundings, and the
//! distance of the two results is the loss. An entry that vanishes on the whole line is found
//! with two lengths at one point, not modulo a prime: it has to shrink with the number of bits.
//!
//! **What this module does not know:** on which side of a threshold the way has to pass, and
//! which singular surfaces lie between two ways. Both belong to the caller. It does not control
//! the record with exact numbers on the line, as is done for real lines.
use super::SystemSource;
use super::coefficient::Coefficient;
use super::complex_replay::{self, PIVOT_ITEMS, Replayed};
use super::lengths::{MOST, bits_of, limbs_for};
use super::limbs::{HEADROOM, LANES};
use super::program::{Engine, Layout, Program};
use super::replay::DISTURBANCE;
use crate::collocation::{
    BlockPattern, LaneSet, Line, LineConnection, SampleReport, SampleValues, at_point, parallel,
};
use crate::wide::Way;
use crate::{Error, Result, RunContext};
use rug::{Assign, Complex, Float, Rational};
use std::sync::{Mutex, OnceLock, PoisonError};

/// Leading bits that have to agree before a difference tells the loss.
const CONCLUSIVE: i32 = 32;
/// Leading bits in which every pivot has to agree.
const FIRM: i32 = 8;
/// Bits kept beyond the loss.
const MARGIN: u32 = 20;
/// Lengths of the two replays that decide which entries vanish and how much the others lose,
/// and longer ones if they do not suffice.
const FIRST: [[u32; 2]; 2] = [[624, 312], [2048, 1024]];
/// Bits of the coefficients beyond those of a replay, and how many of them may cancel in a
/// coefficient. If more do, it is formed exactly: the two replays of a point share the
/// coefficients, so they do not show what these have lost.
const SPARE: [u32; 2] = [32, 24];
/// The longest replay.
const LONGEST: u32 = 4096;

/// Real and imaginary part.
pub(super) type Pair = [Float; 2];

pub(super) fn zero(bits: u32) -> Pair {
    [Float::new(bits), Float::new(bits)]
}

/// Binary exponent of the modulus, up to one; `None` for zero.
pub(super) fn size(x: &Pair) -> Option<i32> {
    x[0].get_exp().max(x[1].get_exp())
}

pub(super) fn product(a: &Pair, b: &Pair) -> Pair {
    let bits = a[0].prec().max(b[0].prec());
    let part = |x: &Float, y: &Float| Float::with_val(bits, x * y);
    [
        part(&a[0], &b[0]) - part(&a[1], &b[1]),
        part(&a[0], &b[1]) + part(&a[1], &b[0]),
    ]
}

pub(super) fn exact_product(a: &[Rational; 2], b: &[Rational; 2]) -> [Rational; 2] {
    let part = |i: usize, j: usize| Rational::from(&a[i] * &b[j]);
    [part(0, 0) - part(1, 1), part(0, 1) + part(1, 0)]
}

/// `None` for zero.
fn inverse(a: &Pair) -> Option<Pair> {
    size(a)?;
    let bits = a[0].prec();
    let norm = Float::with_val(bits, a[0].square_ref()) + Float::with_val(bits, a[1].square_ref());
    let part = |x: &Float| Float::with_val(bits, x / &norm);
    Some([part(&a[0]), -part(&a[1])])
}

/// Leading bits in which two numbers agree; `None` if one of them is zero.
fn agreement(a: &Pair, b: &Pair) -> Option<i32> {
    let (one, _) = (size(a)?, size(b)?);
    let bits = a[0].prec();
    let part = |k: usize| Float::with_val(bits, &a[k] - &b[k]);
    Some(size(&[part(0), part(1)]).map_or(bits as i32, |far| one - far))
}

/// The numbers of one replay in one lane.
struct ComplexEngine<'a> {
    numbers: &'a [Pair],
    bits: u32,
    work: Vec<Pair>,
    /// Every row: the inverse of the pivot, then the entries.
    store: Vec<Pair>,
    /// Exponent of the largest number that the row in work has contained.
    largest: Option<i32>,
    /// State of the random numbers of a disturbed replay.
    random: Option<u64>,
    term: Float,
    pivots: Vec<Pair>,
    values: Vec<Pair>,
}

impl ComplexEngine<'_> {
    /// Change some entries of the working row at random, relative to its largest number.
    fn disturb(&mut self, slots: std::ops::Range<usize>) {
        let (Some(state), Some(largest)) = (&mut self.random, self.largest) else {
            return;
        };
        for entry in self.work[slots].iter_mut().flatten() {
            *state ^= *state << 13;
            *state ^= *state >> 7;
            *state ^= *state << 17;
            let mut change = Float::with_val(64, *state as i64);
            change <<= largest + (HEADROOM + DISTURBANCE) as i32 - self.bits as i32 - 63;
            *entry += change;
        }
    }
}

impl Engine for ComplexEngine<'_> {
    const EXTRA: usize = 1;

    fn begin(&mut self, slots: usize, terms: &[(u32, u32)], place: &[u32]) {
        if self.work.len() < slots {
            self.work.resize(slots, zero(self.bits));
        }
        for part in self.work[..slots].iter_mut().flatten() {
            part.assign(0);
        }
        self.largest = None;
        for &(column, number) in terms {
            let entry = &mut self.work[place[column as usize] as usize];
            let number = &self.numbers[number as usize];
            entry[0] += &number[0];
            entry[1] += &number[1];
            self.largest = self.largest.max(size(entry));
        }
    }

    fn step(&mut self, slot: usize, at: usize, columns: &[u32], _: usize, place: &[u32]) {
        self.disturb(slot..slot + 1);
        let factor = product(&self.work[slot], &self.store[at]);
        if size(&factor).is_none() {
            return;
        }
        for (value, &column) in self.store[at + 1..].iter().zip(columns) {
            let entry = &mut self.work[place[column as usize] as usize];
            self.term.assign(&factor[0] * &value[0]);
            entry[0] -= &self.term;
            self.term.assign(&factor[1] * &value[1]);
            entry[0] += &self.term;
            self.term.assign(&factor[0] * &value[1]);
            entry[1] -= &self.term;
            self.term.assign(&factor[1] * &value[0]);
            entry[1] -= &self.term;
            self.largest = self.largest.max(size(entry));
        }
    }

    fn keep(&mut self, row: usize, at: usize, count: usize) {
        self.disturb(1..count + 2);
        self.pivots[row] = self.work[1].clone();
        // A pivot of zero is seen in `pivots`; the numbers that follow do not count.
        self.store[at] = inverse(&self.work[1]).unwrap_or_else(|| zero(self.bits));
        let stored = self.store[at + 1..].iter_mut();
        for (stored, entry) in stored.zip(&mut self.work[2..count + 2]) {
            std::mem::swap(stored, entry);
        }
    }

    fn target(&mut self, _: usize, count: usize) {
        self.disturb(2..count + 2);
        self.values.extend_from_slice(&self.work[2..count + 2]);
    }
}

fn replay(
    program: &Program,
    layout: &Layout,
    numbers: &[Pair],
    bits: u32,
    random: Option<u64>,
) -> Replayed {
    let mut engine = ComplexEngine {
        numbers,
        bits,
        work: vec![],
        store: vec![zero(bits); layout.size],
        largest: None,
        random,
        term: Float::new(bits),
        pivots: vec![zero(1); program.pivots],
        values: vec![],
    };
    let mut place = vec![];
    program.run(layout, true, &mut engine, &mut place);
    program.run(layout, false, &mut engine, &mut place);
    Replayed {
        values: engine.values,
        pivots: engine.pivots,
        lost: 0,
    }
}

/// What the first point tells of the whole line.
#[derive(Clone)]
struct First {
    /// Entries that vanish on the line: all lanes of the first entry, then of the next.
    zero: Vec<bool>,
    /// The largest loss of the others.
    loss: u32,
}

/// The matrix of a [`SystemSource`] on a line that is not real.
pub(super) struct ComplexLine<'a> {
    source: &'a SystemSource,
    /// Layout of the replays with limbs, and with ordinary numbers.
    layouts: [Layout; 2],
    /// Start and step by variable.
    from: Vec<[Rational; 2]>,
    step: Vec<[Rational; 2]>,
    lanes: Vec<Rational>,
    /// The instructions of the replays with limbs.
    way: Way,
    first: OnceLock<std::result::Result<First, String>>,
}

/// Values with their loss, `None` where nothing agrees, and the values of the shorter replay.
type PairResult = std::result::Result<(Vec<(Pair, Option<u32>)>, Vec<Pair>), Unsettled>;

/// What a replay and a shorter one with `short` bits, which is disturbed, say of the values.
fn compare(value: Replayed, other: Replayed, short: u32) -> PairResult {
    let firm = |(a, b): (&Pair, &Pair)| {
        // Rows that no target needs are not replayed and have no pivot in either.
        (size(a).is_none() && size(b).is_none()) || agreement(a, b).is_some_and(|n| n >= FIRM)
    };
    if !value.pivots.iter().zip(&other.pivots).all(firm) {
        return Err(Unsettled::Loss);
    }
    let values = value.values.into_iter().zip(&other.values).map(|(a, b)| {
        let bits = agreement(&a, b).filter(|&bits| bits >= CONCLUSIVE);
        let loss = bits.map(|bits| (short as i32 - DISTURBANCE as i32 - bits).max(0) as u32);
        (a, loss)
    });
    Ok((values.collect(), other.values))
}

/// Why two replays give no numbers: the pivots or entries do not agree well enough.
enum Unsettled {
    /// Zero of a denominator of the derivatives.
    Denominator,
    /// More bits can help.
    Loss,
}

impl<'a> ComplexLine<'a> {
    pub(super) fn new(source: &'a SystemSource, line: &Line, lanes: &LaneSet) -> Result<Self> {
        let (mut from, mut step) = (vec![], vec![]);
        for variable in &source.variables {
            let missing = || Error::InvalidInput(format!("a point has no value for {variable}"));
            let a = line.from.0.get(variable).ok_or_else(missing)?;
            let b = line.to.0.get(variable).ok_or_else(missing)?;
            step.push([Rational::from(&b.0 - &a.0), Rational::from(&b.1 - &a.1)]);
            from.push([a.0.clone(), a.1.clone()]);
        }
        Ok(Self {
            source,
            layouts: [PIVOT_ITEMS, ComplexEngine::EXTRA]
                .map(|extra| source.stored.program.layout(extra)),
            from,
            step,
            lanes: lanes.values.clone(),
            way: Way::best(),
            first: OnceLock::new(),
        })
    }

    /// The numbers of all coefficients at one point in one lane, good to `bits` bits; `None` at
    /// a zero of a denominator.
    fn numbers(&self, x: &Rational, lane: usize, bits: u32) -> Option<Vec<Pair>> {
        let bits = bits + SPARE[0];
        let lane = &self.lanes[lane];
        let at = self.from.iter().zip(&self.step);
        let at = at.map(|(a, b)| [0, 1].map(|k| Rational::from(&b[k] * x) + &a[k]));
        let at: Vec<[Rational; 2]> = at.collect();
        let round = |exact: &[Rational; 2]| [0, 1].map(|k| Float::with_val(bits, &exact[k]));
        let point: Vec<Pair> = at.iter().map(round).collect();
        let parameter = Float::with_val(bits, lane);
        let cancels = |sum: &Pair, largest: Option<i32>| {
            largest.is_some_and(|most| size(sum).is_none_or(|size| most - size > SPARE[1] as i32))
        };
        let stored = &self.source.stored;
        let coefficient = |c: &Coefficient| {
            let (value, largest) = c.complex(&point, &parameter, bits);
            if cancels(&value, largest) {
                return round(&c.complex_exactly(&at, lane));
            }
            value
        };
        let mut out: Vec<Pair> = stored.coefficients.iter().map(coefficient).collect();
        let steps: Vec<Pair> = self.step.iter().map(round).collect();
        let mut inverses = std::collections::HashMap::new();
        for terms in &stored.derived {
            let (mut sum, mut largest) = (zero(bits), None);
            for &(variable, numerator, denominator) in terms {
                if !inverses.contains_key(&denominator) {
                    inverses.insert(denominator, inverse(&out[denominator as usize])?);
                }
                let term = product(&out[numerator as usize], &inverses[&denominator]);
                let term = product(&term, &steps[variable as usize]);
                largest = largest.max(size(&term));
                sum[0] += &term[0];
                sum[1] += &term[1];
            }
            if cancels(&sum, largest) {
                let mut exact = <[Rational; 2]>::default();
                for &(variable, numerator, denominator) in terms {
                    let value = |number: u32| {
                        stored.coefficients[number as usize].complex_exactly(&at, lane)
                    };
                    let [re, im] = value(denominator);
                    let norm = Rational::from(re.square_ref()) + Rational::from(im.square_ref());
                    let term = exact_product(&value(numerator), &[re / &norm, -im / &norm]);
                    let [re, im] = exact_product(&term, &self.step[variable as usize]);
                    exact[0] += re;
                    exact[1] += im;
                }
                sum = round(&exact);
            }
            out.push(sum);
        }
        Some(out)
    }

    /// Two replays, of at least `long` and `short` bits, for a few lanes at some points: at
    /// most [`LANES`]. What a lane gives does not depend on the others.
    fn pairs(&self, at: &[(&Rational, usize)], [long, short]: [u32; 2]) -> Vec<PairResult> {
        let program = &self.source.stored.program;
        let limbs = limbs_for(short);
        let limbs = [limbs_for(long).max(limbs + 1), limbs];
        let vectors = limbs[0] <= MOST;
        let [long, short] = if vectors {
            limbs.map(bits_of)
        } else {
            [long, short]
        };
        let numbers = at.iter().map(|&(x, lane)| self.numbers(x, lane, long));
        let numbers: Vec<Option<Vec<Pair>>> = numbers.collect();
        let regular: Vec<&[Pair]> = numbers.iter().flatten().map(Vec::as_slice).collect();
        let seed = |&(x, lane): &(&Rational, usize)| {
            let start = super::mix(lane as u64 + (u64::from(short) << 32));
            super::mix(start ^ x.to_f64().to_bits()) | 1
        };
        let present = at
            .iter()
            .zip(&numbers)
            .filter(|(_, numbers)| numbers.is_some());
        let seeds: Vec<u64> = present.map(|(at, _)| seed(at)).collect();
        let replays: Vec<(Replayed, Replayed)> = if regular.is_empty() {
            vec![]
        } else if vectors {
            let [value, other] =
                [(limbs[0], None), (limbs[1], Some(&seeds[..]))].map(|(limbs, random)| {
                    let layout = &self.layouts[0];
                    complex_replay::replay(self.way, program, layout, limbs, &regular, random)
                });
            value.into_iter().zip(other).collect()
        } else {
            let one = |(numbers, &seed): (&&[Pair], &u64)| {
                let go = |bits, random| replay(program, &self.layouts[1], numbers, bits, random);
                (go(long, None), go(short, Some(seed)))
            };
            regular.iter().zip(&seeds).map(one).collect()
        };
        let mut replays = replays.into_iter();
        let of = |numbers: &Option<Vec<Pair>>| {
            numbers.as_ref().ok_or(Unsettled::Denominator)?;
            let (value, other) = replays.next().expect("every lane has its replays");
            // A pivot needs one good limb.
            let usable = |lost: u32, limbs: usize| lost <= bits_of(limbs - 1);
            if vectors && !(usable(value.lost, limbs[0]) && usable(other.lost, limbs[1])) {
                return Err(Unsettled::Loss);
            }
            compare(value, other, short)
        };
        numbers.iter().map(of).collect()
    }

    /// Which entries vanish, and the loss, at one point of the line.
    fn first(&self) -> Result<&First> {
        let found = self.first.get_or_init(|| {
            for point in [(377, 610), (144, 377), (5, 987)] {
                for lengths in FIRST {
                    if let Some(first) = self.first_at(&Rational::from(point), lengths) {
                        return first;
                    }
                }
            }
            Err("the matrix has a pole at every point that was tried on this line".into())
        });
        found.as_ref().map_err(|why| Error::Accuracy(why.clone()))
    }

    /// `None` if these lengths do not suffice or there is a pole.
    fn first_at(
        &self,
        x: &Rational,
        lengths: [u32; 2],
    ) -> Option<std::result::Result<First, String>> {
        let entries = self.source.pattern.entries().len();
        let lanes = self.lanes.len();
        let mut first = First {
            zero: vec![false; entries * lanes],
            loss: 0,
        };
        let all: Vec<(&Rational, usize)> = (0..lanes).map(|lane| (x, lane)).collect();
        let results = all.chunks(LANES).flat_map(|at| self.pairs(at, lengths));
        for (lane, result) in results.enumerate() {
            let (values, short) = result.ok()?;
            for (entry, ((value, loss), short)) in values.iter().zip(&short).enumerate() {
                // What vanishes is noise, and the noise is smaller in the longer replay by the
                // difference of the lengths.
                let shrinks = match (size(value), size(short)) {
                    (Some(long), Some(short)) => {
                        short - long > (lengths[0] - lengths[1]) as i32 / 2
                    }
                    (None, _) => true,
                    (_, None) => false,
                };
                match loss {
                    Some(loss) => first.loss = first.loss.max(*loss),
                    None if shrinks => first.zero[entry * lanes + lane] = true,
                    None => {
                        let (row, column) = self.source.pattern.entries()[entry];
                        return Some(Err(format!(
                            "entry ({row}, {column}) of the matrix is not zero in lane {lane}, \
                             but too far below the other numbers of its elimination"
                        )));
                    }
                }
            }
        }
        Some(Ok(first))
    }

    /// The values of a few lanes at some points, good to `bits` bits; `None` at a pole. The
    /// first two replays are common, longer ones are made for the lanes that need them.
    fn settle(
        &self,
        at: &[(&Rational, usize)],
        bits: u32,
        first: &First,
    ) -> Vec<Option<Vec<Pair>>> {
        let lengths = |loss: u32| {
            let short = loss + DISTURBANCE + CONCLUSIVE as u32 + 8;
            [(bits + loss + MARGIN).max(short + 32), short]
        };
        let start = first.loss + 8;
        let results = self.pairs(at, lengths(start));
        let lanes = at.iter().zip(results).map(|(&(x, lane), result)| {
            let (mut loss, mut result) = (start, result);
            loop {
                loss = match self.judge(result, lane, loss, first) {
                    Ok(values) => return Some(values),
                    Err(more) => more?,
                };
                let lengths = lengths(loss);
                if lengths[0] > LONGEST {
                    return None;
                }
                result = self.pairs(&[(x, lane)], lengths).pop()?;
            }
        });
        lanes.collect()
    }

    /// The values of a lane if none has lost more than `loss` bits. Otherwise a loss with
    /// which to try again, or `None` at a pole.
    fn judge(
        &self,
        result: PairResult,
        lane: usize,
        loss: u32,
        first: &First,
    ) -> std::result::Result<Vec<Pair>, Option<u32>> {
        let values = match result {
            Err(Unsettled::Denominator) => return Err(None),
            Err(Unsettled::Loss) => return Err(Some(2 * loss + 64)),
            Ok((values, _)) => values,
        };
        let (mut out, mut worst) = (Vec::with_capacity(values.len()), 0);
        for (entry, (value, lost)) in values.into_iter().enumerate() {
            if first.zero[entry * self.lanes.len() + lane] {
                out.push(zero(1));
                continue;
            }
            worst = worst.max(lost.ok_or(Some(2 * loss + 64))?);
            out.push(value);
        }
        if worst > loss {
            return Err(Some(worst + 8));
        }
        Ok(out)
    }

    /// Samples at a few points, with their lanes side by side in the vectors.
    fn together(
        &self,
        points: &[Rational],
        bits: u32,
        out: &mut [SampleValues],
    ) -> Result<Vec<SampleReport>> {
        let first = self.first()?;
        let lanes = self.lanes.len();
        let mut reports = vec![SampleReport::default(); points.len()];
        let all = points
            .iter()
            .flat_map(|x| (0..lanes).map(move |lane| (x, lane)));
        let all: Vec<(&Rational, usize)> = all.collect();
        let values = all
            .chunks(LANES)
            .flat_map(|at| self.settle(at, bits, first));
        for (index, values) in values.enumerate() {
            let (point, lane) = (index / lanes, index % lanes);
            let Some(values) = values else {
                reports[point].pole = true;
                continue;
            };
            for (entry, [re, im]) in values.into_iter().enumerate() {
                let bits = re.prec();
                let set = out[point].set(entry, lane, &Complex::with_val(bits, (re, im)));
                set.map_err(|error| at_point(error, &points[point]))?;
            }
        }
        Ok(reports)
    }
}

impl LineConnection for ComplexLine<'_> {
    fn pattern(&self) -> &BlockPattern {
        &self.source.pattern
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
        let together = (LANES / self.lanes.len()).clamp(1, most);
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

#[cfg(test)]
mod tests {
    use super::super::tests::complex_example;
    use super::*;

    #[test]
    fn limbs_and_ordinary_numbers_agree_in_the_complex_plane() {
        // Five lanes at two points share two vectors. The lengths decide which numbers a
        // replay takes; every lane has to give the same alone.
        let (source, line, lanes) = complex_example();
        let complex = ComplexLine::new(&source, &line, &lanes).unwrap();
        let points = [Rational::from((3, 7)), Rational::from((9, 10))];
        let all = points
            .iter()
            .flat_map(|x| (0..5).map(move |lane| (x, lane)));
        let all: Vec<(&Rational, usize)> = all.collect();
        for at in all.chunks(LANES) {
            let limbs = complex.pairs(at, [300, 200]);
            // The same bits with the instructions of every processor.
            for bits in [[150, 100], [300, 200], [624, 312]] {
                let all = Way::all().into_iter().map(|way| {
                    let mut one = ComplexLine::new(&source, &line, &lanes).unwrap();
                    one.way = way;
                    let pairs = one.pairs(at, bits).into_iter().map(|pair| pair.ok());
                    pairs.collect::<Vec<_>>()
                });
                let all: Vec<_> = all.collect();
                assert!(all.iter().all(|other| *other == all[0]), "{bits:?}");
            }
            let ordinary = complex.pairs(at, [1000, 800]);
            for ((limbs, ordinary), &one) in limbs.into_iter().zip(ordinary).zip(at) {
                let (Ok((limbs, short)), Ok((ordinary, _))) = (limbs, ordinary) else {
                    panic!("a pivot vanishes");
                };
                let alone = complex.pairs(&[one], [300, 200]).pop().unwrap();
                assert!(alone.is_ok_and(|(values, other)| values == limbs && other == short));
                let mut compared = 0;
                for ((value, loss), (exact, known)) in limbs.iter().zip(&ordinary) {
                    assert_eq!(loss.is_some(), known.is_some());
                    if let Some(loss) = loss {
                        let good = 312 - MARGIN as i32 - *loss as i32;
                        assert!(agreement(exact, value).unwrap() >= good);
                        compared += 1;
                    }
                }
                assert!(compared > 0);
            }
        }
    }
}
