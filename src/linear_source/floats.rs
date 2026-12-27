//! Replay of a recorded elimination with ordinary multi-precision numbers, one
//! lane at a time: for lengths beyond those of the limbs, and as a second
//! arithmetic against which the limbs are compared once for every line.
use super::limbs::HEADROOM;
use super::program::{Engine, Layout, Program};
use super::replay::DISTURBANCE;
use rug::Float;

/// The numbers of one replay.
struct FloatEngine<'a> {
    numbers: &'a [Float],
    zero: Float,
    work: Vec<Float>,
    /// Every row: the inverse of the pivot, then the entries.
    store: Vec<Float>,
    /// Exponent of the largest number that the row in work has contained.
    largest: Option<i32>,
    /// State of the random numbers of a disturbed replay.
    random: Option<u64>,
    kept: &'a mut dyn FnMut(usize, i32, Option<i32>),
    out: &'a mut dyn FnMut(usize, usize, Float),
}

impl FloatEngine<'_> {
    /// Change some entries of the working row at random, as a replay with limbs
    /// does it: relative to the largest number of the row and not to their own.
    fn disturb(&mut self, slots: std::ops::Range<usize>) {
        let (Some(state), Some(largest)) = (&mut self.random, self.largest) else {
            return;
        };
        let bits = self.zero.prec() as i32;
        for entry in &mut self.work[slots] {
            *state ^= *state << 13;
            *state ^= *state >> 7;
            *state ^= *state << 17;
            let mut change = Float::with_val(64, *state as i64);
            change <<= largest + (HEADROOM + DISTURBANCE) as i32 - bits - 63;
            *entry += change;
        }
    }
}

impl Engine for FloatEngine<'_> {
    const EXTRA: usize = 1;

    fn begin(&mut self, slots: usize, terms: &[(u32, u32)], place: &[u32]) {
        self.work.clear();
        self.work.resize(slots, self.zero.clone());
        self.largest = None;
        for &(column, number) in terms {
            let entry = &mut self.work[place[column as usize] as usize];
            *entry += &self.numbers[number as usize];
            self.largest = self.largest.max(entry.get_exp());
        }
    }

    fn step(&mut self, slot: usize, at: usize, columns: &[u32], _: usize, place: &[u32]) {
        self.disturb(slot..slot + 1);
        let factor = Float::with_val(self.zero.prec(), &self.work[slot] * &self.store[at]);
        for (value, &column) in self.store[at + 1..].iter().zip(columns) {
            let entry = &mut self.work[place[column as usize] as usize];
            *entry -= &factor * value;
            self.largest = self.largest.max(entry.get_exp());
        }
    }

    fn keep(&mut self, row: usize, at: usize, count: usize) {
        self.disturb(1..count + 2);
        (self.kept)(row, self.largest.unwrap_or(0), self.work[1].get_exp());
        self.store[at] = Float::with_val(self.zero.prec(), self.work[1].recip_ref());
        for (stored, entry) in self.store[at + 1..]
            .iter_mut()
            .zip(&mut self.work[2..count + 2])
        {
            std::mem::swap(stored, entry);
        }
    }

    fn target(&mut self, target: usize, count: usize) {
        self.disturb(2..count + 2);
        for (item, value) in self.work[2..count + 2].iter_mut().enumerate() {
            let value = std::mem::replace(value, self.zero.clone());
            (self.out)(target, item, value);
        }
    }
}

/// Places for [`replay`].
pub(crate) fn layout(program: &Program) -> Layout {
    program.layout(FloatEngine::EXTRA)
}

/// Replay `program` with one number for every coefficient and `bits` bits; with a
/// state of random numbers, which must not be zero, every number of a row is
/// disturbed.
///
/// Every pivot row goes to `kept(row, largest, pivot)` with the exponents of its
/// pivot and of the largest number that it has contained, and every entry of a
/// target to `out(target, item, value)`.
pub(crate) fn replay(
    program: &Program,
    layout: &Layout,
    numbers: &[Float],
    bits: u32,
    random: Option<u64>,
    kept: &mut dyn FnMut(usize, i32, Option<i32>),
    out: &mut dyn FnMut(usize, usize, Float),
) {
    let zero = Float::new(bits);
    let mut engine = FloatEngine {
        numbers,
        work: vec![],
        store: vec![zero.clone(); layout.size],
        zero,
        largest: None,
        random,
        kept,
        out,
    };
    let mut place = vec![];
    program.run(layout, true, &mut engine, &mut place);
    program.run(layout, false, &mut engine, &mut place);
}
