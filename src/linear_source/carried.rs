//! One replay that carries its own loss.
//!
//! The other way needs two replays: one for the values and a disturbed one that
//! shows how far a change of the last bits goes. Here every number has beside its
//! limbs one binary64 number per lane, in units of the last place: how far it moves,
//! to first order, if every number of every row is changed at random by up to
//! [`INJECT`] such units before it is used. At the end this is the loss. The first
//! order is enough as long as no pivot moves by a noticeable part of itself, which
//! is tested ([`Carried::loose`]).
//!
//! Such a replay does not see a fault of the arithmetic, which a second one would
//! see. So every row also has a checksum among its entries, the sum of its numbers
//! with one weight per column. It goes through the same steps as they do, and in a
//! finished target it has to be the sum again, up to the errors that the disturbance
//! tells. This sees a wrong number, factor or pivot, wherever it happens, if it
//! changes a target by more than its errors.
//!
//! If anything is not as it should be the replay says so, and the caller takes the
//! other way.
use super::limbs::{
    self, HEADROOM, LANES, LIMB_BITS, LIMB_MASK, Lanes, NO_EXPONENT, Number, RESCALE_BITS,
    products_between_carries,
};
use super::loss::CONCLUSIVE;
use super::mix;
use super::program::{Layout, Program};
use crate::collocation::SampleValues;
use crate::wide::{Way, by_way};

/// Sign of a limb of 52 bits.
const SIGN: u64 = 1 << (LIMB_BITS - 1);
/// Items of the store before the entries of a row: two with the prepared pivot, its
/// binary64 value and its disturbance, and the checksum, which is used as an entry.
pub(super) const HEADER: usize = 3;
/// Units in the last place by which every number is disturbed at most.
const INJECT: f64 = 8.0;
/// Mark of the first number that goes to a slot of a row.
const FIRST: u16 = 1 << 15;
/// Rows with more slots are left to the other way: a slot and a place have 15 bits.
const MOST_SLOTS: usize = 1 << 14;
/// Rows with more terms of the equations in one slot are left to the other way.
const MOST_TERMS: u32 = 1 << 10;
/// Rows with more steps are cleared at the start, since the steps between two
/// carries go over all slots.
const LONG: usize = products_between_carries(limbs::MAX_LIMBS);
/// Bits of the weights, and by how many the checksum is scaled down, so that it stays
/// in the range of the numbers.
const WEIGHT: u32 = 8;
const SCALE: u32 = 16;
/// What the error of a checksum may be over its disturbance before it is called
/// wrong. It has to stay below the margin of the judgement.
const NOISE: f64 = 256.0;
/// Items that are read ahead into the first and the second cache.
const AHEAD: (usize, usize) = (12, 200);

#[derive(Clone, Copy)]
pub(super) struct Step {
    pub slot: u32,
    pub at: u32,
    /// Entries of the stored row, and how many of them are used, with the checksum: the
    /// others go to columns that cancel.
    pub length: u32,
    pub used: u32,
}

#[derive(Clone, Copy)]
pub(super) struct Row {
    pub row: u32,
    pub at: u32,
    pub count: u32,
    pub slots: u32,
    /// The most terms of the equation in one slot.
    pub together: u32,
    /// Ends in the lists of all rows.
    pub terms: u32,
    pub steps: u32,
}

/// The rows of a program as one stream, in the order of a schedule. Slot 0 of a
/// working row is the checksum, slot 1 the pivot; then come the entries and at the
/// end the numbers that are eliminated. Columns that are known to cancel have none.
#[derive(Default)]
pub(super) struct Stream {
    pub rows: Vec<Row>,
    /// Slot, number and weight.
    pub terms: Vec<(u32, u32, u32)>,
    pub steps: Vec<Step>,
    /// For every used entry of a step its place in the stored row, from the checksum
    /// on, and its slot.
    pub places: Vec<(u16, u16)>,
    /// Of the entries of every target.
    pub weights: Vec<u16>,
    pub pivots: usize,
    pub size: usize,
}

/// A slot without its mark.
#[inline(always)]
pub(super) fn slot_of(marked: u32) -> usize {
    (marked & u32::from(FIRST - 1)) as usize
}

/// The weight of a column. All lie within a factor two.
fn weight(column: u32) -> u16 {
    let top = 1 << (WEIGHT - 1);
    (mix(u64::from(column) + 0x5bd1) >> 40) as u16 & (top - 1) | top
}

impl Stream {
    /// `None` if a row has too many numbers.
    fn new(program: &Program, layout: &Layout, schedule: &[u32]) -> Option<Self> {
        let mut out = Self {
            pivots: program.pivots,
            size: layout.size,
            ..Self::default()
        };
        let mut place = vec![0_u32; program.known()];
        for &row in schedule {
            let index = row as usize;
            let entries = program.entries.get(index);
            let steps = program.steps.get(index);
            let is_pivot = index < program.pivots;
            let slots = 2 + entries.len() + steps.len();
            if slots >= MOST_SLOTS {
                return None;
            }
            for (&column, slot) in entries.iter().chain(steps).zip(2..) {
                place[column as usize] = slot;
            }
            if is_pivot {
                place[index] = 1;
            } else {
                out.weights.extend(entries.iter().map(|&c| weight(c)));
            }
            let mut together = vec![0_u32; slots];
            let mut seen = vec![steps.len() >= LONG; slots];
            let mut first = |slot: u32| !std::mem::replace(&mut seen[slot as usize], true);
            for &(column, number) in program.terms.get(index) {
                let slot = place[column as usize];
                together[slot as usize] += u32::from(slot > 0);
                let mark = u32::from(slot > 0 && first(slot)) * u32::from(FIRST);
                let weight = weight(column).into();
                out.terms.push((slot | mark, number, weight));
            }
            let together = together.into_iter().max().unwrap_or(0);
            if together > MOST_TERMS {
                return None;
            }
            for &step in steps {
                let columns = program.entries.get(step as usize);
                let before = out.places.len();
                out.places.push((0, 0));
                for (&column, item) in columns.iter().zip(1..) {
                    let slot = place[column as usize];
                    if slot > 0 {
                        let slot = slot as u16 | u16::from(first(slot)) * FIRST;
                        out.places.push((item, slot));
                    }
                }
                out.steps.push(Step {
                    slot: place[step as usize],
                    at: layout.at[step as usize],
                    length: columns.len() as u32,
                    used: (out.places.len() - before) as u32,
                });
            }
            for &column in entries.iter().chain(steps) {
                place[column as usize] = 0;
            }
            if is_pivot {
                place[index] = 0;
            }
            out.rows.push(Row {
                row,
                at: if is_pivot { layout.at[index] } else { u32::MAX },
                count: entries.len() as u32,
                slots: slots as u32,
                together,
                terms: out.terms.len() as u32,
                steps: out.steps.len() as u32,
            });
        }
        Some(out)
    }
}

/// The two streams of a program, and the instructions to run them with.
pub(super) struct Streams {
    pub fixed: Stream,
    pub moving: Stream,
    pub layout: Layout,
    pub way: Way,
}

impl Streams {
    pub(super) fn new(program: &Program, way: Way) -> Option<Self> {
        let layout = program.layout(HEADER);
        Some(Self {
            fixed: Stream::new(program, &layout, &layout.fixed)?,
            moving: Stream::new(program, &layout, &layout.schedule)?,
            layout,
            way,
        })
    }
}

/// The numbers of one replay: `K` limbs, `S = K + 1` vectors for a number with its
/// disturbance, and `T = K + 2` for one of the working row, which has a guard limb.
pub(super) struct Space<const K: usize, const S: usize, const T: usize> {
    work: Vec<[Lanes; T]>,
    store: Vec<[Lanes; S]>,
}

impl<const K: usize, const S: usize, const T: usize> Space<K, S, T> {
    pub(super) fn new(size: usize) -> Self {
        Self {
            work: vec![],
            store: vec![[Lanes::default(); S]; size],
        }
    }
}

/// What a replay says about itself, per lane.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(super) struct Carried {
    /// Bits that the smallest pivot lies below the largest number of its row.
    pub lost: [u32; LANES],
    /// The largest disturbance of a pivot, relative to it, in units `2^(-52 K)`.
    pub loose: [f64; LANES],
    /// Lanes in which a checksum was wrong.
    pub wrong: u8,
}

impl Carried {
    pub(super) fn with(&self, other: &Self) -> Self {
        Self {
            lost: std::array::from_fn(|l| self.lost[l].max(other.lost[l])),
            loose: std::array::from_fn(|l| self.loose[l].max(other.loose[l])),
            wrong: self.wrong | other.wrong,
        }
    }
}

/// A finished target: `value = work / 2^(52 (K + 1)) * 2^unit`. The limbs have
/// carries still; the last vector is the disturbance, in units `2^(-52 K)`.
pub(super) trait Output<const T: usize> {
    fn target(&mut self, target: usize, work: &mut [[Lanes; T]], unit: &[i32; LANES]);
}

/// For tests: a fault that is put into the numbers of a replay.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Fault {
    pub place: Place,
    /// Limb, counted from the lowest one of a stored number, bit and lane.
    pub limb: usize,
    pub bit: u32,
    pub lane: usize,
}

/// Where a fault is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Place {
    /// The first entry of the working row after a step, by the number of all steps.
    Work(usize),
    /// The factor of a step.
    Factor(usize),
    /// The middle entry of a stored row, by its number in the stream.
    Stored(usize),
    /// The prepared pivot of a row.
    Pivot(usize),
    /// The number of a coefficient.
    Number(usize),
    /// A finished value, by its number in the sample.
    Value(usize),
}

/// Run a stream. `seed` starts the random numbers, not zero in any lane. `fault` is
/// for tests.
pub(super) fn run<const K: usize, const S: usize, const T: usize, const CHECK: bool>(
    streams: &Streams,
    fixed: bool,
    numbers: &[Number<K>],
    space: &mut Space<K, S, T>,
    seed: Lanes,
    fault: Option<Fault>,
    out: &mut impl Output<T>,
) -> Carried {
    let stream = if fixed {
        &streams.fixed
    } else {
        &streams.moving
    };
    assert!(const { S == K + 1 && T == K + 2 && K >= 3 && K <= limbs::MAX_LIMBS });
    assert!(stream.size <= space.store.len());
    // All items of the store and all slots come from the layout and the program, which
    // made them for a store of this size; the working row has the slots of the longest
    // row. That makes the calls sound.
    match fault {
        None => by_way!(
            streams.way,
            run::<K, S, T, CHECK, false>(stream, numbers, space, seed, None, out)
        ),
        _ => by_way!(
            streams.way,
            run::<K, S, T, CHECK, true>(stream, numbers, space, seed, fault, out)
        ),
    }
}

/// The values of one replay on their way to a sample, and their losses.
pub(super) struct Entries<'a> {
    /// Number of the first entry of every target.
    pub first: &'a [usize],
    /// First lane of the vector, and the lanes of the sample.
    pub lanes: (usize, usize),
    /// Entries that vanish on the line, for all lanes of the first, then of the next.
    pub zero: &'a [bool],
    pub out: &'a mut SampleValues,
    /// For tests, a value that is changed on its way.
    pub fault: Option<Fault>,
    /// The largest loss of an entry in every lane; nothing if an entry is not known.
    pub loss: Option<[u32; LANES]>,
}

/// 64 bits of a number with limbs of 52 bits, from the bit `at` on.
#[inline(always)]
fn word(limbs: &[u64], at: i32) -> u64 {
    if at < 0 {
        return if at > -64 { word(limbs, 0) << -at } else { 0 };
    }
    let (first, by) = (at as usize / 52, at as u32 % 52);
    let limb = |i: usize| limbs.get(i).copied().unwrap_or(0);
    let low = limb(first) >> by | limb(first + 1) << (52 - by);
    if by > 40 {
        low | limb(first + 2) << (104 - by)
    } else {
        low
    }
}

impl<const T: usize> Output<T> for Entries<'_> {
    fn target(&mut self, target: usize, work: &mut [[Lanes; T]], unit: &[i32; LANES]) {
        let (limbs, bits) = (T - 1, LIMB_BITS as i32 * (T as i32 - 2));
        for (item, entry) in work.iter().enumerate() {
            let entry_number = self.first[target] + item;
            for l in 0..LANES {
                let index = entry_number * self.lanes.1 + self.lanes.0 + l;
                if self.zero[index] {
                    self.out.put(index, false, None, |_| 0);
                    continue;
                }
                let mut size = [0; limbs::MAX_LIMBS + 1];
                let negative = (entry[limbs - 1].0[l] as i64) < 0;
                let mut borrow = u64::from(negative);
                let flip = if negative { LIMB_MASK } else { 0 };
                for i in 0..limbs {
                    let limb = ((entry[i].0[l] & LIMB_MASK) ^ flip) + borrow;
                    (size[i], borrow) = (limb & LIMB_MASK, limb >> LIMB_BITS);
                }
                // A value above the range has bits beyond the limbs: it needs the top
                // limb as it is.
                size[limbs - 1] = (entry[limbs - 1].0[l] as i64).unsigned_abs()
                    - u64::from(negative && size[..limbs - 1].iter().any(|&x| x != 0));
                let Some(top) = (0..limbs).rev().find(|&i| size[i] != 0) else {
                    self.loss = None;
                    return;
                };
                let length = 52 * top as i32 + 64 - size[top].leading_zeros() as i32;
                let moved = f64::from_bits(entry[T - 1].0[l]);
                // Its disturbance is below 2^moved units of the last place.
                let moved = (moved.to_bits() >> 52 & 0x7ff) as i32 - 1022;
                let loss = moved - (length - 1 - LIMB_BITS as i32) + bits;
                let exponent = length + unit[l] - bits - LIMB_BITS as i32;
                if loss > bits - CONCLUSIVE as i32 || exponent.unsigned_abs() > 1 << 26 {
                    self.loss = None;
                    return;
                }
                if let Some(worst) = &mut self.loss {
                    worst[l] = worst[l].max(loss.max(0) as u32);
                }
                let size = &size[..limbs];
                self.out.put(index, negative, Some(exponent), |from_top| {
                    word(size, length - 64 * (from_top as i32 + 1))
                });
                if let Some(fault) = self.fault.filter(|x| x.place == Place::Value(index)) {
                    self.out.spoil(index, fault.limb, fault.bit);
                }
                // Read it back: nothing else sees a fault from here on.
                let words = self.out.mantissa(index);
                let from = length - 64 * words.len() as i32;
                for (i, &limb) in size.iter().enumerate() {
                    let at = 52 * i as i32 - from;
                    if at >= 0 && at < 64 * words.len() as i32 {
                        let (at, by) = (at as usize / 64, at as u32 % 64);
                        let next = words.get(at + 1).copied().unwrap_or(0);
                        let low = words[at] >> by | next << 1 << (63 - by);
                        if low & LIMB_MASK != limb {
                            self.loss = None;
                            return;
                        }
                    }
                }
            }
            if self.loss.is_none() {
                return;
            }
        }
    }
}

/// The kernels with the instructions of AVX-512.
#[cfg(target_arch = "x86_64")]
mod avx512 {
    use super::*;
    use crate::wide::avx512::*;
    include!("carried/kernel.rs");
}

/// The same with AVX2 and FMA.
#[cfg(target_arch = "x86_64")]
#[allow(unused_unsafe)]
mod avx2 {
    use super::*;
    use crate::wide::avx2::*;
    include!("carried/kernel.rs");
}

/// The same without special instructions.
#[allow(unused_unsafe)]
mod plain {
    use super::*;
    use crate::wide::plain::*;
    include!("carried/kernel.rs");
}
