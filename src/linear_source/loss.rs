//! What an entry lost at one point, and numbers that are long enough for it.
//!
//! Every row of a replay has one unit per lane, set by the largest number that
//! the row has held, and all its numbers are rounded relative to this unit: a
//! small one and a zero as much as a large one. The *loss* of an entry, in one
//! lane at one point, is by how many bits more the entry changes, relative to its
//! own size, than the rows are disturbed relative to their units. By this
//! definition it contains an entry that is small in its row, a cancellation in
//! the entry itself, and the product of all small pivots on the way to it.
//!
//! No bookkeeping carries this along the pivots: the largest loss of a pivot is
//! too small for a chain of them, and a product of worst cases grows with every
//! step. The elimination carries it itself. A second, shorter replay changes every
//! number of every row at random by up to `2^16` units in the last place, more
//! than the roundings of the row together. How far it lies from the value is the
//! loss.
//!
//! These changes can cancel in an entry. They must not do so more often than their
//! size makes likely, `m` bits in one of `2^m` entries. With whole units and two
//! replays of one length a sum of changes is exactly zero in one of some 10^5 cases,
//! whatever its terms are multiplied with, and then any loss is hidden. So the value
//! is always at least one limb longer than the disturbed replay, and a change has 64
//! random bits, 47 of them below the last place, when a number is used in its row and
//! in the entries of a target. The numbers of a finished pivot row are rounded to the
//! last place, where about 6 of the 47 are left. One of them could still be equal to
//! its true value if that is a short binary number; so all of them are made odd. Then
//! it differs from a short value by one last place at least, and what one number of a
//! pivot row hides is less than the size of a change, 16 bits.
//!
//! There are five rules, and all entries, words and relations use them here:
//!
//! * Agreement means 32 leading bits of a number that is not zero. Two zeros agree
//!   in nothing.
//! * Agreement far below the last place of the disturbed replay is an accident, and
//!   no loss of zero. The two replays are repeated with longer and other numbers.
//! * An entry without this agreement is unknown. Either exact arithmetic with
//!   residues shows that it is zero, or longer numbers are taken until it agrees.
//! * The pivots of the two replays agree in 8 leading bits, or longer numbers are
//!   taken. Where a pivot is nothing but noise the numbers can come close to a limit
//!   that does not depend on the noise. Then both replays agree in a wrong entry.
//! * What was found at other points serves to guess the lengths only.
//!
//! The loss is an estimate and no bound: a random number can be small by accident.
//! In random systems, wide rows and chains of 5 to 34 small pivots the true
//! roundings exceeded the loss of an entry by `m` bits in a fraction of about
//! `0.15 * 2^-m` of the entries, for all `m` that 800000 entries can show. With
//! [`MARGIN`] this leaves one entry in 10^7 whose last bit may be wrong.
use super::lengths::{Exact, MOST, Plan, Table, Values, agreement, bits_of, limbs_for, rounded};
use super::limbs::LIMB_BITS;
use super::replay::DISTURBANCE;
use crate::collocation::SampleValues;
use rug::Float;
use std::collections::HashMap;

/// Leading bits that have to agree before a difference tells the loss.
pub(super) const CONCLUSIVE: u32 = 32;
/// Leading bits in which every pivot has to agree.
const FIRM: u32 = 8;
/// Bits kept beyond the loss, for a random number that is small by accident.
pub(super) const MARGIN: u32 = 20;
/// Bits that a replay which carries its loss must have beyond the wanted ones and that
/// loss, after the length was rounded up to whole limbs; otherwise it gets one limb
/// more. The carried loss of a single entry was up to 17 bits too small in 31 million.
pub(super) const IN_HAND: u32 = 24;
/// Bits by which the loss may exceed the guess before the disturbed replay is
/// repeated with longer numbers.
const SPARE: u32 = 8;
/// The longest disturbed replay.
const LONGEST: usize = 64;
/// Leading bits beyond those of the disturbed replay in which nothing agrees by
/// right: the chance is `2^-48` for an entry that lost nothing.
const ACCIDENT: u32 = 32;

/// Numbers of limbs of the two replays of one point. The value is always the longer
/// one.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Lengths {
    pub value: usize,
    pub disturbed: usize,
}

impl Lengths {
    /// Lengths for `bits` good bits of entries that lose about `loss` bits.
    pub(super) fn new(bits: u32, loss: u32) -> Self {
        let disturbed = limbs_for(loss + DISTURBANCE + CONCLUSIVE + SPARE);
        Self {
            disturbed,
            value: limbs_for(bits + loss + MARGIN).max(disturbed + 1),
        }
    }

    /// The next longer ones, long enough for a pivot with this loss.
    fn longer(self, pivot: u32) -> Self {
        let more = self.disturbed + self.disturbed.div_ceil(3);
        let known = limbs_for(pivot + DISTURBANCE + CONCLUSIVE + SPARE);
        // The longest limbs are tried before ordinary numbers, also for the value.
        let limbs = MOST - 1;
        let next = if self.disturbed < limbs {
            limbs
        } else {
            LONGEST
        };
        let disturbed = more.max(known).min(next);
        Self {
            disturbed,
            value: self.value.max(disturbed + 1),
        }
    }
}

/// Limbs of the first replay that carries its loss, for a guess of the loss.
pub(super) fn first_limbs(bits: u32, guess: u32) -> usize {
    limbs_for(bits + guess + MARGIN)
}

/// Limbs that it has to have with the loss that it found.
pub(super) fn needed(bits: u32, loss: u32) -> usize {
    limbs_for(bits + loss + IN_HAND)
}

/// The largest loss with its lane.
pub(super) fn worst(losses: &[u32]) -> (u32, usize) {
    let lanes = losses.iter().copied().zip(0..);
    lanes.max().unwrap_or_default()
}

/// Entries that are good to the bits that were asked for.
#[derive(Clone, Debug)]
pub(super) struct Settled {
    /// All lanes of the first entry, then of the next.
    pub values: Vec<Float>,
    /// Limbs of these values.
    pub limbs: usize,
    /// The largest loss of an entry, and its lane.
    pub loss: (u32, usize),
    /// Bits that all values have beyond their loss, by this estimate.
    pub good: u32,
    /// The loss from which the lengths at other points are guessed.
    pub guess: u32,
}

/// Why the entries at a point stay unknown.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Unknown {
    /// A pivot is zero there, or too small for the longest numbers.
    Pivot(Option<usize>),
    /// An entry is not zero, but too small in its row for the longest numbers.
    Entry(usize, usize),
}

/// Which entries of one point are zero, by residues, once for every lane.
struct Zeros<'a> {
    plan: &'a Plan<'a>,
    at: &'a Values,
    known: &'a [bool],
    lanes: HashMap<usize, Option<Exact>>,
}

impl Zeros<'_> {
    fn exact(&mut self, lane: usize) -> Option<&Exact> {
        let (plan, at) = (self.plan, self.at);
        let exact = self.lanes.entry(lane);
        exact.or_insert_with(|| plan.exact(lane, at, None)).as_ref()
    }

    /// Whether an entry is zero. Without a pivot the residues say nothing.
    fn contain(&mut self, entry: usize, lane: usize) -> bool {
        let exact = self.exact(lane);
        exact.is_some_and(|exact| exact.zero_pivot.is_none() && exact.zero[entry])
    }

    /// A pivot that is zero in some lane.
    fn pivot(&mut self) -> Option<usize> {
        (0..self.plan.lanes).find_map(|lane| self.exact(lane)?.zero_pivot)
    }
}

impl Plan<'_> {
    /// The entries at one point in one replay that carries its own loss, straight into
    /// a sample; returns the limbs and the largest loss with its lane. `None` if this needs the other way:
    /// no such processor or lanes, a checksum that is wrong, a pivot that vanishes or
    /// nearly does, or an entry that is not known.
    pub(super) fn settle_at_once(
        &self,
        at: &Values,
        zero: &[bool],
        bits: u32,
        guess: u32,
        out: &mut SampleValues,
    ) -> Option<(usize, (u32, usize))> {
        let mut limbs = first_limbs(bits, guess);
        loop {
            let loss = worst(&self.settle_with(limbs, at, zero, out)?);
            let needed = needed(bits, loss.0);
            if needed <= limbs {
                return Some((limbs, loss));
            }
            limbs = needed;
        }
    }

    /// One replay of this kind: the loss in every lane.
    pub(super) fn settle_with(
        &self,
        limbs: usize,
        at: &Values,
        zero: &[bool],
        out: &mut SampleValues,
    ) -> Option<Vec<u32>> {
        if limbs > MOST {
            return None;
        }
        self.carried(limbs, &rounded(at, limbs), zero, out)
    }

    /// The entries at one point, good to `bits` bits relative to each of them.
    /// `zero` marks those that are known to vanish. `first` are the two replays,
    /// the value and the disturbed one, if they were made with others.
    pub(super) fn settle(
        &self,
        at: &Values,
        zero: &[bool],
        bits: u32,
        guess: Lengths,
        first: Option<(Table, Table)>,
    ) -> Result<Settled, Unknown> {
        let mut lengths = guess;
        let mut zeros = Zeros {
            plan: self,
            at,
            known: zero,
            lanes: HashMap::new(),
        };
        let mut first = first;
        loop {
            let (value, disturbed) = first.take().unwrap_or_else(|| {
                let at = rounded(at, lengths.value);
                let value = self.table(lengths.value, None, &at);
                (value, self.table(lengths.disturbed, Some(bits), &at))
            });
            let mut why = Unknown::Pivot(None);
            let usable = value.usable() && disturbed.usable();
            if usable && value.has_pivots_of(&disturbed, FIRM) {
                match self.loss(&value, &disturbed, &mut zeros) {
                    Err(entry) => why = entry,
                    Ok((loss, zero)) => {
                        if let Some(settled) = self.long_enough(&value, loss, &zero, bits, at) {
                            return Ok(settled);
                        }
                    }
                }
            } else if let Some(pivot) = zeros.pivot() {
                return Err(Unknown::Pivot(Some(pivot)));
            }
            if lengths.disturbed >= LONGEST {
                return Err(why);
            }
            let pivot = value.pivots.lost.max(disturbed.pivots.lost);
            lengths = lengths.longer(pivot.min(bits_of(LONGEST)));
        }
    }

    /// The largest loss of an entry with its lane, and which entries are zero; or an
    /// entry that is unknown.
    fn loss(
        &self,
        value: &Table,
        disturbed: &Table,
        zeros: &mut Zeros,
    ) -> Result<((u32, usize), Vec<bool>), Unknown> {
        let (mut worst, mut zero) = ((0, 0), vec![false; value.values.len()]);
        let pairs = disturbed.values.iter().zip(&value.values);
        for (index, (disturbed_value, value)) in pairs.enumerate() {
            let (entry, lane) = (index / self.lanes, index % self.lanes);
            if zeros.known[index] {
                zero[index] = true;
                continue;
            }
            let agree = agreement(disturbed_value, value);
            let bits = bits_of(disturbed.limbs);
            if agree > bits + ACCIDENT {
                return Err(Unknown::Entry(entry, lane));
            } else if agree >= CONCLUSIVE {
                let loss = (bits - DISTURBANCE).saturating_sub(agree);
                worst = worst.max((loss, lane));
            } else if zeros.contain(entry, lane) {
                zero[index] = true;
            } else {
                return Err(Unknown::Entry(entry, lane));
            }
        }
        Ok((worst, zero))
    }

    /// The values if they are long enough for this loss, or longer ones. `None` if
    /// these differ from the shorter ones by more than the loss allows.
    fn long_enough(
        &self,
        table: &Table,
        loss: (u32, usize),
        zero: &[bool],
        bits: u32,
        at: &Values,
    ) -> Option<Settled> {
        let good = |table: &Table| bits_of(table.limbs).saturating_sub(loss.0 + MARGIN);
        let needed = limbs_for(bits + loss.0 + MARGIN);
        let mut table = std::borrow::Cow::Borrowed(table);
        if needed > table.limbs {
            let longer = self.table(needed, None, &rounded(at, needed));
            let pairs = table.values.iter().zip(&longer.values).zip(zero);
            let least = good(&table).max(1);
            let agree = |((short, long), zero): ((&Float, &Float), &bool)| {
                *zero || agreement(short, long) >= least
            };
            if !longer.usable() || !pairs.into_iter().all(agree) {
                return None;
            }
            table = std::borrow::Cow::Owned(longer);
        }
        let values = table.values.iter().zip(zero);
        let or_zero = |(value, zero): (&Float, &bool)| {
            if *zero {
                Float::new(LIMB_BITS)
            } else {
                value.clone()
            }
        };
        Some(Settled {
            limbs: table.limbs,
            loss,
            good: good(&table),
            guess: loss.0.max(table.pivots.lost),
            values: values.map(or_zero).collect(),
        })
    }
}
