//! Replays of one program on one line with numbers of any length.
use super::Random;
use super::coefficient::residue;
use super::control::ModularReplay;
use super::floats;
use super::limbs::{LANES, LIMB_BITS, Lanes, Number, join, settled};
use super::program::{Layout, Program};
use super::record::{PRIME, Residue};
use super::replay::{PIVOT_ITEMS, Replay, Sink, Space};
use rug::{Float, Rational};
use std::sync::{Mutex, OnceLock};
use symbolica::domains::{Ring, finite_field::Zp64};

/// Numbers of limbs with an arithmetic of their own. Longer replays use ordinary
/// numbers.
const FEWEST: usize = 3;
pub(super) const MOST: usize = 12;

/// Exact values of coefficients at one point: number, and the value in every
/// lane, or one for all lanes.
pub(super) type Values = Vec<(u32, Vec<Rational>)>;

/// Agreement of two lengths below which an entry may be zero.
pub(super) const DOUBTFUL: u32 = 40;

/// The entries of the targets go to `out(point, entry, lane, value)`, where
/// `entry` counts the entries of all targets.
type Output<'a> = &'a mut dyn FnMut(usize, usize, usize, Float);

/// Leading bits that cancellations cost in a replay: how far every pivot and
/// every entry of a target lies below the largest number that its row has
/// contained. The lanes of the first row come first, then those of the next.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(super) struct Lost {
    pivots: Vec<u16>,
    entries: Vec<u16>,
}

impl Lost {
    /// The larger loss of both, one by one.
    pub(super) fn with(mut self, other: &Self) -> Self {
        for (mine, other) in [
            (&mut self.pivots, &other.pivots),
            (&mut self.entries, &other.entries),
        ] {
            for (mine, other) in mine.iter_mut().zip(other) {
                *mine = (*mine).max(*other);
            }
        }
        self
    }

    /// Bits that some pivot lost beyond what it lost in `usual`.
    pub(super) fn excess(&self, usual: &Self) -> u32 {
        let pairs = self.pivots.iter().zip(&usual.pivots);
        let excess = pairs.map(|(here, usual)| here.saturating_sub(*usual)).max();
        excess.unwrap_or(0).into()
    }

    /// The entries that lost more than `room` bits beyond what they lost in
    /// `usual`: entry, lane and how much more.
    pub(super) fn entries_beyond(
        &self,
        usual: &Self,
        room: u32,
        lanes: usize,
    ) -> impl Iterator<Item = (usize, usize, u32)> {
        let pairs = self.entries.iter().zip(&usual.entries).enumerate();
        pairs.filter_map(move |(index, (here, usual))| {
            let more = u32::from(here.saturating_sub(*usual)).checked_sub(room + 1)?;
            Some((index / lanes, index % lanes, more + 1))
        })
    }

    /// The largest loss of a pivot, and its lane.
    pub(super) fn worst(&self, lanes: usize) -> (u32, usize) {
        let worst = self.pivots.iter().zip(0..).max();
        worst.map_or((0, 0), |(&bits, index): (_, usize)| {
            (bits.into(), index % lanes)
        })
    }
}

/// Bits below the largest number of a row, for a number with this exponent.
fn below(largest: i32, exponent: Option<i32>) -> u16 {
    exponent.map_or(u16::MAX, |exponent| {
        largest.saturating_sub(exponent).clamp(0, u16::MAX.into()) as u16
    })
}

/// Replays with one number of limbs.
trait Length: Send + Sync {
    /// Replay with the lanes `8 group ..` of a few points, of which the first is
    /// number `first` for `out`. All of them fit into one vector.
    fn replay(
        &self,
        plan: &Plan,
        group: usize,
        first: usize,
        values: &[Values],
        out: Output,
        lost: &mut [Lost],
    );
}

/// What all replays of one program on one line share.
pub(super) struct Plan<'a> {
    program: &'a Program,
    layout: Layout,
    /// Layout of the replays with ordinary numbers.
    second_layout: OnceLock<Layout>,
    /// Values that do not depend on the point.
    pub fixed: Values,
    pub lanes: usize,
    /// How many numbers there are.
    numbers: usize,
    /// Without special instructions, for tests.
    pub portable: bool,
    lengths: [OnceLock<Box<dyn Length>>; MOST - FEWEST + 1],
}

/// All entries of one replay.
pub(super) struct Table {
    pub limbs: usize,
    pub lost: Lost,
    /// All lanes of the first entry, then of the next.
    pub values: Vec<Float>,
}

/// Two replays of different length.
pub(super) struct Compared {
    /// Bits to which the worst entry agrees, without those that vanish exactly.
    pub agreement: u32,
    /// What the shorter replay lost.
    pub lost: Lost,
    /// The longer one: all lanes of the first entry, then of the next.
    pub values: Vec<Float>,
}

/// Bits of numbers with this number of limbs.
pub(super) fn bits_of(limbs: usize) -> u32 {
    LIMB_BITS * limbs as u32
}

/// The number of limbs for `bits` bits.
pub(super) fn limbs_for(bits: u32) -> usize {
    (bits.div_ceil(LIMB_BITS) as usize).max(FEWEST)
}

/// Bits to which `value` agrees with the better `reference`.
pub(super) fn agreement(value: &Float, reference: &Float) -> u32 {
    let difference = Float::with_val(LIMB_BITS, value - reference);
    match (difference.get_exp(), reference.get_exp()) {
        (Some(difference), Some(value)) => (value - difference).max(0) as u32,
        (Some(_), None) => 0,
        (None, _) => u32::MAX,
    }
}

impl<'a> Plan<'a> {
    pub(super) fn new(program: &'a Program, fixed: Values, lanes: usize, numbers: usize) -> Self {
        Self {
            program,
            layout: program.layout(PIVOT_ITEMS),
            second_layout: OnceLock::new(),
            fixed,
            lanes,
            numbers,
            portable: false,
            lengths: Default::default(),
        }
    }

    /// Number of entries of all targets.
    pub(super) fn entries(&self) -> usize {
        let targets = self.program.pivots..self.program.terms.len();
        targets.map(|row| self.program.entries.get(row).len()).sum()
    }

    /// How many points share the vector with the lanes that do not fill one.
    pub(super) fn points_together(&self) -> usize {
        LANES.checked_div(self.lanes % LANES).unwrap_or(1)
    }

    /// Replay all lanes at one point, see [`Self::replay_many`].
    pub(super) fn replay(
        &self,
        limbs: usize,
        values: &Values,
        out: &mut dyn FnMut(usize, usize, Float),
    ) -> Option<Lost> {
        let mut out = |_: usize, entry: usize, lane: usize, value: Float| out(entry, lane, value);
        let mut lost = self.replay_many(limbs, std::slice::from_ref(values), &mut out);
        lost.pop().flatten()
    }

    /// Replay all lanes at several points. A point gives `None` if a pivot has
    /// less than one good limb there: it vanishes, or the numbers are too short.
    /// The numbers of a point do not depend on the others.
    pub(super) fn replay_many(
        &self,
        limbs: usize,
        values: &[Values],
        out: Output,
    ) -> Vec<Option<Lost>> {
        let none = Lost {
            pivots: vec![0; self.program.pivots * self.lanes],
            entries: vec![0; self.entries() * self.lanes],
        };
        let mut lost = vec![none; values.len()];
        if limbs > MOST {
            for (point, (values, lost)) in values.iter().zip(&mut lost).enumerate() {
                for lane in 0..self.lanes {
                    let mut out = |entry: usize, value: Float| out(point, entry, lane, value);
                    self.replay_lane(limbs, lane, values, &mut out, lost);
                }
            }
        } else {
            let length = self.lengths[limbs - FEWEST].get_or_init(|| match limbs {
                3 => Box::new(WithLimbs::<3, 4>(Mutex::default())),
                4 => Box::new(WithLimbs::<4, 5>(Mutex::default())),
                5 => Box::new(WithLimbs::<5, 6>(Mutex::default())),
                6 => Box::new(WithLimbs::<6, 7>(Mutex::default())),
                7 => Box::new(WithLimbs::<7, 8>(Mutex::default())),
                8 => Box::new(WithLimbs::<8, 9>(Mutex::default())),
                9 => Box::new(WithLimbs::<9, 10>(Mutex::default())),
                10 => Box::new(WithLimbs::<10, 11>(Mutex::default())),
                11 => Box::new(WithLimbs::<11, 12>(Mutex::default())),
                _ => Box::new(WithLimbs::<12, 13>(Mutex::default())),
            });
            for group in 0..self.lanes.div_ceil(LANES) {
                let full = LANES * (group + 1) <= self.lanes;
                let together = if full { 1 } else { self.points_together() };
                let points = values.chunks(together).zip(lost.chunks_mut(together));
                for (index, (values, lost)) in points.enumerate() {
                    length.replay(self, group, index * together, values, out, lost);
                }
            }
        }
        let good = |lost: &Lost| lost.worst(self.lanes).0 <= bits_of(limbs - 1);
        lost.into_iter()
            .map(|lost| good(&lost).then_some(lost))
            .collect()
    }

    /// Replay one lane with ordinary numbers.
    fn replay_lane(
        &self,
        limbs: usize,
        lane: usize,
        values: &Values,
        out: &mut dyn FnMut(usize, Float),
        lost: &mut Lost,
    ) {
        let layout = self
            .second_layout
            .get_or_init(|| floats::layout(self.program));
        let bits = bits_of(limbs);
        let mut numbers = vec![Float::new(bits); self.numbers];
        for (number, values) in self.fixed.iter().chain(values) {
            let value = &values[lane.min(values.len() - 1)];
            numbers[*number as usize] = Float::with_val(bits, value);
        }
        let first = first_entries(self.program);
        let Lost { pivots, entries } = lost;
        floats::replay(
            self.program,
            layout,
            &numbers,
            bits,
            &mut |row, largest, pivot| pivots[row * self.lanes + lane] = below(largest, pivot),
            &mut |target, item, largest, value| {
                let entry = first[target] + item;
                entries[entry * self.lanes + lane] = below(largest, value.get_exp());
                out(entry, value);
            },
        );
    }

    /// Bits to which one lane of `values`, a replay with `limbs` limbs, agrees
    /// with ordinary numbers of the same length.
    pub(super) fn second_opinion(
        &self,
        limbs: usize,
        lane: usize,
        at: &Values,
        values: &[Float],
    ) -> u32 {
        let mut lost = Lost {
            pivots: vec![0; self.program.pivots * self.lanes],
            entries: vec![0; self.entries() * self.lanes],
        };
        let mut same = u32::MAX;
        let mut compare = |entry: usize, value: Float| {
            let other = &values[entry * self.lanes + lane];
            if !other.is_zero() {
                same = same.min(agreement(other, &value));
            }
        };
        self.replay_lane(limbs, lane, at, &mut compare, &mut lost);
        same
    }

    /// Compare the length `limbs` with the next one.
    pub(super) fn compare(&self, limbs: usize, values: &Values) -> Option<Compared> {
        let mut long = self.table(limbs + 1, values)?;
        let short = self.table(limbs, values)?;
        Some(Compared {
            agreement: self.agreement(&short, &mut long, values),
            lost: short.lost,
            values: long.values,
        })
    }

    /// All entries of a replay.
    pub(super) fn table(&self, limbs: usize, values: &Values) -> Option<Table> {
        let mut table = vec![Float::new(LIMB_BITS); self.entries() * self.lanes];
        let mut set = |entry: usize, lane: usize, value: Float| {
            table[entry * self.lanes + lane] = value;
        };
        let lost = self.replay(limbs, values, &mut set)?;
        Some(Table {
            limbs,
            lost,
            values: table,
        })
    }

    /// Bits to which the worst entry of `short` agrees with `long`. Entries that
    /// vanish exactly do not count, and are set to zero in `long`.
    pub(super) fn agreement(&self, short: &Table, long: &mut Table, values: &Values) -> u32 {
        let (short, long) = (&short.values, &mut long.values);
        let mut worst = u32::MAX;
        for lane in 0..self.lanes {
            let entries = || (0..self.entries()).map(|entry| entry * self.lanes + lane);
            let agree = |i: usize| agreement(&short[i], &long[i]);
            let mut lowest = entries().map(agree).min().unwrap_or(u32::MAX);
            if lowest < DOUBTFUL {
                for (i, zero) in entries().zip(self.vanishing(lane, values)) {
                    if zero {
                        long[i] = Float::new(LIMB_BITS);
                    }
                }
                let others = entries().filter(|&i| !long[i].is_zero());
                let agreements = others.map(|i| agreement(&short[i], &long[i]));
                lowest = agreements.min().unwrap_or(u32::MAX);
            }
            worst = worst.min(lowest);
        }
        worst
    }

    /// Whether the entries of one lane are exactly zero: whether they are modulo
    /// a prime. That is wrong with a probability of about `2^-62`.
    pub(super) fn vanishing(&self, lane: usize, values: &Values) -> Vec<bool> {
        let field = Zp64::new(PRIME);
        let Some(numbers) = self.residues(&field, lane, values) else {
            return vec![false; self.entries()];
        };
        ModularReplay::new(&field, self.program, &numbers, &numbers).vanishing(&field)
    }

    /// The same after a control that the program states all entries: `None` if it
    /// does not, or if a pivot vanishes.
    pub(super) fn controlled(
        &self,
        lane: usize,
        values: &Values,
        random: &Random,
    ) -> Option<Vec<bool>> {
        let field = Zp64::new(PRIME);
        let numbers = self.residues(&field, lane, values)?;
        let replay = ModularReplay::new(&field, self.program, &numbers, &numbers);
        let factor = |target: usize| random.residue(&field, &[10, lane as u64, target as u64]);
        let complete = replay.is_complete(&field, self.program, &numbers, factor);
        complete.then(|| replay.vanishing(&field))
    }

    /// The numbers of one lane modulo the prime.
    fn residues(&self, field: &Zp64, lane: usize, values: &Values) -> Option<Vec<Residue>> {
        let mut numbers = vec![field.zero(); self.numbers];
        for (number, values) in self.fixed.iter().chain(values) {
            numbers[*number as usize] = residue(field, &values[lane.min(values.len() - 1)])?;
        }
        Some(numbers)
    }
}

/// Number of the first entry of every target.
fn first_entries(program: &Program) -> Vec<usize> {
    let mut next = 0;
    let first = |row: usize| {
        let first = next;
        next += program.entries.get(row).len();
        first
    };
    (program.pivots..program.terms.len()).map(first).collect()
}

/// Numbers of a workspace and the lanes that it belongs to.
struct Workspace<const K: usize, const N: usize> {
    group: usize,
    numbers: Vec<Number<K>>,
    space: Space<K, N>,
}

/// Replays with `K` limbs and `N` in the working row. Every thread takes a
/// workspace of its own, which keeps the fixed rows.
struct WithLimbs<const K: usize, const N: usize>(Mutex<Vec<Workspace<K, N>>>);

/// Set the numbers whose values at some points are given, the same numbers at
/// each. `place` gives the point and the lane of a lane of the vector.
fn write<const K: usize>(
    numbers: &mut [Number<K>],
    values: &[&Values],
    place: impl Fn(usize) -> (usize, usize),
) {
    let float = |value: &Rational| Float::with_val(LIMB_BITS * K as u32 + 8, value);
    for (index, (number, first)) in values.first().copied().into_iter().flatten().enumerate() {
        numbers[*number as usize] = if first.len() > 1 {
            Number::new(&std::array::from_fn(|l| {
                let (point, lane) = place(l);
                float(&values[point][index].1[lane])
            }))
        } else if values.len() > 1 {
            let points: Vec<Float> = values.iter().map(|v| float(&v[index].1[0])).collect();
            Number::new(&std::array::from_fn(|l| points[place(l).0].clone()))
        } else {
            Number::same(&float(&first[0]))
        };
    }
}

/// Finished targets as ordinary numbers.
struct Out<'a> {
    first: Vec<usize>,
    /// Lanes of one point in the vector: the first of them and their number.
    lanes: (usize, usize),
    /// Lanes of all groups.
    all: usize,
    /// Number of the first point.
    point: usize,
    lost: &'a mut [Lost],
    out: Output<'a>,
}

impl<const N: usize> Sink<N> for Out<'_> {
    fn target(&mut self, target: usize, work: &mut [[Lanes; N]], unit: &[i32; LANES]) {
        let bits = LIMB_BITS * N as u32;
        for (item, entry) in work.iter_mut().enumerate() {
            settled(entry);
            let (first, count) = self.lanes;
            for (l, unit) in unit.iter().enumerate().take(count * self.lost.len()) {
                let (point, lane) = (l / count, first + l % count);
                let mut value = Float::with_val(bits + 12, join(entry, l));
                value <<= unit - bits as i32;
                let entry = self.first[target] + item;
                self.lost[point].entries[entry * self.all + lane] = below(*unit, value.get_exp());
                (self.out)(self.point + point, entry, lane, value);
            }
        }
    }
}

impl<const K: usize, const N: usize> Length for WithLimbs<K, N> {
    fn replay(
        &self,
        plan: &Plan,
        group: usize,
        first: usize,
        values: &[Values],
        out: Output,
        lost: &mut [Lost],
    ) {
        let mut pool = self.0.lock().expect("no replay panics");
        let mine = pool.iter().position(|work| work.group == group);
        let workspace = mine.map(|index| pool.swap_remove(index));
        drop(pool);
        let first_lane = LANES * group;
        let count = (plan.lanes - first_lane).min(LANES);
        // The rest of a vector repeats the lanes of the last point.
        let place = |l: usize| {
            let point = (l / count).min(values.len() - 1);
            (point, first_lane + l % count)
        };
        let mut sink = Out {
            first: first_entries(plan.program),
            lanes: (first_lane, count),
            all: plan.lanes,
            point: first,
            lost,
            out,
        };
        let replay = |fixed: bool, workspace: &mut Workspace<K, N>, sink: &mut Out| {
            Replay {
                program: plan.program,
                layout: &plan.layout,
                fixed,
                numbers: &workspace.numbers,
            }
            .run(plan.portable, &mut workspace.space, sink)
        };
        let mut workspace = workspace.unwrap_or_else(|| {
            let mut new = Workspace {
                group,
                numbers: vec![Number::zero(); plan.numbers],
                space: Space::new(plan.program.pivots, plan.layout.size),
            };
            write(&mut new.numbers, &[&plan.fixed], |l| (0, place(l).1));
            replay(true, &mut new, &mut sink);
            new
        });
        write(
            &mut workspace.numbers,
            &values.iter().collect::<Vec<_>>(),
            place,
        );
        replay(false, &mut workspace, &mut sink);
        for (point, lost) in sink.lost.iter_mut().enumerate() {
            let rows = lost.pivots.chunks_mut(plan.lanes);
            for (lost, all) in rows.zip(&workspace.space.lost) {
                let all = &all[point * count..];
                lost[first_lane..first_lane + count].copy_from_slice(&all[..count]);
            }
        }
        self.0.lock().expect("no replay panics").push(workspace);
    }
}
