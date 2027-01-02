//! Replays of one program on one line with numbers of any length.
use super::coefficient::residue;
use super::control::ModularReplay;
use super::floats;
use super::limbs::{LANES, LIMB_BITS, Lanes, Number, join, settled};
use super::program::{Layout, Program};
use super::record::{PRIMES, Residue};
use super::replay::{PIVOT_ITEMS, Replay, Sink, Space};
use super::{Random, mix};
#[cfg(target_arch = "x86_64")]
use super::{carried, residues};
use crate::collocation::SampleValues;
use rug::{Assign, Float, Rational};
use std::sync::{Mutex, OnceLock};
use symbolica::domains::{
    Ring,
    finite_field::{FiniteFieldCore, Zp64},
};

/// Numbers of limbs with an arithmetic of their own. Longer replays use ordinary
/// numbers.
const FEWEST: usize = 3;
pub(super) const MOST: usize = 12;

/// Values of coefficients at one point: number, and the value in every lane, or
/// one for all lanes.
type List<T> = Vec<(u32, Vec<T>)>;
/// The exact values.
pub(super) type Values = List<Rational>;
/// The same, rounded once for all replays of the point.
pub(super) type Rounded = List<Float>;

/// The entries of the targets go to `out(point, entry, lane, value)`, where
/// `entry` counts the entries of all targets.
type Output<'a> = &'a mut dyn FnMut(usize, usize, usize, Float);

/// Bits below the largest number of a row, for a number with this exponent.
fn below(largest: i32, exponent: Option<i32>) -> u16 {
    exponent.map_or(u16::MAX, |exponent| {
        largest.saturating_sub(exponent).clamp(0, u16::MAX.into()) as u16
    })
}

/// A few points whose lanes fit into one vector.
struct Points<'a> {
    /// Number of the first of them for the output.
    first: usize,
    values: &'a [&'a Rounded],
    /// Bits that are asked for there.
    bits: u32,
}

/// Replays with one number of limbs.
trait Length: Send + Sync {
    /// Replay with the lanes `8 group ..` of the points. The pivots of every point go
    /// to `pivots`.
    fn replay(&self, plan: &Plan, group: usize, points: Points, out: Output, pivots: &mut [Pivots]);
}

/// What all replays of one program on one line share.
pub(super) struct Plan<'a> {
    program: &'a Program,
    layout: Layout,
    /// Layout of the replays with ordinary numbers.
    second_layout: OnceLock<Layout>,
    /// Values that do not depend on the point.
    pub fixed: Values,
    /// A number for every lane that these values determine, for the random numbers.
    digests: Vec<u64>,
    /// Bits that are asked for, if the plan serves for them alone. Else zero.
    pub bits: u32,
    pub lanes: usize,
    /// After how many lanes those of the next point come, if several points share the plan.
    pub period: usize,
    /// How many numbers there are.
    numbers: usize,
    /// Without special instructions, for tests.
    pub portable: bool,
    /// For tests: a fault in the next replays that carry their loss.
    #[cfg(target_arch = "x86_64")]
    pub fault: Mutex<Option<carried::Fault>>,
    /// For the replays that carry their loss, if the processor can run them.
    #[cfg(target_arch = "x86_64")]
    streams: OnceLock<Option<carried::Streams>>,
    #[cfg(target_arch = "x86_64")]
    carrying: [OnceLock<Box<dyn Carrying>>; MOST - FEWEST + 1],
    #[cfg(target_arch = "x86_64")]
    rounded: [OnceLock<Rounded>; MOST - FEWEST + 1],
    first: Vec<usize>,
    /// By the number of limbs, also for the disturbed replays: every length keeps
    /// its own fixed rows.
    lengths: [[OnceLock<Box<dyn Length>>; MOST - FEWEST + 1]; 2],
}

/// The pivots of one replay at one point.
#[derive(Clone, Debug, Default, PartialEq)]
pub(super) struct Pivots {
    /// How many bits the smallest one lies below the largest number of its row.
    pub lost: u32,
    /// Numbers `p` and exponents `e` of `p 2^e`: all lanes of the first pivot, then
    /// of the next.
    pub all: Vec<(f64, i32)>,
}

/// All entries of one replay at one point.
#[derive(Clone, Debug)]
pub(super) struct Table {
    pub limbs: usize,
    pub pivots: Pivots,
    /// All lanes of the first entry, then of the next.
    pub values: Vec<Float>,
}

impl Table {
    /// Whether every pivot has one good limb at least. If not, it vanishes, or the
    /// numbers are too short.
    pub(super) fn usable(&self) -> bool {
        self.pivots.lost <= bits_of(self.limbs - 1)
    }

    /// Whether every pivot is the same in another replay to `bits` bits.
    pub(super) fn has_pivots_of(&self, other: &Self, bits: u32) -> bool {
        let most = 0.5_f64.powi(bits as i32);
        let mut pairs = self.pivots.all.iter().zip(&other.pivots.all);
        pairs.all(|(&(pivot, exponent), &(other, others))| {
            let other = other * 2_f64.powi(others - exponent);
            (other - pivot).abs() <= pivot.abs() * most
        })
    }
}

/// What the exact numbers of one lane say about a program.
pub(super) struct Exact {
    /// A pivot that vanishes. The rest means nothing then.
    pub zero_pivot: Option<usize>,
    /// Which entries are zero.
    pub zero: Vec<bool>,
    /// Whether the program states all entries.
    pub complete: bool,
}

/// Bits of numbers with this number of limbs.
pub(super) fn bits_of(limbs: usize) -> u32 {
    LIMB_BITS * limbs as u32
}

/// The number of limbs for `bits` bits.
pub(super) fn limbs_for(bits: u32) -> usize {
    (bits.div_ceil(LIMB_BITS) as usize).max(FEWEST)
}

/// Leading bits in which `value` agrees with `reference`. With a reference that
/// is zero nothing agrees, not even another zero.
pub(super) fn agreement(value: &Float, reference: &Float) -> u32 {
    let Some(size) = reference.get_exp() else {
        return 0;
    };
    let difference = Float::with_val(LIMB_BITS, value - reference);
    let bits = |difference| (size.saturating_sub(difference)).max(0) as u32;
    difference.get_exp().map_or(u32::MAX, bits)
}

/// The values with `limbs` limbs and a few bits more, enough for all replays
/// that are not longer.
pub(super) fn rounded(values: &Values, limbs: usize) -> Rounded {
    let round = |value: &Rational| Float::with_val(bits_of(limbs) + 8, value);
    let round =
        |(number, values): &(u32, Vec<Rational>)| (*number, values.iter().map(round).collect());
    values.iter().map(round).collect()
}

impl<'a> Plan<'a> {
    pub(super) fn new(program: &'a Program, fixed: Values, lanes: usize, numbers: usize) -> Self {
        let digest = |lane: usize| {
            let values = fixed
                .iter()
                .map(|(_, values)| &values[lane.min(values.len() - 1)]);
            let parts = values.flat_map(|value| [value.numer(), value.denom()]);
            parts.fold(0, |state, part| mix(state ^ part.to_u64_wrapping()))
        };
        Self {
            program,
            layout: program.layout(PIVOT_ITEMS),
            second_layout: OnceLock::new(),
            digests: (0..lanes).map(digest).collect(),
            bits: 0,
            fixed,
            lanes,
            period: lanes,
            numbers,
            portable: false,
            #[cfg(target_arch = "x86_64")]
            fault: Mutex::default(),
            #[cfg(target_arch = "x86_64")]
            streams: OnceLock::new(),
            #[cfg(target_arch = "x86_64")]
            carrying: Default::default(),
            #[cfg(target_arch = "x86_64")]
            rounded: Default::default(),
            first: first_entries(program),
            lengths: Default::default(),
        }
    }

    /// The fixed values for replays with this number of limbs.
    #[cfg(target_arch = "x86_64")]
    fn fixed_rounded(&self, limbs: usize) -> &Rounded {
        self.rounded[limbs - FEWEST].get_or_init(|| rounded(&self.fixed, limbs))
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

    /// Replay all lanes at several points, with `limbs` limbs and values that are
    /// rounded to that many or more. If `disturbed` holds the bits that are asked for,
    /// every number of a row is changed at random by a little more than its rounding,
    /// see [`loss`](super::loss). The numbers of a point do not depend on the others.
    pub(super) fn tables(
        &self,
        limbs: usize,
        disturbed: Option<u32>,
        values: &[&Rounded],
    ) -> Vec<Table> {
        let size = self.entries() * self.lanes;
        let empty = Table {
            limbs,
            pivots: Pivots::default(),
            values: vec![Float::new(LIMB_BITS); size],
        };
        let mut tables = vec![empty; values.len()];
        let none = Pivots {
            lost: 0,
            all: vec![(0.0, 0); self.program.pivots * self.lanes],
        };
        let mut pivots = vec![none; values.len()];
        let mut set = |point: usize, entry: usize, lane: usize, value: Float| {
            tables[point].values[entry * self.lanes + lane] = value;
        };
        if limbs > MOST {
            for (point, (values, pivots)) in values.iter().zip(&mut pivots).enumerate() {
                for lane in 0..self.lanes {
                    let mut set = |entry: usize, value: Float| set(point, entry, lane, value);
                    let mut keep = |row: usize, pivot| pivots.all[row * self.lanes + lane] = pivot;
                    let lost =
                        self.replay_lane(limbs, disturbed, lane, values, &mut keep, &mut set);
                    pivots.lost = lost.max(pivots.lost);
                }
            }
        } else {
            let bits = disturbed.unwrap_or(0);
            let disturbed = disturbed.is_some();
            let length = &self.lengths[usize::from(disturbed)][limbs - FEWEST];
            let length = length.get_or_init(|| match limbs {
                3 => Box::new(WithLimbs::<3, 4>::new(disturbed)),
                4 => Box::new(WithLimbs::<4, 5>::new(disturbed)),
                5 => Box::new(WithLimbs::<5, 6>::new(disturbed)),
                6 => Box::new(WithLimbs::<6, 7>::new(disturbed)),
                7 => Box::new(WithLimbs::<7, 8>::new(disturbed)),
                8 => Box::new(WithLimbs::<8, 9>::new(disturbed)),
                9 => Box::new(WithLimbs::<9, 10>::new(disturbed)),
                10 => Box::new(WithLimbs::<10, 11>::new(disturbed)),
                11 => Box::new(WithLimbs::<11, 12>::new(disturbed)),
                _ => Box::new(WithLimbs::<12, 13>::new(disturbed)),
            });
            for group in 0..self.lanes.div_ceil(LANES) {
                let full = LANES * (group + 1) <= self.lanes;
                let together = if full { 1 } else { self.points_together() };
                let points = values.chunks(together).zip(pivots.chunks_mut(together));
                for (index, (values, pivots)) in points.enumerate() {
                    let points = Points {
                        first: index * together,
                        values,
                        bits,
                    };
                    length.replay(self, group, points, &mut set, pivots);
                }
            }
        }
        for (table, pivots) in tables.iter_mut().zip(pivots) {
            table.pivots = pivots;
        }
        tables
    }

    /// One replay of all lanes at one point that carries its own loss, with `limbs`
    /// limbs. The values go to `out`; the result is the largest loss of an entry in every
    /// lane. `None` if they are not to be used.
    #[cfg(target_arch = "x86_64")]
    pub(super) fn carried(
        &self,
        limbs: usize,
        values: &Rounded,
        zero: &[bool],
        out: &mut SampleValues,
    ) -> Option<Vec<u32>> {
        if self.portable || self.lanes % LANES != 0 {
            return None;
        }
        let streams = self
            .streams
            .get_or_init(|| carried::Streams::new(self.program))
            .as_ref()?;
        let carrying = self.carrying[limbs - FEWEST].get_or_init(|| match limbs {
            3 => Box::new(WithLoss::<3, 4, 5>::default()),
            4 => Box::new(WithLoss::<4, 5, 6>::default()),
            5 => Box::new(WithLoss::<5, 6, 7>::default()),
            6 => Box::new(WithLoss::<6, 7, 8>::default()),
            7 => Box::new(WithLoss::<7, 8, 9>::default()),
            8 => Box::new(WithLoss::<8, 9, 10>::default()),
            9 => Box::new(WithLoss::<9, 10, 11>::default()),
            10 => Box::new(WithLoss::<10, 11, 12>::default()),
            11 => Box::new(WithLoss::<11, 12, 13>::default()),
            _ => Box::new(WithLoss::<12, 13, 14>::default()),
        });
        let mut all = Vec::with_capacity(self.lanes);
        for group in 0..self.lanes / LANES {
            all.extend(carrying.replay(self, streams, group, values, zero, out)?);
        }
        Some(all)
    }

    #[cfg(not(target_arch = "x86_64"))]
    pub(super) fn carried(
        &self,
        _: usize,
        _: &Rounded,
        _: &[bool],
        _: &mut SampleValues,
    ) -> Option<Vec<u32>> {
        None
    }

    /// The same at one point.
    pub(super) fn table(&self, limbs: usize, disturbed: Option<u32>, values: &Rounded) -> Table {
        let mut tables = self.tables(limbs, disturbed, &[values]);
        tables.pop().expect("one table for every point")
    }

    /// Replay one lane with ordinary numbers. Every pivot goes to `keep` with its row.
    /// Returns the loss of the smallest one.
    fn replay_lane(
        &self,
        limbs: usize,
        disturbed: Option<u32>,
        lane: usize,
        values: &Rounded,
        keep: &mut dyn FnMut(usize, (f64, i32)),
        out: &mut dyn FnMut(usize, Float),
    ) -> u32 {
        let layout = self
            .second_layout
            .get_or_init(|| floats::layout(self.program));
        let bits = bits_of(limbs);
        let mut numbers = vec![Float::new(bits); self.numbers];
        for (number, values) in &self.fixed {
            numbers[*number as usize].assign(&values[lane.min(values.len() - 1)]);
        }
        for (number, values) in values {
            numbers[*number as usize].assign(&values[lane.min(values.len() - 1)]);
        }
        let first = first_entries(self.program);
        let mut lost = 0;
        floats::replay(
            self.program,
            layout,
            &numbers,
            bits,
            disturbed.map(|bits| self.seed(limbs, lane, Some((values, bits)))),
            &mut |row, largest, pivot| {
                lost = lost.max(below(largest, pivot.get_exp()));
                keep(row, pivot.to_f64_exp());
            },
            &mut |target, item, value| out(first[target] + item, value),
        );
        lost.into()
    }

    /// One lane of a replay with ordinary numbers of `limbs` limbs.
    pub(super) fn second_opinion(&self, limbs: usize, lane: usize, at: &Rounded) -> Vec<Float> {
        let mut entries = vec![Float::new(LIMB_BITS); self.entries()];
        let mut set = |entry: usize, value| entries[entry] = value;
        self.replay_lane(limbs, None, lane, at, &mut |_, _| {}, &mut set);
        entries
    }

    /// Start of the random numbers of a disturbed replay with the values at a point, for
    /// this many bits. It is another one for every lane, length, point and number of
    /// bits, so that an accident of these numbers does not happen again with longer
    /// numbers, at the next point or when a sample is repeated with more bits. Two points
    /// have the same one if all their values agree in binary64, and so have two sets of
    /// fixed values whose numerators and denominators agree in the lowest 64 bits. Rows that
    /// are formed once for a whole line have no point: theirs follow from their values,
    /// and from `bits` of a plan that serves for one point.
    pub(super) fn seed(&self, limbs: usize, lane: usize, at: Option<(&Rounded, u32)>) -> u64 {
        let start = [
            self.digests[lane],
            self.bits.into(),
            limbs as u64,
            (lane % self.period) as u64,
            at.map_or(0, |(_, bits)| 1 + u64::from(bits)),
        ];
        let values = at.into_iter().flat_map(|(values, _)| values);
        let here = values.map(|(_, values)| values[lane.min(values.len() - 1)].to_f64().to_bits());
        let all = start.into_iter().chain(here);
        all.fold(0, |state, value| mix(state ^ value)) | 1
    }

    /// What is exactly true in one lane at one point: by residues modulo two
    /// primes, so an entry that is called zero is not with a probability of about
    /// `2^-123`. `None` if a prime divides a denominator. With random numbers the
    /// completeness of the program is controlled too.
    pub(super) fn exact(
        &self,
        lane: usize,
        values: &Values,
        random: Option<&Random>,
    ) -> Option<Exact> {
        let mut exact = Exact {
            zero_pivot: None,
            zero: vec![true; self.entries()],
            complete: true,
        };
        for prime in PRIMES {
            let field = Zp64::new(prime);
            let numbers = self.residues(&field, lane, values)?;
            let replay = ModularReplay::new(&field, self.program, &numbers, &numbers);
            exact.zero_pivot = exact.zero_pivot.or(replay.zero_pivot);
            for (all, zero) in exact.zero.iter_mut().zip(replay.vanishing(&field)) {
                *all &= zero;
            }
            if let Some(random) = random {
                let factor =
                    |target: usize| random.residue(&field, &[10, lane as u64, target as u64]);
                exact.complete &= replay.is_complete(&field, self.program, &numbers, factor);
            }
        }
        Some(exact)
    }

    /// What is exactly true in every lane at one point, for all lanes at once if the
    /// processor can do it and no pivot vanishes. See [`Self::exact`].
    pub(super) fn exact_lanes(&self, values: &Values) -> Vec<Option<Exact>> {
        #[cfg(target_arch = "x86_64")]
        if let Some(zero) = self.vanishing(values) {
            let entries = self.entries();
            return (0..self.lanes)
                .map(|lane| {
                    let (group, bit) = (lane / LANES, lane % LANES);
                    let zero = &zero[group * entries..][..entries];
                    Some(Exact {
                        zero_pivot: None,
                        zero: zero.iter().map(|zero| zero >> bit & 1 == 1).collect(),
                        complete: true,
                    })
                })
                .collect();
        }
        (0..self.lanes)
            .map(|lane| self.exact(lane, values, None))
            .collect()
    }

    /// For every eight lanes and every entry the lanes in which it is zero. `None`
    /// also if a pivot vanishes or a prime divides a denominator.
    #[cfg(target_arch = "x86_64")]
    fn vanishing(&self, values: &Values) -> Option<Vec<u8>> {
        if self.portable {
            return None;
        }
        let streams = self
            .streams
            .get_or_init(|| carried::Streams::new(self.program))
            .as_ref()?;
        let entries = self.entries();
        let mut zero = vec![u8::MAX; self.lanes.div_ceil(LANES) * entries];
        for below in residues::BELOW {
            let field = Zp64::new((1 << 50) - below);
            let lanes = (0..self.lanes)
                .map(|lane| self.residues(&field, lane, values))
                .collect::<Option<Vec<_>>>()?;
            for (group, zero) in zero.chunks_mut(entries.max(1)).enumerate() {
                // The rest of a vector repeats the last lane.
                let lane = |l: usize| &lanes[(LANES * group + l).min(self.lanes - 1)];
                let number = |number: usize| {
                    Lanes(std::array::from_fn(|l| {
                        field.from_element(&lane(l)[number])
                    }))
                };
                let numbers: Vec<Lanes> = (0..self.numbers).map(number).collect();
                if residues::vanishing(streams, below, &numbers, &self.first, zero) != 0 {
                    return None;
                }
            }
        }
        Some(zero)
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
struct WithLimbs<const K: usize, const N: usize> {
    disturbed: bool,
    pool: Mutex<Vec<Workspace<K, N>>>,
}

impl<const K: usize, const N: usize> WithLimbs<K, N> {
    fn new(disturbed: bool) -> Self {
        Self {
            disturbed,
            pool: Mutex::default(),
        }
    }
}

/// Set the numbers whose values at some points are given, the same numbers at
/// each. `place` gives the point and the lane of a lane of the vector.
fn write<const K: usize, T>(
    numbers: &mut [Number<K>],
    values: &[&List<T>],
    place: impl Fn(usize) -> (usize, usize),
) where
    for<'t> Float: Assign<&'t T>,
{
    let float = |value: &T| Float::with_val(LIMB_BITS * K as u32 + 8, value);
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

/// Whether the numbers are the values, up to the last bits.
#[cfg(target_arch = "x86_64")]
fn are_right<const K: usize>(
    numbers: &[Number<K>],
    values: &Rounded,
    place: impl Fn(usize) -> (usize, usize),
) -> bool {
    let bits = LIMB_BITS * K as u32;
    values.iter().all(|(number, values)| {
        let number = &numbers[*number as usize];
        // One value for all lanes is written once and copied.
        (0..LANES).all(|l| {
            let value = &values[place(l).1.min(values.len() - 1)];
            let mut stored = Float::with_val(bits + 12, join(&number.limbs, l));
            stored <<= number.exponent[l].max(-(1 << 29)) - bits as i32;
            if value.is_zero() {
                stored.is_zero()
            } else {
                agreement(&stored, value) >= bits - 3
            }
        })
    })
}

/// Finished targets as ordinary numbers.
struct Out<'a> {
    first: Vec<usize>,
    /// Lanes of one point in the vector: the first of them and their number.
    lanes: (usize, usize),
    /// Number of the first point, and how many there are.
    points: (usize, usize),
    out: Output<'a>,
}

impl<const N: usize> Sink<N> for Out<'_> {
    fn target(&mut self, target: usize, work: &mut [[Lanes; N]], unit: &[i32; LANES]) {
        let bits = LIMB_BITS * N as u32;
        for (item, entry) in work.iter_mut().enumerate() {
            settled(entry);
            let (first, count) = self.lanes;
            for (l, unit) in unit.iter().enumerate().take(count * self.points.1) {
                let (point, lane) = (l / count, first + l % count);
                let mut value = Float::with_val(bits + 12, join(entry, l));
                value <<= unit - bits as i32;
                let entry = self.first[target] + item;
                (self.out)(self.points.0 + point, entry, lane, value);
            }
        }
    }
}

impl<const K: usize, const N: usize> Length for WithLimbs<K, N> {
    fn replay(
        &self,
        plan: &Plan,
        group: usize,
        points: Points,
        out: Output,
        pivots: &mut [Pivots],
    ) {
        let Points {
            first,
            values,
            bits,
        } = points;
        let mut pool = self.pool.lock().expect("no replay panics");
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
            points: (first, values.len()),
            out,
        };
        let replay = |fixed: bool, workspace: &mut Workspace<K, N>, sink: &mut Out| {
            if self.disturbed {
                workspace.space.random = Lanes(std::array::from_fn(|l| {
                    let (point, lane) = place(l);
                    plan.seed(K, lane, (!fixed).then_some((values[point], bits)))
                }));
            }
            Replay {
                program: plan.program,
                layout: &plan.layout,
                fixed,
                numbers: &workspace.numbers,
                disturbed: self.disturbed,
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
        write(&mut workspace.numbers, values, place);
        replay(false, &mut workspace, &mut sink);
        let space = &workspace.space;
        for (row, (lost, pivot)) in space.lost.iter().zip(&space.pivots).enumerate() {
            for (l, lost) in lost.iter().enumerate().take(count * values.len()) {
                let pivots = &mut pivots[l / count];
                pivots.lost = pivots.lost.max((*lost).into());
                pivots.all[row * plan.lanes + first_lane + l % count] = (pivot.0[l], pivot.1[l]);
            }
        }
        self.pool.lock().expect("no replay panics").push(workspace);
    }
}

/// Replays with one number of limbs that carry their loss.
#[cfg(target_arch = "x86_64")]
trait Carrying: Send + Sync {
    /// Replay the lanes `8 group ..`; see [`Plan::carried`].
    fn replay(
        &self,
        plan: &Plan,
        streams: &carried::Streams,
        group: usize,
        values: &Rounded,
        zero: &[bool],
        out: &mut SampleValues,
    ) -> Option<[u32; LANES]>;
}

/// As [`Workspace`], with what the fixed rows say about themselves.
#[cfg(target_arch = "x86_64")]
struct CarryingWorkspace<const K: usize, const S: usize, const T: usize> {
    group: usize,
    numbers: Vec<Number<K>>,
    space: carried::Space<K, S, T>,
    fixed: carried::Carried,
}

#[cfg(target_arch = "x86_64")]
#[derive(Default)]
struct WithLoss<const K: usize, const S: usize, const T: usize> {
    pool: Mutex<Vec<CarryingWorkspace<K, S, T>>>,
}

/// Pivots may move by this part of themselves at most, or the first order says too
/// little about the loss.
#[cfg(target_arch = "x86_64")]
const LOOSE: f64 = 1.0 / (1 << 24) as f64;

#[cfg(target_arch = "x86_64")]
impl<const K: usize, const S: usize, const T: usize> Carrying for WithLoss<K, S, T> {
    fn replay(
        &self,
        plan: &Plan,
        streams: &carried::Streams,
        group: usize,
        values: &Rounded,
        zero: &[bool],
        out: &mut SampleValues,
    ) -> Option<[u32; LANES]> {
        let mut pool = self.pool.lock().expect("no replay panics");
        let mine = pool.iter().position(|work| work.group == group);
        let workspace = mine.map(|index| pool.swap_remove(index));
        drop(pool);
        let fault = *plan.fault.lock().expect("no replay panics");
        let place = |l: usize| (0, LANES * group + l);
        let seeds = |fixed: bool| {
            Lanes(std::array::from_fn(|l| {
                plan.seed(K, place(l).1, (!fixed).then_some((values, 0)))
            }))
        };
        let mut entries = carried::Entries {
            first: &plan.first,
            lanes: (LANES * group, plan.lanes),
            zero,
            out,
            fault,
            loss: Some([0; LANES]),
        };
        let mut workspace = workspace.unwrap_or_else(|| {
            let mut numbers = vec![Number::zero(); plan.numbers];
            write(&mut numbers, &[&plan.fixed], place);
            let mut space = carried::Space::new(streams.layout.size);
            let fixed = carried::run::<K, S, T, true>(
                streams,
                true,
                &numbers,
                &mut space,
                seeds(true),
                None,
                &mut entries,
            );
            CarryingWorkspace {
                group,
                numbers,
                space,
                fixed,
            }
        });
        write(&mut workspace.numbers, &[values], place);
        if let Some((carried::Place::Number(number), fault)) = fault.map(|x| (x.place, x)) {
            workspace.numbers[number].limbs[fault.limb].0[fault.lane] ^= 1 << fault.bit;
        }
        // The checksum takes the numbers as they are.
        let right = are_right(&workspace.numbers, values, place)
            && are_right(&workspace.numbers, plan.fixed_rounded(K), place);
        let carried = carried::run::<K, S, T, true>(
            streams,
            false,
            &workspace.numbers,
            &mut workspace.space,
            seeds(false),
            fault,
            &mut entries,
        );
        let carried = carried.with(&workspace.fixed);
        let loss = entries.loss;
        self.pool.lock().expect("no replay panics").push(workspace);
        let unit = 2_f64.powi(-(bits_of(K) as i32));
        let good = right
            && carried.wrong == 0
            && carried.lost.iter().all(|&lost| lost <= bits_of(K - 1))
            && carried.loose.iter().all(|&loose| loose * unit <= LOOSE);
        loss.filter(|_| good)
    }
}
