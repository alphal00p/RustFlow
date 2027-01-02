//! Replay of a recorded elimination with complex numbers of limbs.
//!
//! The same as [`replay`](super::replay) with two numbers, real and imaginary part, for
//! every one there. Both parts of all entries of a row have one unit per lane. A finished
//! row is multiplied by the conjugate of its pivot, in units in which that is as long as its
//! limbs allow: then the pivot is real, and a step needs no complex division.
use super::complex::Pair;
use super::lengths::MOST;
use super::limbs::{
    self, Factor, HEADROOM, LANES, LIMB_BITS, Lanes, NO_EXPONENT, Number, RESCALE_BITS, Vector,
    join, products_between_carries, settled,
};
use super::program::{Engine, Layout, Program};
use super::replay::disturb;
use crate::wide::{Way, by_way};
use rug::Float;

/// Items of the store beside the entries of a row: one pair with the prepared pivot.
pub(super) const PIVOT_ITEMS: usize = 1;

/// What one lane of a replay gives.
pub(super) struct Replayed {
    /// Entries of all targets.
    pub values: Vec<Pair>,
    /// All pivots, zero for a row that no target needs.
    pub pivots: Vec<Pair>,
    /// Bits by which the smallest pivot lies below the largest number of its row.
    pub lost: u32,
}

struct ComplexLimbs<'a, V, const K: usize, const N: usize, const D: bool> {
    v: V,
    numbers: &'a [[Number<K>; 2]],
    work: Vec<[[Lanes; N]; 2]>,
    /// A finished row, multiplied by the conjugate of its pivot.
    turned: Vec<[[Lanes; N]; 2]>,
    store: Vec<[[Lanes; K]; 2]>,
    slots: usize,
    unit: [i32; LANES],
    /// Products since the last carries, see [`replay`](super::replay).
    products: usize,
    random: Lanes,
    lost: [u32; LANES],
    /// The first `lanes` lanes are in use.
    lanes: usize,
    out: Vec<Replayed>,
}

impl<V: Vector, const K: usize, const N: usize, const D: bool> ComplexLimbs<'_, V, K, N, D> {
    #[inline(always)]
    fn disturb(&mut self, slots: std::ops::Range<usize>) {
        if D {
            let work = self.work[slots].as_flattened_mut();
            disturb::<_, K, N>(self.v, &mut self.random, work);
        }
    }

    #[inline(always)]
    fn rescale(&mut self, mask: u8) {
        limbs::rescale(self.v, self.work[..self.slots].as_flattened_mut(), mask);
        for (l, unit) in self.unit.iter_mut().enumerate() {
            *unit += i32::from(mask >> l & 1) * RESCALE_BITS as i32;
        }
    }
}

impl<V: Vector, const K: usize, const N: usize, const D: bool> Engine
    for ComplexLimbs<'_, V, K, N, D>
{
    const EXTRA: usize = PIVOT_ITEMS;

    #[inline(always)]
    fn begin(&mut self, slots: usize, terms: &[(u32, u32)], place: &[u32]) {
        if self.work.len() < slots {
            self.work.resize(slots, [[Lanes::default(); N]; 2]);
        }
        self.work[..slots].fill([[Lanes::default(); N]; 2]);
        (self.slots, self.products) = (slots, 0);
        let mut unit = [NO_EXPONENT; LANES];
        for &(_, number) in terms {
            for part in &self.numbers[number as usize] {
                for (unit, exponent) in unit.iter_mut().zip(&part.exponent) {
                    *unit = (*unit).max(*exponent);
                }
            }
        }
        self.unit = unit.map(|unit| unit + HEADROOM as i32);
        for &(column, number) in terms {
            let entry = &mut self.work[place[column as usize] as usize];
            for (part, out) in self.numbers[number as usize].iter().zip(entry) {
                limbs::add_number(self.v, part, &self.unit, out);
            }
        }
    }

    #[inline(always)]
    fn step(&mut self, slot: usize, at: usize, columns: &[u32], next: usize, place: &[u32]) {
        self.disturb(slot..slot + 1);
        let mut factor: Factor<K> = [[Lanes::default(); K]; 3];
        loop {
            let pivot = &self.store[at].as_flattened()[..=K];
            let mut full = 0;
            for (x, out) in self.work[slot].iter().zip(&mut factor) {
                full |= limbs::multiplier(self.v, x, pivot, out);
            }
            if full == 0 {
                break;
            }
            self.rescale(full);
        }
        let rest = self.store[at].as_flattened()[K + 1];
        if rest != Lanes::default() {
            for done in 0..rest.0.into_iter().max().unwrap_or(0) {
                let more = (0..LANES).filter(|&l| rest.0[l] > done);
                self.rescale(more.fold(0, |mask, l| mask | 1 << l));
            }
        }
        factor[2] = limbs::negative(self.v, &factor[1]);
        let at = at + PIVOT_ITEMS;
        let following = &self.store[next..];
        for (e, (entry, &column)) in self.store[at..].iter().zip(columns).enumerate() {
            if let Some([re, im]) = following.get(e) {
                self.v.prefetch(re);
                self.v.prefetch(im);
            }
            let target = &mut self.work[place[column as usize] as usize];
            limbs::add_complex_product(self.v, target, entry, &factor);
        }
        self.products += 2;
        if self.products + 2 > const { products_between_carries(K) } {
            self.products = 0;
            loop {
                let work = self.work[..self.slots].as_flattened_mut();
                let full = limbs::settle(self.v, work);
                if full == 0 {
                    break;
                }
                self.rescale(full);
            }
        }
    }

    #[inline(always)]
    fn keep(&mut self, row: usize, at: usize, count: usize) {
        self.disturb(1..count + 2);
        let v = self.v;
        let work = &mut self.work[1..count + 2];
        // The pivot in units of its own, then the row in those of its largest number.
        let mut pivot = [[Lanes::default(); K]; 2];
        let own = limbs::finish(v, work[..1].as_flattened_mut(), &mut pivot, &mut []);
        let mut first = [[Lanes::default(); K]; 2];
        let entries = &mut self.store[at + PIVOT_ITEMS..at + PIVOT_ITEMS + count];
        let (work, rest) = (work.as_flattened_mut(), entries.as_flattened_mut());
        let shift = limbs::finish(v, work, &mut first, rest);
        let digits = pivot.each_ref().map(limbs::leading);
        for (l, out) in self.out.iter_mut().enumerate() {
            let exponent = self.unit[l] - own[l].unwrap_or(0) - LIMB_BITS as i32 * K as i32;
            out.pivots[row] =
                [0, 1].map(|k| Float::with_val(LIMB_BITS + 1, digits[k][l]) << exponent);
        }

        let factor = limbs::conjugate(v, &pivot);
        self.turned.clear();
        self.turned.resize(count + 1, [[Lanes::default(); N]; 2]);
        let row = std::iter::once(&first).chain(&*entries);
        for (target, entry) in self.turned.iter_mut().zip(row) {
            limbs::add_complex_product(v, target, entry, &factor);
        }
        self.turned[0][1] = [Lanes::default(); N];
        let turned = self.turned.as_flattened_mut();
        limbs::finish(v, turned, &mut first, entries.as_flattened_mut());
        if D {
            // See `LimbEngine::keep`.
            for number in first[..1].iter_mut().chain(entries.as_flattened_mut()) {
                let odd = v.or(v.load(&number[0]), v.splat(1));
                v.store(&mut number[0], odd);
            }
        }
        let prepared = &mut self.store[at].as_flattened_mut()[..K + 2];
        let zeros = limbs::reciprocal(v, &first[0], prepared);
        for l in 0..self.lanes {
            let row = shift[l].map_or(0, |shift| (shift - HEADROOM as i32).max(0) as u32);
            self.lost[l] = self.lost[l].max(row + zeros[l]);
        }
    }

    #[inline(always)]
    fn target(&mut self, _: usize, count: usize) {
        self.disturb(2..count + 2);
        let bits = LIMB_BITS * N as u32;
        for entry in &mut self.work[2..count + 2] {
            entry.iter_mut().for_each(|part| settled(part));
            for (l, out) in self.out.iter_mut().enumerate() {
                let part = |k: usize| {
                    let value = Float::with_val(bits + 12, join(&entry[k], l));
                    value << (self.unit[l] - bits as i32)
                };
                out.values.push([part(0), part(1)]);
            }
        }
    }
}

/// One replay of a few lanes, at most [`LANES`].
struct Replay<'a> {
    program: &'a Program,
    layout: &'a Layout,
    /// The numbers of every lane.
    numbers: &'a [&'a [Pair]],
    /// Starts of the random numbers, if they are to be changed at random.
    random: Option<&'a [u64]>,
}

/// Replay lanes with `limbs` limbs, at most [`MOST`]. What a lane gives does not depend on the
/// others, and nothing depends on the way. The layout has [`PIVOT_ITEMS`].
pub(super) fn replay(
    way: Way,
    program: &Program,
    layout: &Layout,
    limbs: usize,
    numbers: &[&[Pair]],
    random: Option<&[u64]>,
) -> Vec<Replayed> {
    let replay = Replay {
        program,
        layout,
        numbers,
        random,
    };
    match limbs {
        ..=3 => replay.run::<3, 4>(way),
        4 => replay.run::<4, 5>(way),
        5 => replay.run::<5, 6>(way),
        6 => replay.run::<6, 7>(way),
        7 => replay.run::<7, 8>(way),
        8 => replay.run::<8, 9>(way),
        9 => replay.run::<9, 10>(way),
        10 => replay.run::<10, 11>(way),
        11 => replay.run::<11, 12>(way),
        MOST => replay.run::<12, 13>(way),
        _ => unreachable!("longer numbers are ordinary ones"),
    }
}

impl Replay<'_> {
    fn run<const K: usize, const N: usize>(&self, way: Way) -> Vec<Replayed> {
        by_way!(way, run::<K, N>(self))
    }

    #[inline(always)]
    fn run_either<V: Vector, const K: usize, const N: usize>(&self, v: V) -> Vec<Replayed> {
        if self.random.is_some() {
            self.run_with::<V, K, N, true>(v)
        } else {
            self.run_with::<V, K, N, false>(v)
        }
    }

    #[inline(always)]
    fn run_with<V: Vector, const K: usize, const N: usize, const D: bool>(
        &self,
        v: V,
    ) -> Vec<Replayed> {
        let lanes = self.numbers.len();
        // The rest of a vector repeats the last lane.
        let lane = |l: usize| l.min(lanes - 1);
        let number = |index: usize| {
            [0, 1].map(|k| {
                Number::new(&std::array::from_fn(|l| {
                    self.numbers[lane(l)][index][k].clone()
                }))
            })
        };
        let numbers: Vec<[Number<K>; 2]> = (0..self.numbers[0].len()).map(number).collect();
        let none = || Replayed {
            values: vec![],
            pivots: vec![[Float::new(1), Float::new(1)]; self.program.pivots],
            lost: 0,
        };
        let mut engine = ComplexLimbs::<V, K, N, D> {
            v,
            numbers: &numbers,
            work: vec![],
            turned: vec![],
            store: vec![[[Lanes::default(); K]; 2]; self.layout.size],
            slots: 0,
            unit: [0; LANES],
            products: 0,
            random: Lanes(std::array::from_fn(|l| {
                self.random.map_or(1, |random| random[lane(l)])
            })),
            lost: [0; LANES],
            lanes,
            out: (0..lanes).map(|_| none()).collect(),
        };
        let mut place = vec![];
        self.program.run(self.layout, true, &mut engine, &mut place);
        self.program
            .run(self.layout, false, &mut engine, &mut place);
        for (out, lost) in engine.out.iter_mut().zip(engine.lost) {
            out.lost = lost;
        }
        engine.out
    }
}

/// The replay in a function that is compiled for AVX-512.
#[cfg(target_arch = "x86_64")]
mod avx512 {
    use super::*;
    use crate::wide::avx512::{NATIVE, featured};

    featured! {
        pub(super) fn run<const K: usize, const N: usize>(replay: &Replay<'_>) -> Vec<Replayed> {
            replay.run_either::<_, K, N>(NATIVE)
        }
    }
}

/// The replay in a function that is compiled for AVX2.
#[cfg(target_arch = "x86_64")]
mod avx2 {
    use super::*;
    use crate::wide::avx2::{NATIVE, featured};

    featured! {
        pub(super) fn run<const K: usize, const N: usize>(replay: &Replay<'_>) -> Vec<Replayed> {
            replay.run_either::<_, K, N>(NATIVE)
        }
    }
}

/// The replay in a function that is compiled for every processor.
mod plain {
    use super::*;
    use crate::wide::plain::{NATIVE, featured};

    featured! {
        pub(super) fn run<const K: usize, const N: usize>(replay: &Replay<'_>) -> Vec<Replayed> {
            replay.run_either::<_, K, N>(NATIVE)
        }
    }
}
