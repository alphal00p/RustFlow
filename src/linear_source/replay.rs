//! Replay of a recorded elimination with limbs.
use super::limbs::{
    self, HEADROOM, LANES, LIMB_BITS, Lanes, NO_EXPONENT, Number, RESCALE_BITS, Vector,
    products_between_carries,
};
use super::program::{Engine, Layout, Program};
use crate::wide::{Way, array, by_way};

/// The numbers of one replay with `K` limbs, kept between replays.
pub(crate) struct Space<const K: usize, const N: usize> {
    work: Vec<[Lanes; N]>,
    /// Every row: two items with the prepared pivot, then the entries.
    store: Vec<[Lanes; K]>,
    place: Vec<u32>,
    /// Leading bits that every pivot lost: how far it lies below the largest
    /// number that its row has contained.
    pub lost: Vec<[u16; LANES]>,
    /// Every pivot: numbers `p` and exponents `e` of `p 2^e`.
    pub pivots: Vec<([f64; LANES], [i32; LANES])>,
    /// State of the random numbers of a disturbed replay, not zero.
    pub random: Lanes,
}

impl<const K: usize, const N: usize> Space<K, N> {
    /// Work space for `pivots` rows and a store of `size` items.
    pub(crate) fn new(pivots: usize, size: usize) -> Self {
        Self {
            work: vec![],
            store: vec![[Lanes::default(); K]; size],
            place: vec![],
            lost: vec![[0; LANES]; pivots],
            pivots: vec![Default::default(); pivots],
            random: Lanes([1; LANES]),
        }
    }
}

/// Binary logarithm of the largest disturbance, in units of the last place of a
/// row. It has to be larger than everything that the roundings of a row add up to.
pub(crate) const DISTURBANCE: u32 = 16;
/// Random bits of a disturbance below the last place, in the guard limb. With whole
/// units only, a sum of disturbances would be zero in one of some 10^5 cases, however
/// large its terms are, and an entry would seem to have lost nothing. They stay in
/// the entries of a target; a pivot row is stored without most of them, see `keep`.
const BELOW: u32 = 63 - DISTURBANCE;

/// Change numbers of a working row at random, see [`DISTURBANCE`] and [`BELOW`].
#[inline(always)]
pub(crate) fn disturb<V: Vector, const K: usize, const N: usize>(
    v: V,
    random: &mut Lanes,
    work: &mut [[Lanes; N]],
) {
    let shifts = [13, 7, 17, BELOW, LIMB_BITS - BELOW];
    let [a, b, c, rest, up] = array(|i| v.splat(shifts[i].into()));
    let (middle, below) = (v.splat(1 << DISTURBANCE), v.splat((1 << BELOW) - 1));
    let mut x = v.load(random);
    for entry in work {
        x = v.xor(x, v.raise(x, a));
        x = v.xor(x, v.lower(x, b));
        x = v.xor(x, v.raise(x, c));
        // The limb whose unit is the last place of a stored number, and the one
        // below. The room for products between two carries leaves space for this.
        let limb = &mut entry[const { N - K }];
        let sum = v.add(v.load(limb), v.sub(v.lower(x, rest), middle));
        v.store(limb, sum);
        let guard = &mut entry[const { N - K - 1 }];
        let sum = v.add(v.load(guard), v.raise(v.and(x, below), up));
        v.store(guard, sum);
    }
    v.store(random, x);
}

/// Items of the store that hold the prepared pivot of a row.
pub(crate) const PIVOT_ITEMS: usize = 2;

/// A finished target: `value = work / 2^(52 N) * 2^unit`.
pub(crate) trait Sink<const N: usize> {
    fn target(&mut self, target: usize, work: &mut [[Lanes; N]], unit: &[i32; LANES]);
}

/// With `D` every number of a row is changed at random by up to
/// `2^DISTURBANCE` units in the last place, and fractions of one, before it is used.
struct LimbEngine<'a, V, S, const K: usize, const N: usize, const D: bool> {
    v: V,
    numbers: &'a [Number<K>],
    space: &'a mut Space<K, N>,
    sink: &'a mut S,
    slots: usize,
    unit: [i32; LANES],
    /// Products since the last carries that are taken in every lane at the same
    /// steps. Those of a rescaling do not count, or a lane would depend on its
    /// neighbours.
    products: usize,
}

impl<V: Vector, S: Sink<N>, const K: usize, const N: usize, const D: bool>
    LimbEngine<'_, V, S, K, N, D>
{
    /// Disturb some slots of the working row, if this is a disturbed replay.
    #[inline(always)]
    fn disturb(&mut self, slots: std::ops::Range<usize>) {
        if D {
            let space = &mut *self.space;
            disturb::<_, K, N>(self.v, &mut space.random, &mut space.work[slots]);
        }
    }

    #[inline(always)]
    fn rescale(&mut self, mask: u8) {
        limbs::rescale(self.v, &mut self.space.work[..self.slots], mask);
        for (l, unit) in self.unit.iter_mut().enumerate() {
            *unit += i32::from(mask >> l & 1) * RESCALE_BITS as i32;
        }
    }
}

impl<V: Vector, S: Sink<N>, const K: usize, const N: usize, const D: bool> Engine
    for LimbEngine<'_, V, S, K, N, D>
{
    const EXTRA: usize = PIVOT_ITEMS;

    #[inline(always)]
    fn begin(&mut self, slots: usize, terms: &[(u32, u32)], place: &[u32]) {
        if self.space.work.len() < slots {
            self.space.work.resize(slots, [Lanes::default(); N]);
        }
        self.space.work[..slots].fill([Lanes::default(); N]);
        (self.slots, self.products) = (slots, 0);
        let mut unit = [NO_EXPONENT; LANES];
        for &(_, number) in terms {
            for (unit, exponent) in unit.iter_mut().zip(&self.numbers[number as usize].exponent) {
                *unit = (*unit).max(*exponent);
            }
        }
        self.unit = unit.map(|unit| unit + HEADROOM as i32);
        for &(column, number) in terms {
            let slot = place[column as usize] as usize;
            limbs::add_number(
                self.v,
                &self.numbers[number as usize],
                &self.unit,
                &mut self.space.work[slot],
            );
        }
    }

    #[inline(always)]
    fn step(&mut self, slot: usize, at: usize, columns: &[u32], next: usize, place: &[u32]) {
        self.disturb(slot..slot + 1);
        let mut factor = [Lanes::default(); K];
        loop {
            let pivot = &self.space.store[at..at + Self::EXTRA].as_flattened()[..=K];
            let full = limbs::multiplier(self.v, &self.space.work[slot], pivot, &mut factor);
            if full == 0 {
                break;
            }
            self.rescale(full);
        }
        // The factor is meant for a unit that is larger by the rest of a small
        // pivot.
        let rest = self.space.store[at..at + Self::EXTRA].as_flattened()[K + 1];
        if rest != Lanes::default() {
            for done in 0..rest.0.into_iter().max().unwrap_or(0) {
                let more = (0..LANES).filter(|&l| rest.0[l] > done);
                self.rescale(more.fold(0, |mask, l| mask | 1 << l));
            }
        }
        let at = at + Self::EXTRA;
        limbs::add_products(
            self.v,
            &mut self.space.work[..self.slots],
            place,
            &self.space.store[at..at + columns.len()],
            columns,
            &factor,
            &self.space.store[next..],
        );
        self.products += 1;
        if self.products == const { products_between_carries(K) } {
            self.products = 0;
            loop {
                let full = limbs::settle(self.v, &mut self.space.work[..self.slots]);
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
        let mut pivot = [[Lanes::default(); K]; 1];
        let space = &mut *self.space;
        let (prepared, entries) =
            space.store[at..at + Self::EXTRA + count].split_at_mut(Self::EXTRA);
        let shift = limbs::finish(self.v, &mut space.work[1..count + 2], &mut pivot, entries);
        if D {
            // Rounded to the last place, one of some 10^5 to 10^7 numbers would be equal to
            // its true value if that is a short binary number, and hide any loss that comes
            // from it. An odd number never is, or not by more than its last place.
            for number in pivot.iter_mut().chain(entries.iter_mut()) {
                let odd = self.v.or(self.v.load(&number[0]), self.v.splat(1));
                self.v.store(&mut number[0], odd);
            }
        }
        let exponent =
            |l: usize| self.unit[l] - shift[l].unwrap_or(0) - LIMB_BITS as i32 * K as i32;
        space.pivots[row] = (limbs::leading(&pivot[0]), std::array::from_fn(exponent));
        let prepared = &mut prepared.as_flattened_mut()[..K + 2];
        let zeros = limbs::reciprocal(self.v, &pivot[0], prepared);
        space.lost[row] = std::array::from_fn(|l| {
            // Without cancellations the shift is the headroom.
            let row = shift[l].map_or(0, |shift| (shift - HEADROOM as i32).max(0) as u32);
            (row + zeros[l]).min(u32::from(u16::MAX)) as u16
        });
    }

    #[inline(always)]
    fn target(&mut self, target: usize, count: usize) {
        self.disturb(2..count + 2);
        self.sink
            .target(target, &mut self.space.work[2..count + 2], &self.unit);
    }
}

/// One replay: the fixed rows, or the others with the targets.
pub(crate) struct Replay<'a, const K: usize> {
    pub program: &'a Program,
    pub layout: &'a Layout,
    pub fixed: bool,
    pub numbers: &'a [Number<K>],
    /// Whether every number of a row is changed at random in its last bits.
    pub disturbed: bool,
}

impl<const K: usize> Replay<'_, K> {
    /// Replay with these instructions. The numbers do not depend on them.
    pub(crate) fn run<const N: usize>(
        &self,
        way: Way,
        space: &mut Space<K, N>,
        sink: &mut impl Sink<N>,
    ) {
        by_way!(way, run(self, space, sink))
    }

    #[inline(always)]
    fn run_either<V: Vector, const N: usize>(
        &self,
        v: V,
        space: &mut Space<K, N>,
        sink: &mut impl Sink<N>,
    ) {
        if self.disturbed {
            self.run_with::<V, N, true>(v, space, sink)
        } else {
            self.run_with::<V, N, false>(v, space, sink)
        }
    }

    #[inline(always)]
    fn run_with<V: Vector, const N: usize, const D: bool>(
        &self,
        v: V,
        space: &mut Space<K, N>,
        sink: &mut impl Sink<N>,
    ) {
        let mut place = std::mem::take(&mut space.place);
        let mut engine = LimbEngine::<_, _, K, N, D> {
            v,
            numbers: self.numbers,
            space,
            sink,
            slots: 0,
            unit: [0; LANES],
            products: 0,
        };
        self.program
            .run(self.layout, self.fixed, &mut engine, &mut place);
        space.place = place;
    }
}

/// The replay in a function that is compiled for AVX-512.
#[cfg(target_arch = "x86_64")]
mod avx512 {
    use super::*;
    use crate::wide::avx512::{NATIVE, featured};

    featured! {
        pub(super) fn run<const K: usize, const N: usize>(
            replay: &Replay<'_, K>,
            space: &mut Space<K, N>,
            sink: &mut impl Sink<N>,
        ) {
            replay.run_either(NATIVE, space, sink)
        }
    }
}

/// The same for AVX2.
#[cfg(target_arch = "x86_64")]
mod avx2 {
    use super::*;
    use crate::wide::avx2::{NATIVE, featured};

    featured! {
        pub(super) fn run<const K: usize, const N: usize>(
            replay: &Replay<'_, K>,
            space: &mut Space<K, N>,
            sink: &mut impl Sink<N>,
        ) {
            replay.run_either(NATIVE, space, sink)
        }
    }
}

/// The same without special instructions.
mod plain {
    use super::*;
    use crate::wide::plain::{NATIVE, featured};

    featured! {
        pub(super) fn run<const K: usize, const N: usize>(
            replay: &Replay<'_, K>,
            space: &mut Space<K, N>,
            sink: &mut impl Sink<N>,
        ) {
            replay.run_either(NATIVE, space, sink)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::limbs::Portable;
    use super::*;

    /// No target is computed.
    struct Nothing;

    impl<const N: usize> Sink<N> for Nothing {
        fn target(&mut self, _: usize, _: &mut [[Lanes; N]], _: &[i32; LANES]) {}
    }

    /// Pivot and entries of a row as they are kept, the pivot in units of its last place.
    fn kept<const D: bool>(row: &[[Lanes; 4]], random: u64) -> ([f64; LANES], Vec<[Lanes; 3]>) {
        let count = row.len() - 1;
        let mut space = Space::<3, 4>::new(1, PIVOT_ITEMS + count);
        space.work = [&[[Lanes::default(); 4]][..], row].concat();
        space.random = Lanes([random; LANES]);
        let mut engine = LimbEngine::<_, _, 3, 4, D> {
            v: Portable,
            numbers: &[],
            space: &mut space,
            sink: &mut Nothing,
            slots: count + 2,
            unit: [0; LANES],
            products: 0,
        };
        engine.keep(0, 0, count);
        (space.pivots[0].0, space.store[PIVOT_ITEMS..].to_vec())
    }

    #[test]
    fn no_number_of_a_disturbed_row_can_be_a_short_one() {
        // A pivot far below the entries of its row, all of them short binary numbers.
        // Expected: whatever the random numbers are, no number is kept as its true value.
        // Otherwise a loss of any size is hidden, once in some 10^5 rows.
        let number = |limb: usize, value: u64| {
            let mut number = [Lanes::default(); 4];
            number[limb] = Lanes([value; LANES]);
            number
        };
        let row = [
            number(1, 1 << 40),
            number(3, 1 << 45),
            number(3, 3 << 40),
            number(2, 0),
        ];
        let (pivot, entries) = kept::<false>(&row, 1);
        assert!(pivot.iter().all(|pivot| pivot % 2.0 == 0.0));
        assert!(entries.iter().all(|entry| entry[0] == Lanes::default()));
        for random in 1..2000_u64 {
            let (pivot, entries) = kept::<true>(&row, random.wrapping_mul(0x9e37_79b9_7f4a_7c15));
            assert!(pivot.iter().all(|pivot| pivot % 2.0 != 0.0), "{random}");
            let odd = |entry: &[Lanes; 3]| entry[0].0.iter().all(|limb| limb & 1 == 1);
            assert!(entries.iter().all(odd), "{random}");
        }
    }
}
