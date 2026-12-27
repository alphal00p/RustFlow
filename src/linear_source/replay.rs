//! Replay of a recorded elimination with limbs.
use super::limbs::{
    self, HEADROOM, LANES, Lanes, NO_EXPONENT, Number, RESCALE_BITS, Vector,
    products_between_carries,
};
use super::program::{Engine, Layout, Program};

/// The numbers of one replay with `K` limbs, kept between replays.
pub(crate) struct Space<const K: usize, const N: usize> {
    work: Vec<[Lanes; N]>,
    /// Every row: two items with the prepared pivot, then the entries.
    store: Vec<[Lanes; K]>,
    place: Vec<u32>,
    /// Leading bits that every pivot lost: how far it lies below the largest
    /// number that its row has contained.
    pub lost: Vec<[u16; LANES]>,
}

impl<const K: usize, const N: usize> Space<K, N> {
    /// Work space for `pivots` rows and a store of `size` items.
    pub(crate) fn new(pivots: usize, size: usize) -> Self {
        Self {
            work: vec![],
            store: vec![[Lanes::default(); K]; size],
            place: vec![],
            lost: vec![[0; LANES]; pivots],
        }
    }
}

/// Items of the store that hold the prepared pivot of a row.
pub(crate) const PIVOT_ITEMS: usize = 2;

/// A finished target: `value = work / 2^(52 N) * 2^unit`.
pub(crate) trait Sink<const N: usize> {
    fn target(&mut self, target: usize, work: &mut [[Lanes; N]], unit: &[i32; LANES]);
}

struct LimbEngine<'a, V, S, const K: usize, const N: usize> {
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

impl<V: Vector, S: Sink<N>, const K: usize, const N: usize> LimbEngine<'_, V, S, K, N> {
    #[inline(always)]
    fn rescale(&mut self, mask: u8) {
        limbs::rescale(self.v, &mut self.space.work[..self.slots], mask);
        for (l, unit) in self.unit.iter_mut().enumerate() {
            *unit += i32::from(mask >> l & 1) * RESCALE_BITS as i32;
        }
    }
}

impl<V: Vector, S: Sink<N>, const K: usize, const N: usize> Engine for LimbEngine<'_, V, S, K, N> {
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
        let mut pivot = [[Lanes::default(); K]; 1];
        let space = &mut *self.space;
        let (prepared, entries) =
            space.store[at..at + Self::EXTRA + count].split_at_mut(Self::EXTRA);
        let shift = limbs::finish(self.v, &mut space.work[1..count + 2], &mut pivot, entries);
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
}

impl<const K: usize> Replay<'_, K> {
    /// Replay with the instructions that the processor has, or without special
    /// ones. The numbers are the same.
    pub(crate) fn run<const N: usize>(
        &self,
        portable: bool,
        space: &mut Space<K, N>,
        sink: &mut impl Sink<N>,
    ) {
        #[cfg(target_arch = "x86_64")]
        if let Some(v) = limbs::Ifma::detect().filter(|_| !portable) {
            // SAFETY: the value exists only on processors with these features.
            return unsafe { self.run_ifma(v, space, sink) };
        }
        self.run_with(limbs::Portable, space, sink)
    }

    /// The replay in a function that is compiled for the instructions of the
    /// vector.
    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx512f,avx512dq,avx512ifma")]
    fn run_ifma<const N: usize>(
        &self,
        v: limbs::Ifma,
        space: &mut Space<K, N>,
        sink: &mut impl Sink<N>,
    ) {
        self.run_with(v, space, sink)
    }

    #[inline(always)]
    fn run_with<V: Vector, const N: usize>(
        &self,
        v: V,
        space: &mut Space<K, N>,
        sink: &mut impl Sink<N>,
    ) {
        let mut place = std::mem::take(&mut space.place);
        let mut engine = LimbEngine {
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
