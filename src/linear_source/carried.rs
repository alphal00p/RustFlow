//! One replay that carries its own loss, for processors with AVX-512 IFMA.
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
    self, HEADROOM, Ifma, LANES, LIMB_BITS, LIMB_MASK, Lanes, NO_EXPONENT, Number, RESCALE_BITS,
    products_between_carries,
};
use super::loss::CONCLUSIVE;
use super::mix;
use super::program::{Layout, Program};
use crate::collocation::SampleValues;
use std::arch::x86_64::*;

type Limbs = __m512i;
type Real = __m512d;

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

/// The two streams of a program, and the proof that the processor can run them.
pub(super) struct Streams {
    pub fixed: Stream,
    pub moving: Stream,
    pub layout: Layout,
    ifma: Ifma,
}

impl Streams {
    pub(super) fn new(program: &Program) -> Option<Self> {
        let ifma = Ifma::detect().filter(|_| is_x86_feature_detected!("avx512cd"))?;
        let layout = program.layout(HEADER);
        Some(Self {
            fixed: Stream::new(program, &layout, &layout.fixed)?,
            moving: Stream::new(program, &layout, &layout.schedule)?,
            layout,
            ifma,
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

#[inline(always)]
unsafe fn load(x: &Lanes) -> Limbs {
    unsafe { _mm512_load_si512(x.0.as_ptr().cast()) }
}
#[inline(always)]
unsafe fn store(x: &mut Lanes, value: Limbs) {
    unsafe { _mm512_store_si512(x.0.as_mut_ptr().cast(), value) }
}
#[inline(always)]
unsafe fn load_real(x: &Lanes) -> Real {
    unsafe { _mm512_load_pd(x.0.as_ptr().cast()) }
}
#[inline(always)]
unsafe fn store_real(x: &mut Lanes, value: Real) {
    unsafe { _mm512_store_pd(x.0.as_mut_ptr().cast(), value) }
}
#[inline(always)]
unsafe fn all(x: u64) -> Limbs {
    unsafe { _mm512_set1_epi64(x as i64) }
}
#[inline(always)]
unsafe fn real(x: f64) -> Real {
    unsafe { _mm512_set1_pd(x) }
}
#[inline(always)]
unsafe fn lanes(x: Limbs) -> [u64; LANES] {
    let mut out = Lanes::default();
    unsafe { store(&mut out, x) };
    out.0
}

/// Take the carries: limbs of 52 bits below a signed top.
#[inline(always)]
unsafe fn carry(x: &mut [Limbs]) {
    unsafe {
        let mask = all(LIMB_MASK);
        for i in 1..x.len() {
            x[i] = _mm512_add_epi64(x[i], _mm512_srai_epi64::<52>(x[i - 1]));
            x[i - 1] = _mm512_and_si512(x[i - 1], mask);
        }
    }
}

/// Lanes in which the signed number `x` needs more than `bits` bits and a sign.
#[inline(always)]
unsafe fn exceeds(x: Limbs, bits: u32) -> u8 {
    unsafe {
        let size = _mm512_xor_si512(x, _mm512_srai_epi64::<63>(x));
        _mm512_test_epi64_mask(size, all(!((1 << bits) - 1)))
    }
}

/// The signed number in the low 52 bits.
#[inline(always)]
unsafe fn extend(x: Limbs) -> Limbs {
    unsafe {
        let x = _mm512_and_si512(x, all(LIMB_MASK));
        _mm512_sub_epi64(_mm512_xor_si512(x, all(SIGN)), all(SIGN))
    }
}

/// `2^e` as binary64 numbers.
#[inline(always)]
unsafe fn power(e: Limbs) -> Real {
    unsafe { _mm512_castsi512_pd(_mm512_slli_epi64::<52>(_mm512_add_epi64(e, all(1023)))) }
}

/// The next random numbers, evenly between -1 and 1.
#[inline(always)]
unsafe fn random(state: &mut Limbs) -> Real {
    unsafe {
        let mut x = *state;
        x = _mm512_xor_si512(x, _mm512_slli_epi64::<13>(x));
        x = _mm512_xor_si512(x, _mm512_srli_epi64::<7>(x));
        x = _mm512_xor_si512(x, _mm512_slli_epi64::<17>(x));
        *state = x;
        let two_to_four = _mm512_or_si512(_mm512_srli_epi64::<12>(x), all(0x4000_0000_0000_0000));
        _mm512_sub_pd(_mm512_castsi512_pd(two_to_four), real(3.0))
    }
}

/// The limbs `first ..` of the product of two numbers in two's complement, with the
/// carry of the limb below; see the function of the same name for all processors.
#[inline(always)]
unsafe fn product<const A: usize, const B: usize, const L: usize>(
    a: &[Limbs; A],
    b: &[Limbs; B],
    first: usize,
) -> [Limbs; L] {
    unsafe {
        let below = usize::from(first > 0);
        let (length, start) = (L + below, first - below);
        let mut sum = [_mm512_setzero_si512(); 2 * limbs::MAX_LIMBS + 4];
        let has = |at: usize| at >= start && at < start + length;
        for i in 0..A {
            for j in 0..B {
                if has(i + j) {
                    let at = i + j - start;
                    sum[at] = _mm512_madd52lo_epu64(sum[at], a[i], b[j]);
                }
                if has(i + j + 1) {
                    let at = i + j + 1 - start;
                    sum[at] = _mm512_madd52hi_epu64(sum[at], a[i], b[j]);
                }
            }
        }
        let negative_a = _mm512_test_epi64_mask(a[A - 1], all(SIGN));
        let negative_b = _mm512_test_epi64_mask(b[B - 1], all(SIGN));
        for j in 0..B {
            if has(A + j) {
                let at = A + j - start;
                sum[at] = _mm512_mask_sub_epi64(sum[at], negative_a, sum[at], b[j]);
            }
        }
        for j in 0..A {
            if has(B + j) {
                let at = B + j - start;
                sum[at] = _mm512_mask_sub_epi64(sum[at], negative_b, sum[at], a[j]);
            }
        }
        carry(&mut sum[..length]);
        if start + length == A + B {
            sum[length - 1] = extend(sum[length - 1]);
        }
        std::array::from_fn(|i| sum[i + below])
    }
}

/// Add the first limbs of a number, 52 bits each and the last one signed, times a
/// weight to a sum with one limb more.
#[inline(always)]
unsafe fn add_weighted<const M: usize, const A: usize>(
    sum: &mut [Limbs; A],
    x: &[Limbs; M],
    weight: u32,
) {
    unsafe {
        let weight = all(weight.into());
        for i in 0..M {
            sum[i] = _mm512_madd52lo_epu64(sum[i], x[i], weight);
            sum[i + 1] = _mm512_madd52hi_epu64(sum[i + 1], x[i], weight);
        }
        let negative = _mm512_movepi64_mask(x[M - 1]);
        sum[M] = _mm512_mask_sub_epi64(sum[M], negative, sum[M], weight);
    }
}

/// The working row of a replay.
struct Working<'a, const T: usize> {
    slots: &'a mut [[Lanes; T]],
    unit: [i32; LANES],
}

impl<const T: usize> Working<'_, T> {
    /// Halve the numbers of some lanes ten times.
    #[inline(never)]
    #[target_feature(enable = "avx512f,avx512dq,avx512cd,avx512ifma")]
    fn rescale(&mut self, mask: u8) {
        unsafe {
            let limb = all(LIMB_MASK);
            for entry in &mut *self.slots {
                let mut x: [Limbs; T] = std::array::from_fn(|i| load(&entry[i]));
                carry(&mut x[..T - 1]);
                for i in 0..T - 1 {
                    let y = if i + 2 < T {
                        let low = _mm512_srli_epi64::<{ RESCALE_BITS }>(x[i]);
                        let high = _mm512_slli_epi64::<{ LIMB_BITS - RESCALE_BITS }>(x[i + 1]);
                        _mm512_and_si512(_mm512_or_si512(low, high), limb)
                    } else {
                        _mm512_srai_epi64::<{ RESCALE_BITS }>(x[i])
                    };
                    store(&mut entry[i], _mm512_mask_mov_epi64(x[i], mask, y));
                }
                let moved = load_real(&entry[T - 1]);
                let less = real(1.0 / f64::from(1 << RESCALE_BITS));
                store_real(
                    &mut entry[T - 1],
                    _mm512_mask_mul_pd(moved, mask, moved, less),
                );
            }
        }
        for (l, unit) in self.unit.iter_mut().enumerate() {
            *unit += i32::from(mask >> l & 1) * RESCALE_BITS as i32;
        }
    }

    /// Take all carries, and rescale if a number is too large.
    #[inline(never)]
    #[target_feature(enable = "avx512f,avx512dq,avx512cd,avx512ifma")]
    fn settle(&mut self) {
        loop {
            let mut full = 0;
            unsafe {
                for entry in &mut *self.slots {
                    let mut x: [Limbs; T] = std::array::from_fn(|i| load(&entry[i]));
                    carry(&mut x[..T - 1]);
                    full |= exceeds(x[T - 2], LIMB_BITS + 6);
                    for i in 0..T - 1 {
                        store(&mut entry[i], x[i]);
                    }
                }
            }
            if full == 0 {
                return;
            }
            self.rescale(full);
        }
    }
}

/// How the numbers of a finished row are raised to a full range.
#[derive(Clone, Copy)]
struct Raise {
    /// Bits up, from 0 to 52, or down, and what is left of a limb.
    up: Limbs,
    up_rest: Limbs,
    down: Limbs,
    down_rest: Limbs,
    any_down: bool,
    /// Whole limbs up, for a row that nearly vanishes.
    whole: [u64; LANES],
    most_whole: u64,
}

impl Raise {
    /// The first `N` limbs with their carries taken; the top limb gets its sign.
    #[inline(always)]
    unsafe fn apply<const N: usize>(&self, x: &mut [Limbs; N]) {
        unsafe {
            let limb = all(LIMB_MASK);
            if self.any_down {
                for i in 0..N {
                    x[i] = if i + 1 < N {
                        let low = _mm512_srlv_epi64(x[i], self.down);
                        let high = _mm512_sllv_epi64(x[i + 1], self.down_rest);
                        _mm512_and_si512(_mm512_or_si512(low, high), limb)
                    } else {
                        _mm512_srav_epi64(x[i], self.down)
                    };
                }
            }
            for stage in 1..=self.most_whole {
                let more = (0..LANES).filter(|&l| self.whole[l] >= stage);
                let mask = more.fold(0, |mask, l| mask | 1 << l);
                for i in (0..N).rev() {
                    let from = if i > 0 {
                        x[i - 1]
                    } else {
                        _mm512_setzero_si512()
                    };
                    x[i] = _mm512_mask_mov_epi64(x[i], mask, from);
                }
            }
            for i in (0..N).rev() {
                let mut y = _mm512_sllv_epi64(x[i], self.up);
                if i > 0 {
                    let below = _mm512_and_si512(x[i - 1], limb);
                    y = _mm512_or_si512(y, _mm512_srlv_epi64(below, self.up_rest));
                }
                x[i] = _mm512_and_si512(y, limb);
            }
            x[N - 1] = extend(x[N - 1]);
        }
    }
}

/// Bits by which the largest number of the slots can be raised: the usual ones and
/// whole limbs. The slots get their carries if it is far down.
#[inline(always)]
unsafe fn raise_of<const N: usize, const T: usize>(slots: &mut [[Lanes; T]]) -> (Limbs, Limbs) {
    unsafe {
        let mut any = _mm512_setzero_si512();
        for x in &*slots {
            // The carry of the third limb from the top is right up to one unit of the
            // top limb.
            let low = _mm512_add_epi64(load(&x[N - 2]), _mm512_srai_epi64::<52>(load(&x[N - 3])));
            let top = _mm512_add_epi64(load(&x[N - 1]), _mm512_srai_epi64::<52>(low));
            let size = _mm512_xor_si512(top, _mm512_srai_epi64::<63>(top));
            any = _mm512_or_si512(any, _mm512_add_epi64(size, all(1)));
        }
        if _mm512_cmplt_epu64_mask(any, all(256)) == 0 {
            let bits = _mm512_sub_epi64(_mm512_lzcnt_epi64(any), all(2));
            return (bits, _mm512_setzero_si512());
        }
        let mut or = [_mm512_setzero_si512(); N];
        for slot in slots {
            let mut x: [Limbs; N] = std::array::from_fn(|i| load(&slot[i]));
            carry(&mut x);
            let sign = _mm512_srai_epi64::<63>(x[N - 1]);
            for i in 0..N {
                store(&mut slot[i], x[i]);
                let sign = if i + 1 < N {
                    _mm512_and_si512(sign, all(LIMB_MASK))
                } else {
                    sign
                };
                or[i] = _mm512_or_si512(or[i], _mm512_xor_si512(x[i], sign));
            }
        }
        let or = or.map(|x| lanes(x));
        let (mut bits, mut whole) = (Lanes([11; LANES]), Lanes::default());
        for l in 0..LANES {
            if let Some(i) = (0..N).rev().find(|&i| or[i][l] != 0) {
                let up = LIMB_BITS * (N - 1 - i) as u32 + or[i][l].leading_zeros() - 2;
                let over = up.saturating_sub(11);
                whole.0[l] = (over / LIMB_BITS).into();
                bits.0[l] = (up - over / LIMB_BITS * LIMB_BITS).into();
            }
        }
        (load(&bits), load(&whole))
    }
}

/// `-1/p` for a pivot: `K + 1` limbs, of which `K` are below the point, to be
/// multiplied by `2^(10 rest)`; the same as binary64; and the leading zeros.
#[inline(always)]
unsafe fn reciprocal<const K: usize, const S: usize>(
    p: &[Limbs; K],
) -> ([Limbs; S], Limbs, Real, Limbs) {
    unsafe {
        let (limb, zero, one) = (all(LIMB_MASK), _mm512_setzero_si512(), all(1));
        let negative = _mm512_movepi64_mask(p[K - 1]);
        let mut m = p.map(|x| {
            let x = _mm512_and_si512(x, limb);
            _mm512_mask_xor_epi64(x, negative, x, limb)
        });
        m[0] = _mm512_mask_add_epi64(m[0], negative, m[0], one);
        carry(&mut m);
        let mut zeros = _mm512_sub_epi64(_mm512_lzcnt_epi64(m[K - 1]), all(12));
        let mut part = zeros;
        if _mm512_testn_epi64_mask(m[K - 1], m[K - 1]) != 0 {
            // A pivot far below the others of its row: whole limbs first.
            let mut x = m.map(|x| lanes(x));
            let (mut all_zeros, mut bits) = (Lanes::default(), Lanes::default());
            for l in 0..LANES {
                let first = (0..K).rev().find(|&i| x[i][l] != 0);
                let zeros = first.map_or(LIMB_BITS * K as u32, |i| {
                    (x[i][l] << 12).leading_zeros() + LIMB_BITS * (K - 1 - i) as u32
                });
                let whole = (zeros / LIMB_BITS) as usize;
                for i in (0..K).rev() {
                    x[i][l] = if i >= whole { x[i - whole][l] } else { 0 };
                }
                (all_zeros.0[l], bits.0[l]) = (zeros.into(), (zeros % LIMB_BITS).into());
            }
            m = x.map(|x| load(&Lanes(x)));
            (zeros, part) = (load(&all_zeros), load(&bits));
        }
        let rest = _mm512_sub_epi64(all(52), part);
        for i in (0..K).rev() {
            let mut y = _mm512_sllv_epi64(m[i], part);
            if i > 0 {
                y = _mm512_or_si512(y, _mm512_srlv_epi64(m[i - 1], rest));
            }
            m[i] = _mm512_and_si512(y, limb);
        }
        // Now 1/2 <= m < 1. The inverse starts with binary64 numbers and doubles its
        // length: x += x (1 - m x).
        let unit = real(1.0 / (1_u64 << 52) as f64);
        let top = _mm512_max_epi64(m[K - 1], all(SIGN));
        let float = _mm512_fmadd_pd(
            _mm512_cvtepi64_pd(m[K - 2]),
            _mm512_mul_pd(unit, unit),
            _mm512_mul_pd(_mm512_cvtepi64_pd(top), unit),
        );
        let start = _mm512_cvttpd_epi64(_mm512_div_pd(real((1_u64 << 52) as f64), float));
        let mut x = [zero; S];
        x[K - 1] = _mm512_and_si512(start, limb);
        x[K] = _mm512_srli_epi64::<52>(start);
        let mut long = [zero; S];
        long[..K].copy_from_slice(&m);
        let mut good = 50;
        while good < LIMB_BITS * K as u32 + 4 {
            let error: [Limbs; S] = product(&long, &x, K);
            let mut error = error.map(|e| _mm512_sub_epi64(zero, e));
            error[K] = _mm512_add_epi64(error[K], one);
            carry(&mut error);
            error[K] = _mm512_and_si512(error[K], limb);
            let more: [Limbs; S] = product(&x, &error, K);
            for (x, more) in x.iter_mut().zip(more) {
                *x = _mm512_add_epi64(*x, more);
            }
            carry(&mut x);
            x[K] = _mm512_and_si512(x[K], limb);
            good *= 2;
        }
        // Up to 48 zeros are taken up here, the rest in units of a rescaling.
        let over = _mm512_max_epi64(_mm512_sub_epi64(zeros, all(48)), zero);
        let mut times = zero;
        if _mm512_test_epi64_mask(over, over) != 0 {
            times = load(&Lanes(lanes(over).map(|x| x.div_ceil(RESCALE_BITS.into()))));
        }
        let scaled = _mm512_mullo_epi64(times, all(RESCALE_BITS.into()));
        let by = _mm512_min_epi64(_mm512_sub_epi64(zeros, scaled), all(48));
        let rest = _mm512_sub_epi64(all(52), by);
        for i in (0..=K).rev() {
            let mut y = _mm512_sllv_epi64(x[i], by);
            if i > 0 {
                y = _mm512_or_si512(y, _mm512_srlv_epi64(x[i - 1], rest));
            }
            x[i] = if i < K { _mm512_and_si512(y, limb) } else { y };
        }
        for x in &mut x {
            *x = _mm512_mask_sub_epi64(*x, !negative, zero, *x);
        }
        carry(&mut x);
        x[K] = _mm512_and_si512(x[K], limb);
        let float = _mm512_mul_pd(_mm512_div_pd(real(1.0), float), power(zeros));
        let float = _mm512_mask_sub_pd(float, !negative, _mm512_setzero_pd(), float);
        (x, times, float, zeros)
    }
}

/// Reads the rows of the coming steps, also over the ends of working rows.
struct Reader {
    step: usize,
    item: u32,
}

impl Reader {
    #[inline(always)]
    unsafe fn next<const S: usize, const HINT: i32>(
        &mut self,
        steps: &[Step],
        from: *const [Lanes; S],
    ) {
        if let Some(step) = steps.get(self.step) {
            // SAFETY: a hint; the address lies in the store.
            unsafe {
                let line = from.add((step.at + self.item) as usize).cast::<i8>();
                for i in 0..S {
                    _mm_prefetch::<HINT>(line.add(64 * i));
                }
            }
            self.item += 1;
            if self.item == step.length + HEADER as u32 {
                *self = Self {
                    step: self.step + 1,
                    item: 0,
                };
            }
        }
    }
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
    // SAFETY: the streams exist only on processors with these features. All items of
    // the store and all slots come from the layout and the program, which made them
    // for a store of this size; the working row has the slots of the longest row.
    unsafe {
        match fault {
            None => run_ifma::<K, S, T, CHECK, false>(
                streams.ifma,
                stream,
                numbers,
                space,
                seed,
                None,
                out,
            ),
            _ => run_ifma::<K, S, T, CHECK, true>(
                streams.ifma,
                stream,
                numbers,
                space,
                seed,
                fault,
                out,
            ),
        }
    }
}

#[target_feature(enable = "avx512f,avx512dq,avx512cd,avx512ifma")]
unsafe fn run_ifma<
    const K: usize,
    const S: usize,
    const T: usize,
    const CHECK: bool,
    const FAULTS: bool,
>(
    v: Ifma,
    stream: &Stream,
    numbers: &[Number<K>],
    space: &mut Space<K, S, T>,
    seed: Lanes,
    fault: Option<Fault>,
    out: &mut impl Output<T>,
) -> Carried {
    unsafe {
        let most = stream.rows.iter().map(|row| row.slots).max().unwrap_or(0) as usize;
        if space.work.len() < most {
            space.work.resize(most, [Lanes::default(); T]);
        }
        let (zero, limb, no_move) = (_mm512_setzero_si512(), all(LIMB_MASK), _mm512_setzero_pd());
        let unit52 = real(1.0 / (1_u64 << 52) as f64);
        let inject = real(INJECT);
        let mut state = load(&seed);
        let mut loosest = no_move;
        let mut carried = Carried::default();
        let steps = &stream.steps[..];
        let items = space.store.as_mut_ptr();
        let work = space.work.as_mut_ptr();
        let place = fault.map(|fault| fault.place);
        let limb_of = fault.map_or((0, Lanes::default()), |fault| {
            let mut bits = Lanes::default();
            bits.0[fault.lane] = 1 << fault.bit;
            (fault.limb, bits)
        });
        let (mut near, mut far) = (Reader { step: 0, item: 0 }, Reader { step: 0, item: 0 });
        for _ in 0..AHEAD.1 {
            far.next::<S, _MM_HINT_T1>(steps, items);
        }
        for _ in 0..AHEAD.0 {
            near.next::<S, _MM_HINT_T0>(steps, items);
        }
        macro_rules! ahead {
            () => {
                near.next::<S, _MM_HINT_T0>(steps, items);
                far.next::<S, _MM_HINT_T1>(steps, items);
            };
        }
        let (mut term, mut step, mut next_place, mut next_weight, mut done) = (0, 0, 0, 0, 0);
        for (index, row) in stream.rows.iter().enumerate() {
            let slots = std::slice::from_raw_parts_mut(work, row.slots as usize);
            let own = &steps[step..row.steps as usize];
            if own.len() >= LONG {
                slots.fill([Lanes::default(); T]);
            }
            // The numbers of the equation.
            let terms = &stream.terms[term..row.terms as usize];
            (term, step) = (row.terms as usize, row.steps as usize);
            let mut unit = _mm256_set1_epi32(NO_EXPONENT);
            for &(_, number, _) in terms {
                let exponent = numbers.get_unchecked(number as usize).exponent.as_ptr();
                unit = _mm256_max_epi32(unit, _mm256_loadu_si256(exponent.cast()));
            }
            unit = _mm256_add_epi32(unit, _mm256_set1_epi32(HEADROOM as i32));
            let mut units = [0; LANES];
            _mm256_storeu_si256(units.as_mut_ptr().cast(), unit);
            let mut sum = [zero; S];
            for (index, &(slot, number, weight)) in terms.iter().enumerate() {
                let number = numbers.get_unchecked(number as usize);
                let by =
                    _mm256_sub_epi32(unit, _mm256_loadu_si256(number.exponent.as_ptr().cast()));
                let by = _mm512_cvtepi32_epi64(by);
                let mut x = [zero; T];
                if _mm512_cmpgt_epu64_mask(by, all(51)) == 0 {
                    let back = _mm512_sub_epi64(all(52), by);
                    let from: [Limbs; K] = std::array::from_fn(|i| load(&number.limbs[i]));
                    x[0] = _mm512_and_si512(_mm512_sllv_epi64(from[0], back), limb);
                    for i in 0..K - 1 {
                        let low = _mm512_srlv_epi64(from[i], by);
                        let high = _mm512_sllv_epi64(from[i + 1], back);
                        x[i + 1] = _mm512_and_si512(_mm512_or_si512(low, high), limb);
                    }
                    x[K] = _mm512_srav_epi64(from[K - 1], by);
                } else {
                    // Far below the largest one.
                    let mut far = [Lanes::default(); S];
                    limbs::add_number(v, number, &units, &mut far);
                    for i in 0..S {
                        x[i] = load(&far[i]);
                    }
                }
                if slot > 0 {
                    let first = slot & u32::from(FIRST) != 0;
                    let to = slots.get_unchecked_mut((slot & u32::from(FIRST - 1)) as usize);
                    for i in 0..=K {
                        let old = if first { zero } else { load(&to[i]) };
                        store(&mut to[i], _mm512_add_epi64(old, x[i]));
                    }
                    if first {
                        store(&mut to[K + 1], zero);
                    }
                }
                if CHECK {
                    let x: [Limbs; K] = std::array::from_fn(|i| x[i + 1]);
                    add_weighted(&mut sum, &x, weight);
                    if index % 1024 == 1023 {
                        carry(&mut sum);
                    }
                }
            }
            let mut working = Working { slots, unit: units };
            if CHECK {
                let sum: [Limbs; K] = scaled_down(&mut sum);
                store(&mut working.slots[0][0], zero);
                for i in 0..K {
                    store(&mut working.slots[0][i + 1], sum[i]);
                }
            } else {
                working.slots[0] = [Lanes::default(); T];
            }
            store(&mut working.slots[0][K + 1], zero);
            // The steps. A term of the equation has a part of what a product can have.
            let mut since = row.together as usize / (2 * K);
            for step in own {
                if since >= const { products_between_carries(K) } {
                    since = 0;
                    working.settle();
                }
                for _ in 0..HEADER - 1 {
                    ahead!();
                }
                let slot = step.slot as usize;
                let from = items.add(step.at as usize);
                let header = from.cast::<Lanes>();
                let pivot: [Limbs; S] = std::array::from_fn(|i| load(&*header.add(i)));
                let mut factor: [Limbs; S];
                loop {
                    let entry = working.slots.get_unchecked(slot);
                    let mut x: [Limbs; S] = std::array::from_fn(|i| load(&entry[i]));
                    carry(&mut x);
                    let mut full = exceeds(x[K], LIMB_BITS - 1);
                    x[K] = _mm512_and_si512(x[K], limb);
                    factor = product(&x, &pivot, S);
                    // The factor has to stay below one half.
                    let top = _mm512_or_si512(_mm512_slli_epi64::<52>(factor[K]), factor[K - 1]);
                    full |= exceeds(top, 49);
                    full |= _mm512_cmpneq_epi64_mask(factor[K], _mm512_srai_epi64::<63>(top));
                    if full == 0 {
                        break;
                    }
                    working.rescale(full);
                }
                let rest = &*header.add(S);
                if _mm512_test_epi64_mask(load(rest), load(rest)) != 0 {
                    for done in 0..rest.0.into_iter().max().unwrap_or(0) {
                        let more = (0..LANES).filter(|&l| rest.0[l] > done);
                        working.rescale(more.fold(0, |mask, l| mask | 1 << l));
                    }
                }
                let mut factor: [Limbs; K] = std::array::from_fn(|i| factor[i]);
                if FAULTS && place == Some(Place::Factor(done)) {
                    let x = &mut factor[limb_of.0];
                    *x = _mm512_xor_si512(*x, load(&limb_of.1));
                }
                done += 1;
                // How the factor moves: with the number, and with the pivot.
                let (inverse, moved) = (
                    load_real(&*header.add(S + 1)),
                    load_real(&*header.add(S + 2)),
                );
                let float = _mm512_mul_pd(_mm512_cvtepi64_pd(extend(factor[K - 1])), unit52);
                let entry = load_real(&working.slots.get_unchecked(slot)[K + 1]);
                let entry = _mm512_fmadd_pd(random(&mut state), inject, entry);
                let moves = _mm512_mul_pd(inverse, _mm512_fmadd_pd(float, moved, entry));
                let moves52 = _mm512_mul_pd(moves, unit52);
                let negative = _mm512_test_epi64_mask(factor[K - 1], all(SIGN));
                let slots = working.slots.as_mut_ptr();
                let entries = from.add(HEADER - 1);
                let places = stream.places.as_ptr().add(next_place);
                next_place += step.used as usize;
                for _ in step.used..step.length + 1 {
                    ahead!();
                }
                for index in 0..step.used as usize {
                    ahead!();
                    let (item, place) = *places.add(index);
                    let entry = &*entries.add(item as usize);
                    let old = !((place as i16 >> 15) as u8);
                    let to = &mut *slots.add((place & (FIRST - 1)) as usize);
                    let y: [Limbs; K] = std::array::from_fn(|i| load(&entry[i]));
                    let mut x: [Limbs; S] = std::array::from_fn(|i| {
                        _mm512_maskz_load_epi64(old, to[i].0.as_ptr().cast())
                    });
                    for i in 0..K {
                        for j in 0..K {
                            if i + j + 1 >= K {
                                x[i + j + 1 - K] =
                                    _mm512_madd52lo_epu64(x[i + j + 1 - K], factor[i], y[j]);
                            }
                            if i + j + 2 >= K {
                                x[i + j + 2 - K] =
                                    _mm512_madd52hi_epu64(x[i + j + 2 - K], factor[i], y[j]);
                            }
                        }
                    }
                    let below = _mm512_movepi64_mask(y[K - 1]);
                    for i in 0..K {
                        x[i + 1] = _mm512_mask_sub_epi64(x[i + 1], below, x[i + 1], factor[i]);
                        x[i + 1] = _mm512_mask_sub_epi64(x[i + 1], negative, x[i + 1], y[i]);
                    }
                    let before = _mm512_maskz_load_pd(old, to[K + 1].0.as_ptr().cast());
                    let by_entry = _mm512_fmadd_pd(float, load_real(&entry[K]), before);
                    let by_both = _mm512_fmadd_pd(moves52, _mm512_cvtepi64_pd(y[K - 1]), by_entry);
                    for i in 0..=K {
                        store(&mut to[i], x[i]);
                    }
                    store_real(&mut to[K + 1], by_both);
                }
                if FAULTS && place == Some(Place::Work(done)) {
                    let x = &mut working.slots[2][limb_of.0 + 1];
                    store(x, _mm512_xor_si512(load(x), load(&limb_of.1)));
                }
                since += 1;
            }
            let count = row.count as usize;
            if row.at == u32::MAX {
                let weights = &stream.weights[next_weight..next_weight + count];
                next_weight += count;
                let mut sum = [zero; S];
                let mut largest = no_move;
                for (index, entry) in working.slots[2..2 + count].iter_mut().enumerate() {
                    let moved =
                        _mm512_fmadd_pd(random(&mut state), inject, load_real(&entry[K + 1]));
                    store_real(&mut entry[K + 1], moved);
                    let mut x: [Limbs; S] = std::array::from_fn(|i| load(&entry[i]));
                    carry(&mut x);
                    if CHECK {
                        largest = _mm512_max_pd(largest, _mm512_abs_pd(moved));
                        let x: [Limbs; K] = std::array::from_fn(|i| x[i + 1]);
                        add_weighted(&mut sum, &x, weights[index].into());
                        if index % 1024 == 1023 {
                            carry(&mut sum);
                        }
                    }
                    for i in 0..=K {
                        store(&mut entry[i], x[i]);
                    }
                }
                if CHECK {
                    let entry = &working.slots[0];
                    let mut own: [Limbs; S] = std::array::from_fn(|i| load(&entry[i]));
                    carry(&mut own);
                    let own: [Limbs; K] = std::array::from_fn(|i| own[i + 1]);
                    let sum: [Limbs; K] = scaled_down(&mut sum);
                    let moved = _mm512_abs_pd(load_real(&entry[K + 1]));
                    let of_numbers = real(f64::from(1 << WEIGHT) / f64::from(1 << SCALE));
                    let moved = _mm512_fmadd_pd(largest, of_numbers, moved);
                    let allowed = _mm512_mul_pd(_mm512_add_pd(moved, inject), real(NOISE));
                    carried.wrong |= differ(&own, &sum, allowed);
                }
                let unit = working.unit;
                let slots = &mut working.slots[2..2 + count];
                out.target(row.row as usize - stream.pivots, slots, &unit);
                continue;
            }
            // Raise the row to the full range and store it.
            let (bits, whole) = raise_of::<S, T>(&mut working.slots[1..2 + count]);
            let up = _mm512_sub_epi64(bits, all(11));
            let down = _mm512_max_epi64(_mm512_sub_epi64(zero, up), zero);
            let positive = _mm512_max_epi64(up, zero);
            let whole = lanes(whole);
            let raise = Raise {
                up: positive,
                up_rest: _mm512_sub_epi64(all(52), positive),
                down,
                down_rest: _mm512_sub_epi64(all(52), down),
                any_down: _mm512_movepi64_mask(up) != 0,
                whole,
                most_whole: whole.into_iter().max().unwrap_or(0),
            };
            let shift = _mm512_add_epi64(up, _mm512_mullo_epi64(load(&Lanes(whole)), all(52)));
            let scale = power(shift);
            let to = items.add(row.at as usize);
            let (mut pivot, mut pivot_moves) = ([zero; K], no_move);
            for item in 0..count + 2 {
                let slot = working.slots.get_unchecked(item);
                let mut x: [Limbs; S] = std::array::from_fn(|i| load(&slot[i]));
                carry(&mut x);
                raise.apply(&mut x);
                let x: [Limbs; K] = std::array::from_fn(|i| x[i + 1]);
                let change = _mm512_mul_pd(random(&mut state), inject);
                let moved = _mm512_fmadd_pd(load_real(&slot[K + 1]), scale, change);
                if item == 1 {
                    (pivot, pivot_moves) = (x, moved);
                } else {
                    // The checksum goes before the entries.
                    let to = &mut *to.add(if item == 0 {
                        HEADER - 1
                    } else {
                        HEADER + item - 2
                    });
                    for i in 0..K {
                        store(&mut to[i], x[i]);
                    }
                    store_real(&mut to[K], moved);
                }
            }
            let header = to.cast::<Lanes>();
            let (inverse, rest, float, zeros) = reciprocal::<K, S>(&pivot);
            for i in 0..=K {
                store(&mut *header.add(i), inverse[i]);
            }
            store(&mut *header.add(S), rest);
            store_real(&mut *header.add(S + 1), float);
            store_real(&mut *header.add(S + 2), pivot_moves);
            loosest = _mm512_max_pd(loosest, _mm512_abs_pd(_mm512_mul_pd(float, pivot_moves)));
            let below = _mm512_max_epi64(_mm512_sub_epi64(shift, all(HEADROOM.into())), zero);
            let lost = lanes(_mm512_add_epi64(below, zeros));
            for (worst, lost) in carried.lost.iter_mut().zip(lost) {
                *worst = (*worst).max(lost as u32);
            }
            if FAULTS && place == Some(Place::Stored(index)) && count > 0 {
                let x = &mut (*to.add(HEADER + count / 2))[limb_of.0];
                store(x, _mm512_xor_si512(load(x), load(&limb_of.1)));
            }
            if FAULTS && place == Some(Place::Pivot(index)) {
                let x = &mut *header.add(limb_of.0);
                store(x, _mm512_xor_si512(load(x), load(&limb_of.1)));
            }
        }
        let mut loose = Lanes::default();
        store_real(&mut loose, loosest);
        carried.loose = loose.0.map(f64::from_bits);
        carried
    }
}

/// A weighted sum as a checksum: without its last bits.
#[inline(always)]
unsafe fn scaled_down<const K: usize, const S: usize>(sum: &mut [Limbs; S]) -> [Limbs; K] {
    unsafe {
        carry(sum);
        std::array::from_fn(|i| {
            let low = _mm512_srli_epi64::<SCALE>(sum[i]);
            let high = _mm512_slli_epi64::<{ LIMB_BITS - SCALE }>(sum[i + 1]);
            let x = _mm512_or_si512(low, high);
            if i + 1 < K {
                _mm512_and_si512(x, all(LIMB_MASK))
            } else {
                x
            }
        })
    }
}

/// Lanes in which two checksums differ by more than is allowed, in units of the last
/// place of a number.
#[inline(always)]
unsafe fn differ<const K: usize>(a: &[Limbs; K], b: &[Limbs; K], allowed: Real) -> u8 {
    unsafe {
        let mut size = _mm512_setzero_pd();
        for i in (0..K).rev() {
            let part = _mm512_cvtepi64_pd(_mm512_sub_epi64(a[i], b[i]));
            size = _mm512_fmadd_pd(size, real((1_u64 << 52) as f64), part);
        }
        !_mm512_cmp_pd_mask::<_CMP_LE_OQ>(_mm512_abs_pd(size), allowed)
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
