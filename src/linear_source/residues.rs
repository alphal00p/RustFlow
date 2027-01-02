//! Which entries vanish exactly, for eight lanes at once: a replay modulo primes just
//! below `2^50`, for processors with AVX-512 IFMA. The same statement as that of
//! [`Plan::exact`](super::lengths::Plan::exact), which stays the reference and says what
//! is the matter if a pivot vanishes.
//!
//! For a prime `2^50 - k` a product `low + 2^52 high` is `low + 4 k high`. The sums of
//! the low and of the high parts are kept apart and reduced when a number is used.
use super::carried::{HEADER, Stream, Streams};
use super::limbs::Lanes;
use std::arch::x86_64::*;

/// What the primes lack to `2^50`. An entry that is called zero is not with a
/// probability of about `2^-150`.
pub(super) const BELOW: [u64; 3] = [27, 35, 51];
const BITS: u32 = 50;
/// How many numbers of 50 bits a sum can take.
const ROOM: u32 = 1 << (64 - BITS);

type Residues = __m512i;

#[derive(Clone, Copy)]
struct Prime {
    lack: Residues,
    /// The prime itself.
    prime: Residues,
    /// Its low bits, all set.
    mask: Residues,
}

impl Prime {
    #[inline(always)]
    unsafe fn new(below: u64) -> Self {
        unsafe {
            Self {
                lack: _mm512_set1_epi64(below as i64),
                prime: _mm512_set1_epi64(((1 << BITS) - below) as i64),
                mask: _mm512_set1_epi64((1 << BITS) - 1),
            }
        }
    }

    /// The residue below the prime of any number of 64 bits.
    #[inline(always)]
    unsafe fn reduce(self, x: Residues) -> Residues {
        unsafe {
            let high = _mm512_srli_epi64::<BITS>(x);
            let low = _mm512_and_si512(x, self.mask);
            let sum = _mm512_madd52lo_epu64(low, high, self.lack);
            _mm512_min_epu64(sum, _mm512_sub_epi64(sum, self.prime))
        }
    }

    /// The residue of `low + 2^52 high`.
    #[inline(always)]
    unsafe fn join(self, low: Residues, high: Residues) -> Residues {
        unsafe {
            // Below 2^50 times less than 2^8, and a number below 2^51.
            let high = _mm512_mullo_epi64(self.reduce(high), _mm512_slli_epi64::<2>(self.lack));
            self.reduce(_mm512_add_epi64(self.reduce(low), high))
        }
    }

    #[inline(always)]
    unsafe fn multiply(self, a: Residues, b: Residues) -> Residues {
        unsafe {
            let zero = _mm512_setzero_si512();
            let low = _mm512_madd52lo_epu64(zero, a, b);
            let high = _mm512_madd52hi_epu64(zero, a, b);
            // `high` is below 2^48.
            let high = _mm512_mullo_epi64(high, _mm512_slli_epi64::<2>(self.lack));
            self.reduce(_mm512_add_epi64(low, high))
        }
    }

    /// `x^(p - 2)`: the inverse, and zero for zero.
    #[inline(always)]
    unsafe fn invert(self, x: Residues, below: u64) -> Residues {
        unsafe {
            let exponent = (1_u64 << BITS) - below - 2;
            let mut powers = [x; 16];
            for i in 2..16 {
                powers[i] = self.multiply(powers[i - 1], x);
            }
            // Four bits at a time from the top; 50 bits are 12 times four and two.
            let mut out = powers[(exponent >> 48) as usize & 3];
            for digit in (0..12).rev() {
                for _ in 0..4 {
                    out = self.multiply(out, out);
                }
                let digit = (exponent >> (4 * digit)) as usize & 15;
                if digit > 0 {
                    out = self.multiply(out, powers[digit]);
                }
            }
            out
        }
    }
}

#[inline(always)]
unsafe fn load(x: &Lanes) -> Residues {
    unsafe { _mm512_load_si512(x.0.as_ptr().cast()) }
}
#[inline(always)]
unsafe fn store(x: &mut Lanes, value: Residues) {
    unsafe { _mm512_store_si512(x.0.as_mut_ptr().cast(), value) }
}

/// Replay with residues modulo the prime `2^50 - below`, one for every number and
/// lane. Clears the lanes of `zero` in which an entry does not vanish; entries count
/// over all targets, which start at `first`. The result has the lanes in which a pivot
/// vanishes: they say nothing then.
pub(super) fn vanishing(
    streams: &Streams,
    below: u64,
    numbers: &[Lanes],
    first: &[usize],
    zero: &mut [u8],
) -> u8 {
    let mut store = vec![Lanes::default(); streams.layout.size];
    let mut pivots = 0;
    for stream in [&streams.fixed, &streams.moving] {
        // SAFETY: the streams exist only on processors with these features; places and
        // slots are those of a layout for a store of this size.
        pivots |= unsafe { run(stream, below, numbers, &mut store, first, zero) };
    }
    pivots
}

#[target_feature(enable = "avx512f,avx512dq,avx512ifma")]
unsafe fn run(
    stream: &Stream,
    below: u64,
    numbers: &[Lanes],
    items: &mut [Lanes],
    first: &[usize],
    zero: &mut [u8],
) -> u8 {
    unsafe {
        let prime = Prime::new(below);
        let none = _mm512_setzero_si512();
        let most = stream.rows.iter().map(|row| row.slots).max().unwrap_or(0) as usize;
        // Sums of the low and of the high parts. Slot 0 is the checksum of the other
        // replays and stays empty here.
        let mut work = vec![[Lanes::default(); 2]; most];
        let (mut term, mut step, mut place, mut vanishing) = (0, 0, 0, 0);
        for row in &stream.rows {
            work[..row.slots as usize].fill([Lanes::default(); 2]);
            for &(slot, number, _) in &stream.terms[term..row.terms as usize] {
                let slot = super::carried::slot_of(slot);
                if slot > 0 {
                    let to = &mut work[slot][0];
                    store(
                        to,
                        _mm512_add_epi64(load(to), load(&numbers[number as usize])),
                    );
                }
            }
            let mut used = row.together;
            for step in &stream.steps[step..row.steps as usize] {
                // The low part of a product has 52 bits, the high one 48.
                if used + 4 > ROOM {
                    for part in work[..row.slots as usize].as_flattened_mut() {
                        store(part, prime.reduce(load(part)));
                    }
                    used = 1;
                }
                used += 4;
                let from = items.as_ptr().add(step.at as usize);
                let [low, high] = work.get_unchecked(step.slot as usize);
                let x = prime.join(load(low), load(high));
                // The stored inverse has the sign of the factor already.
                let factor = prime.multiply(x, load(&*from));
                let entries = from.add(HEADER - 1);
                for &(item, slot) in stream
                    .places
                    .get_unchecked(place + 1..place + step.used as usize)
                {
                    let y = load(&*entries.add(item as usize));
                    let slot = super::carried::slot_of(slot.into());
                    let [low, high] = work.get_unchecked_mut(slot);
                    store(low, _mm512_madd52lo_epu64(load(low), factor, y));
                    store(high, _mm512_madd52hi_epu64(load(high), factor, y));
                }
                place += step.used as usize;
            }
            (term, step) = (row.terms as usize, row.steps as usize);
            let count = row.count as usize;
            if row.at == u32::MAX {
                let start = first[row.row as usize - stream.pivots];
                for (zero, [low, high]) in zero[start..].iter_mut().zip(&work[2..2 + count]) {
                    let x = prime.join(load(low), load(high));
                    *zero &= _mm512_testn_epi64_mask(x, x);
                }
                continue;
            }
            let to = &mut items[row.at as usize..][..HEADER + count];
            for (to, [low, high]) in to[HEADER..].iter_mut().zip(&work[2..2 + count]) {
                store(to, prime.join(load(low), load(high)));
            }
            let pivot = prime.join(load(&work[1][0]), load(&work[1][1]));
            vanishing |= _mm512_testn_epi64_mask(pivot, pivot);
            let inverse = prime.invert(pivot, below);
            let negative = _mm512_test_epi64_mask(inverse, inverse);
            store(
                &mut to[0],
                _mm512_mask_sub_epi64(none, negative, prime.prime, inverse),
            );
        }
        vanishing
    }
}
