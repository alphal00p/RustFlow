//! Which entries vanish exactly, for eight lanes at once: a replay modulo primes just
//! below `2^50`. The same statement as that of
//! [`Plan::exact`](super::lengths::Plan::exact), which stays the reference and says what
//! is the matter if a pivot vanishes.
//!
//! For a prime `2^50 - k` a product `low + 2^52 high` is `low + 4 k high`. The sums of
//! the low and of the high parts are kept apart and reduced when a number is used.
use super::carried::{HEADER, Stream, Streams, slot_of};
use super::limbs::Lanes;
use crate::wide::by_way;

/// What the primes lack to `2^50`. An entry that is called zero is not with a
/// probability of about `2^-150`.
pub(super) const BELOW: [u64; 3] = [27, 35, 51];
const BITS: u32 = 50;
/// How many numbers of 50 bits a sum can take.
const ROOM: u32 = 1 << (64 - BITS);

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
        // Places and slots are those of a layout for a store of this size, which makes
        // the call sound.
        pivots |= by_way!(
            streams.way,
            run(stream, below, numbers, &mut store, first, zero)
        );
    }
    pivots
}

/// The kernels with the instructions of AVX-512.
#[cfg(target_arch = "x86_64")]
mod avx512 {
    use super::*;
    use crate::wide::avx512::*;
    include!("residues/kernel.rs");
}

/// The same with AVX2 and FMA.
#[cfg(target_arch = "x86_64")]
#[allow(unused_unsafe)]
mod avx2 {
    use super::*;
    use crate::wide::avx2::*;
    include!("residues/kernel.rs");
}

/// The same without special instructions.
#[allow(unused_unsafe)]
mod plain {
    use super::*;
    use crate::wide::plain::*;
    include!("residues/kernel.rs");
}
