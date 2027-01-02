//! Fixed-point numbers of 3 to 12 limbs of 52 bits in eight lanes, for one
//! purpose: rows of a sparse elimination.
//!
//! A row has one common unit per lane, so its entries carry neither an exponent
//! nor a sign of their own: an entry is an integer in two's complement whose
//! limbs lie in eight lanes side by side, the top limb as a signed 64-bit number.
//! The largest entry of a finished row fills the limbs in every lane.
//!
//! * [`add_products`] adds a multiple of one row to a working row. The columns
//!   of the working row are signed 64-bit sums; carries are taken once in about
//!   a hundred products ([`settle`]).
//! * [`multiplier`] forms the factor of a step from the entry that the step
//!   removes. It reports the lanes in which the working row has outgrown its
//!   unit; [`rescale`] then takes a larger unit on the spot.
//! * [`finish`] moves the entries of a complete row to the full length, and
//!   [`reciprocal`] prepares its pivot.
//!
//! All of it is written once in terms of [`Vector`]. Integer operations and
//! binary64 divisions have exactly defined results, so the portable version and
//! the one with AVX-512 agree in every bit.
//!
//! `K` is the number of limbs of a stored number and `N` that of the working
//! row: `N = K`, or `N = K + 1` with one guard limb, which keeps the truncation
//! of the products below the rounding of the stored rows.
mod convert;
#[cfg(test)]
mod tests;
mod vector;

pub(crate) use convert::{NO_EXPONENT, Number, add_number, join};
pub(crate) use vector::*;

/// Largest number of limbs of a stored number.
pub(crate) const MAX_LIMBS: usize = 12;
/// Limbs of the longest intermediate number: a working row with its guard limb
/// and one more for the values above its range.
const LONG: usize = MAX_LIMBS + 2;
/// Products after which carries must be taken: one product of numbers with
/// `limbs` limbs adds less than `2 limbs` times `2^52` to a column, which must
/// stay below `2^63`.
pub(crate) const fn products_between_carries(limbs: usize) -> usize {
    let most = ((1 << 11) - 1) / (2 * limbs);
    if most < 100 { most } else { 100 }
}
/// Bits by which [`rescale`] enlarges the unit of a working row.
pub(crate) const RESCALE_BITS: u32 = 10;
/// Leading zeros of a pivot that its reciprocal takes up. A smaller pivot needs
/// a larger unit of the row to which its row is added.
const MOST_ZEROS: u32 = 48;
/// Unused bits above the largest entry of a fresh working row.
pub(crate) const HEADROOM: u32 = 6;

/// The sign bit of a limb in two's complement.
const SIGN: u64 = 1 << (LIMB_BITS - 1);

/// Take the carries: limbs of 52 bits below a signed top.
#[inline(always)]
fn carry<V: Vector>(v: V, x: &mut [V::V]) {
    let mask = v.splat(LIMB_MASK);
    for i in 1..x.len() {
        x[i] = v.add(x[i], v.carry(x[i - 1]));
        x[i - 1] = v.and(x[i - 1], mask);
    }
}

/// Lanes in which the signed number `x` needs more than `bits` bits and a sign.
#[inline(always)]
fn exceeds<V: Vector>(v: V, x: V::V, bits: u32) -> u8 {
    v.test(v.xor(x, v.sign(x)), v.splat(!((1 << bits) - 1)))
}

/// The limbs `first ..` of the product of two numbers in two's complement, with
/// the carry of the limb below and without what lies further below. The last limb
/// is signed if it is the top of the product; otherwise its bits above 52 mean
/// nothing.
#[inline(always)]
fn product<V: Vector>(v: V, a: &[V::V], b: &[V::V], first: usize, out: &mut [V::V]) {
    let zero = v.splat(0);
    let (below, sign) = (usize::from(first > 0), v.splat(SIGN));
    let mut sum = [zero; 2 * LONG + 1];
    let length = out.len() + below;
    let start = first - below;
    for i in 0..a.len() {
        for j in 0..b.len() {
            if i + j >= start && i + j < start + length {
                sum[i + j - start] = v.add_low(sum[i + j - start], a[i], b[j]);
            }
            if i + j + 1 >= start && i + j + 1 < start + length {
                sum[i + j + 1 - start] = v.add_high(sum[i + j + 1 - start], a[i], b[j]);
            }
        }
    }
    for (x, y) in [(a, b), (b, a)] {
        let negative = v.test(x[x.len() - 1], sign);
        for (j, &limb) in y.iter().enumerate() {
            let at = x.len() + j;
            if at >= start && at < start + length {
                sum[at - start] = v.sub_where(negative, sum[at - start], limb);
            }
        }
    }
    carry(v, &mut sum[..length]);
    if start + length == a.len() + b.len() {
        sum[length - 1] = extend(v, sum[length - 1]);
    }
    out.copy_from_slice(&sum[below..length]);
}

/// `x 2^by` per lane, `by < 52`: the limbs of `out` are those of `x`, of which
/// the top is signed.
#[inline(always)]
fn raise<V: Vector>(v: V, x: &mut [V::V], by: V::V) {
    let (mask, rest) = (v.splat(LIMB_MASK), v.sub(v.splat(LIMB_BITS as u64), by));
    for i in (1..x.len()).rev() {
        x[i] = v.or(v.raise(x[i], by), v.lower(x[i - 1], rest));
        if i + 1 < x.len() {
            x[i] = v.and(x[i], mask);
        }
    }
    x[0] = v.and(v.raise(x[0], by), mask);
}

/// Move the limbs up by a whole number of limbs per lane.
#[inline(always)]
fn raise_limbs<V: Vector>(v: V, x: &mut [V::V], by: &[u32; LANES]) {
    let zero = v.splat(0);
    for stage in 1..=by.iter().copied().max().unwrap_or(0) {
        let lanes = mask_of(|l| by[l] >= stage);
        for i in (1..x.len()).rev() {
            x[i] = v.select(lanes, x[i], x[i - 1]);
        }
        x[0] = v.select(lanes, x[0], zero);
    }
}

/// `x 2^-by` per lane, `by < 52`: the limbs of `out` are those of `x`, of which
/// the top is signed.
#[inline(always)]
fn lower<V: Vector>(v: V, x: &mut [V::V], by: V::V) {
    let (mask, rest) = (v.splat(LIMB_MASK), v.sub(v.splat(LIMB_BITS as u64), by));
    let top = x.len() - 1;
    for i in 0..top {
        x[i] = v.and(v.or(v.lower(x[i], by), v.raise(x[i + 1], rest)), mask);
    }
    // Two shifts, since `64 - by` may be 64.
    let sign = v.raise(v.raise(v.sign(x[top]), rest), v.splat(12));
    x[top] = v.or(v.lower(x[top], by), sign);
}

/// Move the limbs down by a whole number of limbs per lane; the sign comes in
/// from above.
#[inline(always)]
fn lower_limbs<V: Vector>(v: V, x: &mut [V::V], by: &[u32; LANES]) {
    let top = x.len() - 1;
    for stage in 1..=by.iter().copied().max().unwrap_or(0) {
        let lanes = mask_of(|l| by[l] >= stage);
        for i in 0..top {
            let from = if i + 1 == top {
                v.and(x[top], v.splat(LIMB_MASK))
            } else {
                x[i + 1]
            };
            x[i] = v.select(lanes, x[i], from);
        }
        x[top] = v.select(lanes, x[top], v.sign(x[top]));
    }
}

/// The signed number in the low 52 bits.
#[inline(always)]
fn extend<V: Vector>(v: V, x: V::V) -> V::V {
    let sign = v.splat(SIGN);
    v.sub(v.xor(v.and(x, v.splat(LIMB_MASK)), sign), sign)
}

#[inline(always)]
fn mask_of(f: impl Fn(usize) -> bool) -> u8 {
    (0..LANES).fold(0, |mask, l| mask | u8::from(f(l)) << l)
}

#[inline(always)]
fn lanes(f: impl Fn(usize) -> u64) -> Lanes {
    Lanes(std::array::from_fn(f))
}

/// Add `multiplier` times the entries of a stored row to the working row. Entry
/// `e` goes to `work[place[columns[e]]]`.
///
/// The limbs of both factors are multiplied as if they were not negative. For a
/// negative entry this is `2^(52 K)` times the multiplier too much, and for a
/// negative multiplier `2^(52 K)` times the entry, here with its sign.
///
/// The numbers from the start of `next` will be used soon.
#[inline(always)]
pub(crate) fn add_products<V: Vector, const K: usize, const N: usize>(
    v: V,
    work: &mut [[Lanes; N]],
    place: &[u32],
    entries: &[[Lanes; K]],
    columns: &[u32],
    multiplier: &[Lanes; K],
    next: &[[Lanes; K]],
) {
    let guard = const { N - K };
    let sign = v.splat(SIGN);
    let c: [V::V; K] = std::array::from_fn(|i| v.load(&multiplier[i]));
    let c_negative = v.test(c[K - 1], sign);
    for (e, (entry, &column)) in entries.iter().zip(columns).enumerate() {
        if let Some(next) = next.get(e) {
            v.prefetch(next);
        }
        let target = &mut work[place[column as usize] as usize];
        let r: [V::V; K] = std::array::from_fn(|i| v.load(&entry[i]));
        let mut w: [V::V; N] = std::array::from_fn(|i| v.load(&target[i]));
        let r_negative = v.test(r[K - 1], sign);
        for (i, &c) in c.iter().enumerate() {
            for (j, &r) in r.iter().enumerate() {
                let at = i + j + guard;
                if at >= K {
                    w[at - K] = v.add_low(w[at - K], c, r);
                }
                if at + 1 >= K {
                    w[at + 1 - K] = v.add_high(w[at + 1 - K], c, r);
                }
            }
        }
        for i in 0..K {
            let x = v.sub_where(r_negative, w[guard + i], c[i]);
            w[guard + i] = v.sub_where(c_negative, x, r[i]);
        }
        for i in 0..N {
            v.store(&mut target[i], w[i]);
        }
    }
}

/// The numbers of a complex factor for [`add_complex_product`]: real part, imaginary
/// part and the negative of the imaginary part, each as [`multiplier`] gives it.
pub(crate) type Factor<const K: usize> = [[Lanes; K]; 3];

/// The negative of a number whose limbs have 52 bits, also the top, and of which one
/// bit at least is free.
#[inline(always)]
pub(crate) fn negative<V: Vector, const K: usize>(v: V, x: &[Lanes; K]) -> [Lanes; K] {
    let limb = v.splat(LIMB_MASK);
    let mut m: [V::V; K] = std::array::from_fn(|i| v.and(v.xor(v.load(&x[i]), limb), limb));
    m[0] = v.add(m[0], v.splat(1));
    carry(v, &mut m);
    m[K - 1] = v.and(m[K - 1], limb);
    let mut out = [Lanes::default(); K];
    for (out, m) in out.iter_mut().zip(m) {
        v.store(out, m);
    }
    out
}

/// An eighth of the conjugate of a complex number that is as long as its limbs allow.
#[inline(always)]
pub(crate) fn conjugate<V: Vector, const K: usize>(v: V, x: &[[Lanes; K]; 2]) -> Factor<K> {
    let [re, im] = [0, 1].map(|part| {
        let mut m: [V::V; K] = std::array::from_fn(|i| v.load(&x[part][i]));
        lower(v, &mut m, v.splat(3));
        m[K - 1] = v.and(m[K - 1], v.splat(LIMB_MASK));
        let mut out = [Lanes::default(); K];
        for (out, m) in out.iter_mut().zip(m) {
            v.store(out, m);
        }
        out
    });
    [re, negative(v, &im), im]
}

/// Add a product of complex numbers to an entry of a working row, see
/// [`add_products`]. To each part this adds two products.
#[inline(always)]
pub(crate) fn add_complex_product<V: Vector, const K: usize, const N: usize>(
    v: V,
    target: &mut [[Lanes; N]; 2],
    entry: &[[Lanes; K]; 2],
    factor: &Factor<K>,
) {
    let guard = const { N - K };
    let sign = v.splat(SIGN);
    for (part, pairs) in [[(0, 0), (2, 1)], [(0, 1), (1, 0)]].into_iter().enumerate() {
        let mut w: [V::V; N] = std::array::from_fn(|i| v.load(&target[part][i]));
        for (of_factor, of_entry) in pairs {
            let c: [V::V; K] = std::array::from_fn(|i| v.load(&factor[of_factor][i]));
            let r: [V::V; K] = std::array::from_fn(|i| v.load(&entry[of_entry][i]));
            for (i, &c) in c.iter().enumerate() {
                for (j, &r) in r.iter().enumerate() {
                    let at = i + j + guard;
                    if at >= K {
                        w[at - K] = v.add_low(w[at - K], c, r);
                    }
                    if at + 1 >= K {
                        w[at + 1 - K] = v.add_high(w[at + 1 - K], c, r);
                    }
                }
            }
            let (c_negative, r_negative) = (v.test(c[K - 1], sign), v.test(r[K - 1], sign));
            for i in 0..K {
                let x = v.sub_where(r_negative, w[guard + i], c[i]);
                w[guard + i] = v.sub_where(c_negative, x, r[i]);
            }
        }
        for i in 0..N {
            v.store(&mut target[part][i], w[i]);
        }
    }
}

/// Take the carries of a working row. Returns the lanes that need a larger unit
/// before further products are added.
#[inline(always)]
pub(crate) fn settle<V: Vector, const N: usize>(v: V, work: &mut [[Lanes; N]]) -> u8 {
    let mut full = 0;
    for entry in work {
        let mut x: [V::V; N] = std::array::from_fn(|i| v.load(&entry[i]));
        carry(v, &mut x);
        full |= exceeds(v, x[N - 1], LIMB_BITS + 6);
        for i in 0..N {
            v.store(&mut entry[i], x[i]);
        }
    }
    full
}

/// Enlarge the unit of a working row by [`RESCALE_BITS`] bits in the given lanes.
#[inline(always)]
pub(crate) fn rescale<V: Vector, const N: usize>(v: V, work: &mut [[Lanes; N]], mask: u8) {
    let by = v.splat(u64::from(RESCALE_BITS));
    for entry in work {
        let mut x: [V::V; N] = std::array::from_fn(|i| v.load(&entry[i]));
        carry(v, &mut x);
        let mut shifted = x;
        lower(v, &mut shifted, by);
        for i in 0..N {
            v.store(&mut entry[i], v.select(mask, x[i], shifted[i]));
        }
    }
}

/// The factor `C = x M` of a step from the entry `x` of the working row that it
/// removes and the prepared pivot `M` of the row that it subtracts, in the unit
/// of the working row. All limbs of `C` have 52 bits, also the top. In the lanes
/// of the returned mask the working row needs a larger unit first.
#[inline(always)]
pub(crate) fn multiplier<V: Vector, const K: usize, const N: usize>(
    v: V,
    entry: &[Lanes; N],
    pivot: &[Lanes],
    out: &mut [Lanes; K],
) -> u8 {
    let mut x: [V::V; N] = std::array::from_fn(|i| v.load(&entry[i]));
    carry(v, &mut x);
    let mut full = exceeds(v, x[N - 1], LIMB_BITS - 1);
    x[N - 1] = v.and(x[N - 1], v.splat(LIMB_MASK));
    let mut m = [v.splat(0); MAX_LIMBS + 1];
    for (m, pivot) in m[..=K].iter_mut().zip(pivot) {
        *m = v.load(pivot);
    }
    // The point of M lies above K limbs; N limbs of the product are dropped.
    let mut c = [v.splat(0); MAX_LIMBS + 1];
    product(v, &x, &m[..=K], N, &mut c[..=K]);
    // C must leave three bits of its K limbs free.
    let top = v.or(v.raise(c[K], v.splat(u64::from(LIMB_BITS))), c[K - 1]);
    full |= exceeds(v, top, LIMB_BITS - 3);
    full |= v.test(v.xor(c[K], v.sign(top)), v.splat(u64::MAX));
    for i in 0..K {
        v.store(&mut out[i], c[i]);
    }
    full
}

/// Bring the entries `work` of a complete row to the largest unit in which the
/// largest of them still fits, per lane. Returns the binary logarithm of the old
/// unit in terms of the new one: `out = 2^shift work`, where both are read as
/// fractions of the full range; a lane without any entry gets `None`. The first
/// entries go to `first`, the others to `rest`.
#[inline(always)]
pub(crate) fn finish<V: Vector, const K: usize, const N: usize>(
    v: V,
    work: &mut [[Lanes; N]],
    first: &mut [[Lanes; K]],
    rest: &mut [[Lanes; K]],
) -> [Option<i32>; LANES] {
    let zero = v.splat(0);
    let limb = v.splat(LIMB_MASK);
    // One limb more on top for the bits above the range.
    let mut any = [zero; MAX_LIMBS + 2];
    for entry in work.iter_mut() {
        let mut x: [V::V; N] = std::array::from_fn(|i| v.load(&entry[i]));
        carry(v, &mut x);
        let sign = v.sign(x[N - 1]);
        for i in 0..N - 1 {
            any[i] = v.or(any[i], v.xor(x[i], v.and(sign, limb)));
            v.store(&mut entry[i], x[i]);
        }
        let top = v.xor(x[N - 1], sign);
        any[N - 1] = v.or(any[N - 1], v.and(top, limb));
        any[N] = v.or(any[N], v.lower(top, v.splat(u64::from(LIMB_BITS))));
        v.store(&mut entry[N - 1], x[N - 1]);
    }
    let mut bits = [Lanes::default(); MAX_LIMBS + 2];
    for (bits, any) in bits.iter_mut().zip(any) {
        v.store(bits, any);
    }
    // Free bits below the sign bit of the longer number.
    let free: [Option<u32>; LANES] = std::array::from_fn(|l| {
        (0..=N).rev().find(|&i| bits[i].0[l] != 0).map(|i| {
            let used = 64 - bits[i].0[l].leading_zeros() + LIMB_BITS * i as u32;
            LIMB_BITS * (N as u32 + 1) - 1 - used
        })
    });
    let shift = free.map(|free| free.unwrap_or(0));
    let whole = shift.map(|shift| shift / LIMB_BITS);
    let part = v.load(&lanes(|l| u64::from(shift[l] % LIMB_BITS)));
    for (entry, out) in work.iter().zip(first.iter_mut().chain(rest)) {
        let mut x = [zero; LONG];
        for i in 0..N {
            x[i] = v.load(&entry[i]);
        }
        x[N] = v.carry(x[N - 1]);
        x[N - 1] = v.and(x[N - 1], limb);
        raise_limbs(v, &mut x[..=N], &whole);
        raise(v, &mut x[..=N], part);
        for i in 0..K - 1 {
            v.store(&mut out[i], x[N + 1 - K + i]);
        }
        v.store(&mut out[K - 1], extend(v, x[N]));
    }
    free.map(|free| free.map(|free| free as i32 - LIMB_BITS as i32))
}

/// Signed numbers of a finished row in units of their last place, right to about 50 bits.
#[inline(always)]
pub(crate) fn leading<const K: usize>(number: &[Lanes; K]) -> [f64; LANES] {
    let limb = (1_u64 << LIMB_BITS) as f64;
    let top = number[K - 1].0.map(|top| top as i64 as f64);
    let lower = number[..K - 1].iter().rev();
    // The first sums, at which leading zeros cancel, are exact.
    lower.fold(top, |sum, x| {
        std::array::from_fn(|l| sum[l] * limb + x.0[l] as f64)
    })
}

/// Prepare the pivot `p` of a finished row: `out[..=K]` is `M` with `K` limbs
/// below the point and one above, and `out[K + 1]` is `r` for
/// `-2^(52 K) / p = M 2^(r RESCALE_BITS)`. Most pivots have `r = 0`. Returns the
/// leading zeros of the pivot, that is how far it lies below the largest entry of
/// its row. The pivot is not usable if fewer than one limb of it is left.
#[inline(always)]
pub(crate) fn reciprocal<V: Vector, const K: usize>(
    v: V,
    p: &[Lanes; K],
    out: &mut [Lanes],
) -> [u32; LANES] {
    let zero = v.splat(0);
    let limb = v.splat(LIMB_MASK);
    // Absolute value: complement and one unit more.
    let mut m = [zero; MAX_LIMBS + 1];
    for (m, p) in m.iter_mut().zip(p) {
        *m = v.and(v.load(p), limb);
    }
    let negative = v.test(m[K - 1], v.splat(SIGN));
    for m in &mut m[..K] {
        *m = v.select(negative, *m, v.xor(*m, limb));
    }
    m[0] = v.add(m[0], v.select(negative, zero, v.splat(1)));
    carry(v, &mut m[..=K]);
    let mut absolute = [Lanes::default(); K];
    for (absolute, m) in absolute.iter_mut().zip(m) {
        v.store(absolute, m);
    }
    let zeros: [u32; LANES] = std::array::from_fn(|l| {
        let top = (0..K).rev().find(|&i| absolute[i].0[l] != 0);
        top.map_or(LIMB_BITS * K as u32, |i| {
            (absolute[i].0[l] << 12).leading_zeros() + LIMB_BITS * (K - 1 - i) as u32
        })
    });
    let rescales = zeros.map(|zeros| zeros.saturating_sub(MOST_ZEROS).div_ceil(RESCALE_BITS));
    raise_limbs(v, &mut m[..K], &zeros.map(|zeros| zeros / LIMB_BITS));
    raise(
        v,
        &mut m[..K],
        v.load(&lanes(|l| u64::from(zeros[l] % LIMB_BITS))),
    );
    // Now 1/2 <= m < 1 in units of 2^(52 K): start with the quotient of the
    // leading 104 bits in binary64 and double its length.
    let (mut high, mut next) = (Lanes::default(), Lanes::default());
    v.store(&mut high, m[K - 1]);
    v.store(&mut next, m[K - 2]);
    let unit = (1_u64 << LIMB_BITS) as f64;
    let start = lanes(|l| {
        let m = high.0[l].max(SIGN) as f64 / unit + next.0[l] as f64 / unit / unit;
        (unit / m) as u64
    });
    let start = v.load(&start);
    let mut x = [zero; MAX_LIMBS + 1];
    x[K - 1] = v.and(start, limb);
    x[K] = v.lower(start, v.splat(u64::from(LIMB_BITS)));
    let mut good = 50;
    while good < LIMB_BITS as usize * K + 4 {
        // e = 1 - m x, x += x e
        let mut e = [zero; MAX_LIMBS + 1];
        product(v, &m[..=K], &x[..=K], K, &mut e[..=K]);
        for e in &mut e[..=K] {
            *e = v.sub(zero, *e);
        }
        e[K] = v.add(e[K], v.splat(1));
        carry(v, &mut e[..=K]);
        e[K] = v.and(e[K], limb);
        let mut d = [zero; MAX_LIMBS + 1];
        product(v, &x[..=K], &e[..=K], K, &mut d[..=K]);
        for i in 0..=K {
            x[i] = v.add(x[i], d[i]);
        }
        carry(v, &mut x[..=K]);
        x[K] = v.and(x[K], limb);
        good *= 2;
    }
    let by = lanes(|l| u64::from((zeros[l] - rescales[l] * RESCALE_BITS).min(MOST_ZEROS)));
    raise(v, &mut x[..=K], v.load(&by));
    for x in &mut x[..=K] {
        *x = v.select(negative, v.sub(zero, *x), *x);
    }
    carry(v, &mut x[..=K]);
    x[K] = v.and(x[K], limb);
    for i in 0..=K {
        v.store(&mut out[i], x[i]);
    }
    out[K + 1] = lanes(|l| u64::from(rescales[l]));
    zeros
}

/// Take the carries of one entry.
pub(crate) fn settled(entry: &mut [Lanes]) {
    for l in 0..LANES {
        for i in 1..entry.len() {
            let carry = entry[i - 1].0[l] as i64 >> LIMB_BITS;
            entry[i].0[l] = entry[i].0[l].wrapping_add(carry as u64);
            entry[i - 1].0[l] &= LIMB_MASK;
        }
    }
}
