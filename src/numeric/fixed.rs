//! Fixed-width multiprecision arithmetic for series generation.
//!
//! A [`Real<L>`] is an MPFR number in a flat, inline form: an `L`-limb
//! significand normalized like MPFR's (the top bit of the top limb set), a
//! binary exponent with MPFR's convention `value = ±(m / 2^(64L)) · 2^e`, and
//! a sign mask. Converting an MPFR value of at most `64L` bits to it, and a
//! value rounded to `p <= 64L` bits back, are exact. There are no per-number
//! headers or heap allocations, and the width is a compile-time constant.
//!
//! Sums of products go through an [`Acc`]: a two's-complement fixed-point
//! accumulator of `A = L + 2` limbs that follows the largest product exponent
//! seen so far. Each real product contributes its top `L + 2` limbs as a
//! short product (partial products below column `L - 2` are skipped, which
//! loses fewer than `L - 2 + 2^-60` units of its last limb), and the
//! accumulated sum is rounded to `p` bits once, to nearest-even.
//!
//! # Error bound
//!
//! Let the accumulator receive `T` real products `s_t x_t y_t` (`s_t = ±1`)
//! of exact stored operands, and let `Ê` be the largest `e(x_t) + e(y_t)`.
//! Its least significant bit weighs `ulp = 2^(Ê - 64(L+1))`. Each product
//! loses less than `L` ulps: below `L - 2` ulps from the skipped columns
//! (column `c < L - 2` holds `c + 1` partial products below `2^(128 + 64c)`,
//! and `Σ_{c < L-2} (c + 1) 2^(128 + 64c) < (L - 2 + 2^-60) 2^(64(L - 1))`,
//! which is `L - 2 + 2^-60` ulps when the product is aligned at `Ê`, and
//! fewer when it is shifted further down) and below one ulp from truncating
//! the aligned product at the accumulator's last bit. Following a larger
//! exponent shifts the accumulator down, losing below one ulp each time (the
//! ulp only grows, so every earlier loss is below the final ulp). Products
//! wholly below the last bit are skipped, losing below one ulp. Hence the
//! accumulated value `S'` satisfies
//!
//!   |S' - S| < (L + 1) T ulp,      S = Σ s_t x_t y_t exactly.
//!
//! The largest product has `|x_t y_t| >= 2^(Ê - 2)` (normalized operands), so
//! `|S' - S| < (L + 1) T 2^(2 - 64(L+1)) Σ |x_t y_t|`. Rounding to `p <= 64L`
//! bits adds at most `u |S'|`, `u = 2^-p`, and therefore
//!
//!   |round(S') - S| <= u |S| + (1 + u)(L + 1) T 2^(2 - 64(L+1)) Σ |x_t y_t|
//!                   <= u |S| + (1 + u)(L + 1) T 2^-62 u Σ |x_t y_t|.
//!
//! A complex sum keeps one accumulator per part. Its four real products per
//! complex term have `|ar br| + |ai bi| + |ar bi| + |ai br| = |a|₁ |b|₁`, so
//! the one-norm error is at most `(1 + (1 + u)(L + 1) T 2^-62) u Σ |a|₁ |b|₁`.
//! That is at most `2u Σ |a|₁ |b|₁` whenever `(L + 1) T <= 2^61`
//! ([`MAX_SUM_WORK`]), the bound a sequence of correctly rounded MPFR
//! operations would give for a single product and its sum. A sum that long
//! would need a term table of about `2^60` bytes; callers assert the limit.
//!
//! Exponents are plain `i64` sums. Callers keep operand exponents within
//! [`MAX_OPERAND_EXPONENT`] and the number of chained sums small enough that
//! no exponent can reach the zero sentinel or wrap.
//!
//! [`div_small`] returns the correctly rounded quotient by a positive integer
//! (the same value as MPFR's division by that integer to nearest).
use rug::Float as Mpfr;

/// The exponent stored for zero.
pub(crate) const ZERO: i64 = i64::MIN;

/// The largest `(L + 1) T` for which a sum of `T` real products keeps the
/// error bound of the module.
pub(crate) const MAX_SUM_WORK: u128 = 1 << 61;

/// The largest operand exponent magnitude a caller may pass: far beyond
/// the `2^±1,000,000` the recurrence certificate admits, and inside MPFR's
/// default range, so that the limit itself can be tested. Exponents of
/// products and of sums built from such operands stay far inside `i64` for
/// any chain of fewer than `2^20` sums, so none can wrap onto [`ZERO`]
/// even when MPFR's exponent range has been widened to its maximum.
pub(crate) const MAX_OPERAND_EXPONENT: i64 = 1 << 26;

/// A real number `±(m / 2^(64L)) · 2^e` with a normalized `L`-limb `m`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Real<const L: usize> {
    /// Significand limbs, least significant first. A nonzero value has the top
    /// bit of `m[L - 1]` set; zero has every limb clear.
    pub(crate) m: [u64; L],
    /// MPFR's exponent, or [`ZERO`].
    pub(crate) e: i64,
    /// All ones for a negative value, zero otherwise.
    pub(crate) neg: u64,
}

/// A complex number with independently normalized parts.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Complex<const L: usize> {
    pub(crate) re: Real<L>,
    pub(crate) im: Real<L>,
}

impl<const L: usize> Real<L> {
    pub(crate) const ZERO: Self = Self {
        m: [0; L],
        e: ZERO,
        neg: 0,
    };

    #[inline]
    pub(crate) fn is_zero(&self) -> bool {
        self.e == ZERO
    }

    /// The value of `x` exactly, or `None` when `x` is not finite or has more
    /// than `64L` significand bits. A zero of either sign becomes zero.
    pub(crate) fn from_mpfr(x: &Mpfr) -> Option<Self> {
        if x.is_zero() {
            return Some(Self::ZERO);
        }
        if !x.is_finite() {
            return None;
        }
        let raw = x.as_raw();
        // SAFETY: `raw` is an initialized, regular MPFR number owned by `x`,
        // with `ceil(prec / 64)` initialized limbs at `d`.
        unsafe {
            let limbs = ((*raw).prec as usize).div_ceil(64);
            if limbs > L {
                return None;
            }
            let d = (*raw).d.as_ptr();
            let mut m = [0u64; L];
            for i in 0..limbs {
                m[L - limbs + i] = *d.add(i);
            }
            Some(Self {
                m,
                e: (*raw).exp,
                neg: if (*raw).sign < 0 { !0 } else { 0 },
            })
        }
    }

    /// Whether [`Self::to_mpfr`] at `bits` is exact and inside MPFR's current
    /// exponent range.
    pub(crate) fn fits(&self, bits: u32) -> bool {
        if self.is_zero() {
            return true;
        }
        let limbs = (bits as usize).div_ceil(64);
        if bits == 0 || limbs > L || self.m[L - 1] >> 63 == 0 {
            return false;
        }
        let spare = 64 * limbs - bits as usize;
        self.m[..L - limbs].iter().all(|&w| w == 0)
            && self.m[L - limbs] & ((1u64 << spare) - 1) == 0
            && self.e >= i64::from(rug::float::exp_min())
            && self.e <= i64::from(rug::float::exp_max())
    }

    /// The same value as an MPFR number of precision `bits`. Exact when
    /// [`Self::fits`] holds, which callers must check first.
    pub(crate) fn to_mpfr(&self, bits: u32) -> Mpfr {
        debug_assert!(self.fits(bits));
        // A new number is positive zero.
        let mut x = Mpfr::new(bits);
        if self.is_zero() {
            return x;
        }
        // SAFETY: `x` owns `ceil(bits / 64) <= L` limbs. The copied significand
        // is normalized with its bits below `bits` clear, and the exponent is
        // inside the current range (checked by `fits`), so `x` becomes a
        // regular number.
        unsafe {
            let raw = x.as_raw_mut();
            let limbs = (bits as usize).div_ceil(64);
            let d = (*raw).d.as_ptr();
            for i in 0..limbs {
                *d.add(i) = self.m[L - limbs + i];
            }
            (*raw).exp = self.e;
            (*raw).sign = if self.neg != 0 { -1 } else { 1 };
        }
        x
    }
}

impl<const L: usize> Complex<L> {
    pub(crate) const ZERO: Self = Self {
        re: Real::ZERO,
        im: Real::ZERO,
    };

    pub(crate) fn from_mpfr(re: &Mpfr, im: &Mpfr) -> Option<Self> {
        Some(Self {
            re: Real::from_mpfr(re)?,
            im: Real::from_mpfr(im)?,
        })
    }

    pub(crate) fn fits(&self, bits: u32) -> bool {
        self.re.fits(bits) && self.im.fits(bits)
    }
}

/// Add the limb product `a · b` to the three-limb column sum `(c0, c1, c2)`.
#[inline(always)]
fn multiply_add(c: &mut (u64, u64, u64), a: u64, b: u64) {
    let t = u128::from(a) * u128::from(b);
    let (s, carry) = c.0.overflowing_add(t as u64);
    c.0 = s;
    // The high word of a limb product is at most 2^64 - 2.
    let (s, carry) = c.1.overflowing_add((t >> 64) as u64 + u64::from(carry));
    c.1 = s;
    c.2 += u64::from(carry);
}

/// Repeat `$body` with the constant `$i` set to each listed value.
macro_rules! unrolled {
    ($i:ident in [$($n:literal),*] $body:block) => {
        $({
            const $i: usize = $n;
            $body
        })*
    };
}

/// The top `L + 2` limbs of `a · b` from the partial products in columns
/// `L - 2` and above: `h[t]` is limb `t + L - 2` of that truncated product.
/// The skipped columns hold less than `(L - 2 + 2^-60) 2^(64(L-1))`.
///
/// The columns and their partial products are spelled out for every width up
/// to [`MAX_LIMBS`]; the conditions are constants once `L` is known, so each
/// width compiles to straight-line code. Loops with these bounds are not
/// unrolled by the compiler from seven limbs on and cost up to twice as much.
#[inline(always)]
fn mul_high<const L: usize, const A: usize>(a: &[u64; L], b: &[u64; L]) -> [u64; A] {
    const { assert!(L >= 2 && L <= MAX_LIMBS && A == L + 2) };
    let mut h = [0u64; A];
    let mut c = (0u64, 0u64, 0u64);
    unrolled!(T in [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16] {
        if T <= L {
            let column = T + L - 2;
            unrolled!(I in [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15] {
                if I < L && column >= I && column - I < L {
                    // The clamps are no-ops here and keep unused copies in bounds.
                    multiply_add(&mut c, a[I.min(L - 1)], b[(column - I).min(L - 1)]);
                }
            });
            h[T.min(A - 1)] = c.0;
            c = (c.1, c.2, 0);
        }
    });
    h[A - 1] = c.0;
    h
}

/// A two's-complement sum of real products at a floating scale. Limb `A - 2`
/// holds weights `[2^(scale - 64), 2^scale)`; limb `A - 1` is headroom.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Acc<const A: usize> {
    w: [u64; A],
    scale: i64,
}

impl<const A: usize> Default for Acc<A> {
    fn default() -> Self {
        Self {
            w: [0; A],
            scale: ZERO,
        }
    }
}

impl<const A: usize> Acc<A> {
    #[inline]
    pub(crate) fn clear(&mut self) {
        *self = Self::default();
    }

    /// Arithmetic shift right by `shift` bits (floor), for a larger scale.
    #[inline]
    fn rescale(&mut self, shift: u64) {
        let fill = if self.w[A - 1] >> 63 != 0 { !0u64 } else { 0 };
        let limbs = (shift / 64) as usize;
        let bits = (shift % 64) as u32;
        if limbs >= A {
            self.w = [fill; A];
            return;
        }
        let at = |w: &[u64; A], i: usize| if i < A { w[i] } else { fill };
        let old = self.w;
        for i in 0..A {
            let low = at(&old, i + limbs);
            self.w[i] = if bits == 0 {
                low
            } else {
                (low >> bits) | (at(&old, i + limbs + 1) << (64 - bits))
            };
        }
    }

    /// Add `x · y`, or subtract it when `negate`. Zero operands are skipped.
    #[inline(always)]
    pub(crate) fn add_product<const L: usize>(&mut self, x: &Real<L>, y: &Real<L>, negate: bool) {
        debug_assert!(A == L + 2);
        if x.is_zero() || y.is_zero() {
            return;
        }
        let Some(shift) = self.align(x.e + y.e) else {
            return;
        };
        let h: [u64; A] = mul_high::<L, A>(&x.m, &y.m);
        self.add_high(&h, shift, x.neg ^ y.neg ^ if negate { !0 } else { 0 });
    }

    /// Add `x`, or subtract it when `negate`: the same register update as
    /// [`Self::add_product`] with `y = 1` (significand `2^(64L - 1)`, exponent
    /// one), whose short product skips no partial product. It counts as one
    /// of the `T` products of the module's bound. A zero `x` is skipped.
    #[inline(always)]
    pub(crate) fn add_real<const L: usize>(&mut self, x: &Real<L>, negate: bool) {
        debug_assert!(A == L + 2);
        if x.is_zero() {
            return;
        }
        let Some(shift) = self.align(x.e + 1) else {
            return;
        };
        // The product `m · 2^(64L - 1)` is `m · 2^63` shifted up by `L - 1`
        // limbs, so its limb `t + L - 2` is limb `t - 1` of `m · 2^63`.
        let mut h = [0u64; A];
        h[1] = x.m[0] << 63;
        for i in 1..L {
            h[1 + i] = (x.m[i] << 63) | (x.m[i - 1] >> 1);
        }
        h[L + 1] = x.m[L - 1] >> 1;
        self.add_high(&h, shift, x.neg ^ if negate { !0 } else { 0 });
    }

    /// Follow a product exponent `e`: the right shift that aligns the product
    /// with the register, or `None` when it lies wholly below the last bit.
    #[inline(always)]
    fn align(&mut self, e: i64) -> Option<u64> {
        if self.scale == ZERO {
            self.scale = e;
        } else if e > self.scale {
            self.rescale((e - self.scale) as u64);
            self.scale = e;
        }
        let shift = (self.scale - e) as u64;
        (shift < 64 * (A as u64 - 1)).then_some(shift)
    }

    /// Add the short product `h` (limbs `L - 2` and up of the product),
    /// shifted right by `shift` bits, with `mask` all ones to subtract.
    #[inline(always)]
    fn add_high(&mut self, h: &[u64; A], shift: u64, mask: u64) {
        let q = (shift / 64) as usize;
        let r = (shift % 64) as u32;
        // The product limbs from `h[1 + q]` up, shifted right by `r` bits.
        let mut v = [0u64; A];
        if q == 0 {
            // The common case, with fixed indices.
            for i in 0..A - 1 {
                let high = if i + 2 < A { h[i + 2] } else { 0 };
                v[i] = ((u128::from(high) << 64 | u128::from(h[i + 1])) >> r) as u64;
            }
        } else {
            for i in 0..A {
                let low = if i + 1 + q < A { h[i + 1 + q] } else { 0 };
                let high = if i + 2 + q < A { h[i + 2 + q] } else { 0 };
                v[i] = ((u128::from(high) << 64 | u128::from(low)) >> r) as u64;
            }
        }
        let mut carry = mask & 1;
        for i in 0..A {
            let (s, c1) = self.w[i].overflowing_add(v[i] ^ mask);
            let (s, c2) = s.overflowing_add(carry);
            self.w[i] = s;
            carry = u64::from(c1 | c2);
        }
    }

    /// The exponent of the register's last bit, `scale - 64(A - 1)`: the
    /// `ulp` of the module's bound once the last product has been added, or
    /// `None` while no nonzero product has reached the register (its value
    /// is then an exact zero).
    #[inline]
    pub(crate) fn ulp_exponent(&self) -> Option<i64> {
        (self.scale != ZERO).then(|| self.scale - 64 * (A as i64 - 1))
    }

    /// The accumulated sum rounded to nearest-even at `bits` significand bits
    /// (`bits <= 64L`). An exact zero sum is positive zero.
    pub(crate) fn round<const L: usize>(&self, bits: u32) -> Real<L> {
        debug_assert!(A == L + 2 && bits as usize <= 64 * L && bits > 0);
        if self.scale == ZERO {
            return Real::ZERO;
        }
        let neg = if self.w[A - 1] >> 63 != 0 { !0u64 } else { 0 };
        let mut mag = self.w;
        if neg != 0 {
            let mut carry = 1u64;
            for w in &mut mag {
                let (s, c) = (!*w).overflowing_add(carry);
                *w = s;
                carry = u64::from(c);
            }
        }
        let Some(top) = (0..A).rev().find(|&i| mag[i] != 0) else {
            return Real::ZERO;
        };
        let length = 64 * top as u64 + 64 - u64::from(mag[top].leading_zeros());
        // Normalize: the top bit moves to bit 64A - 1.
        let up = 64 * A as u64 - length;
        let limbs = (up / 64) as usize;
        let bits_up = (up % 64) as u32;
        let mut n = [0u64; A];
        for i in (0..A).rev() {
            let low = if i >= limbs { mag[i - limbs] } else { 0 };
            n[i] = if bits_up == 0 {
                low
            } else {
                let lower = if i > limbs { mag[i - limbs - 1] } else { 0 };
                (low << bits_up) | (lower >> (64 - bits_up))
            };
        }
        let exponent = length as i64 + self.scale - 64 * (A as i64 - 1);
        round_window::<L>(&n, 2, bits, exponent, neg)
    }
}

/// Round the normalized `n`, whose top `L` limbs start at `n[low]`
/// (`low = n.len() - L`), to `bits` significand bits; `exponent` is the MPFR
/// exponent of `n` read as a fraction. Ties go to even.
#[inline]
fn round_window<const L: usize>(
    n: &[u64],
    low: usize,
    bits: u32,
    mut exponent: i64,
    neg: u64,
) -> Real<L> {
    debug_assert!(low + L == n.len());
    let mut m = [0u64; L];
    m.copy_from_slice(&n[low..]);
    let cut = 64 * L - bits as usize;
    // Rounding bit and sticky bits below the kept `bits`.
    let (round, sticky) = if cut == 0 {
        let below = &n[..low];
        let round = below.last().is_some_and(|w| w >> 63 != 0);
        let sticky = below
            .iter()
            .enumerate()
            .any(|(i, &w)| if i + 1 == low { w << 1 != 0 } else { w != 0 });
        (round, sticky)
    } else {
        let at = cut - 1;
        let round = (m[at / 64] >> (at % 64)) & 1 != 0;
        let mut sticky = n[..low].iter().any(|&w| w != 0);
        for (i, &w) in m.iter().enumerate().take(at / 64 + 1) {
            let mask = if i < at / 64 {
                !0u64
            } else {
                (1u64 << (at % 64)) - 1
            };
            sticky |= w & mask != 0;
        }
        (round, sticky)
    };
    // Clear the bits below the kept ones.
    for (i, w) in m.iter_mut().enumerate() {
        let start = 64 * i;
        if start + 64 <= cut {
            *w = 0;
        } else if start < cut {
            *w &= !((1u64 << (cut - start)) - 1);
        }
    }
    let odd = (m[cut / 64] >> (cut % 64)) & 1 != 0;
    if round && (sticky || odd) {
        let mut carry = 1u64 << (cut % 64);
        for w in m.iter_mut().skip(cut / 64) {
            let (s, c) = w.overflowing_add(carry);
            *w = s;
            carry = u64::from(c);
            if carry == 0 {
                break;
            }
        }
        if carry != 0 {
            m = [0; L];
            m[L - 1] = 1 << 63;
            exponent += 1;
        }
    }
    Real {
        m,
        e: exponent,
        neg,
    }
}

/// The widest supported significand, in limbs.
pub(crate) const MAX_LIMBS: usize = 16;

/// `x / d` correctly rounded to nearest-even at `bits` significand bits, for
/// a normalized `x` of at most `bits <= 64L` bits and a positive integer `d`.
pub(crate) fn div_small<const L: usize>(x: &Real<L>, d: u64, bits: u32) -> Real<L> {
    debug_assert!(d > 0 && L <= MAX_LIMBS);
    // By the precondition `x` already has at most `bits` bits, so its
    // quotient by one needs no rounding.
    if x.is_zero() || d == 1 {
        return *x;
    }
    let size = L + 3;
    // q = floor(m · 2^128 / d) in limbs 1..=L+2 (two fraction limbs below the
    // L integer limbs); limb 0 is room for the sticky remainder.
    let mut q = [0u64; MAX_LIMBS + 3];
    let mut remainder = 0;
    for i in (0..L).rev() {
        (q[3 + i], remainder) = divide_wide(remainder, x.m[i], d);
    }
    for i in (1..3).rev() {
        (q[i], remainder) = divide_wide(remainder, 0, d);
    }
    // m >= 2^(64L - 1) and 2 <= d < 2^64, so q >= m · 2^128 / d > m · 2^64
    // and q <= m · 2^127: it has 64L + 64 to 64L + 127 bits, at least 64
    // more than any kept significand, so its bits hold the rounding bit.
    let top = (0..size).rev().find(|&i| q[i] != 0).unwrap();
    let length = 64 * top as u64 + 64 - u64::from(q[top].leading_zeros());
    let up = 64 * size as u64 - length;
    let limbs = (up / 64) as usize;
    let bits_up = (up % 64) as u32;
    let mut n = [0u64; MAX_LIMBS + 3];
    for i in (0..size).rev() {
        let low = if i >= limbs { q[i - limbs] } else { 0 };
        n[i] = if bits_up == 0 {
            low
        } else {
            let lower = if i > limbs { q[i - limbs - 1] } else { 0 };
            (low << bits_up) | (lower >> (64 - bits_up))
        };
    }
    // In this array q has 64L + 128 to 64L + 191 bits, so `up` is 1 to 64 and
    // limb 0 ends up clear. It lies wholly below the rounding bit (the kept
    // significand starts at limb 3), so a nonzero remainder is a sticky bit.
    debug_assert!((1..=64).contains(&up) && n[0] == 0);
    n[0] |= u64::from(remainder != 0);
    // The quotient limbs sit one limb up: q · 2^(e - 64L - 192) <= x / d.
    let exponent = x.e - 64 * L as i64 - 192 + length as i64;
    round_window::<L>(&n[..size], 3, bits, exponent, x.neg)
}

/// The quotient and remainder of `high · 2^64 + low` by `d`, for `high < d`.
#[inline(always)]
fn divide_wide(high: u64, low: u64, d: u64) -> (u64, u64) {
    debug_assert!(high < d);
    #[cfg(target_arch = "x86_64")]
    {
        let (quotient, remainder): (u64, u64);
        // SAFETY: `high < d`, so the quotient fits in 64 bits and `div`
        // cannot fault; it only reads and writes the named registers.
        unsafe {
            core::arch::asm!(
                "div {d}",
                d = in(reg) d,
                inout("rax") low => quotient,
                inout("rdx") high => remainder,
                options(pure, nomem, nostack),
            );
        }
        (quotient, remainder)
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        let n = (u128::from(high) << 64) | u128::from(low);
        ((n / u128::from(d)) as u64, (n % u128::from(d)) as u64)
    }
}

/// One complex accumulator per part.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct ComplexAcc<const A: usize> {
    pub(crate) re: Acc<A>,
    pub(crate) im: Acc<A>,
}

impl<const A: usize> ComplexAcc<A> {
    #[inline]
    pub(crate) fn clear(&mut self) {
        self.re.clear();
        self.im.clear();
    }

    /// Add `a · b`, or subtract it when `negate`.
    #[inline(always)]
    pub(crate) fn mul_add<const L: usize>(&mut self, a: &Complex<L>, b: &Complex<L>, negate: bool) {
        self.re.add_product(&a.re, &b.re, negate);
        self.re.add_product(&a.im, &b.im, !negate);
        self.im.add_product(&a.re, &b.im, negate);
        self.im.add_product(&a.im, &b.re, negate);
    }

    pub(crate) fn round<const L: usize>(&self, bits: u32) -> Complex<L> {
        Complex {
            re: self.re.round(bits),
            im: self.im.round(bits),
        }
    }
}

#[cfg(test)]
#[path = "fixed_adversarial_tests.rs"]
mod adversarial;
