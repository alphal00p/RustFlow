//! Midpoint-radius balls over the fixed-width form of [`super::fixed`], for
//! the Taylor shifts of the recurrence certificate and the Horner
//! evaluations of the conditioning check.
//!
//! A [`Ball`] has a complex center in [`Complex<L>`] form and one radius per
//! part. It stands for every `z` with `|Re z - Re c| <= r_re` and
//! `|Im z - Im c| <= r_im`, the rectangular enclosure of a `ComplexBall`.
//! Centers are rounded to the working precision as in [`super::fixed`];
//! radii are [`Mag`] upper bounds that only ever round up.
//!
//! # Magnitudes
//!
//! A [`Mag`] is `m · 2^e` with an `f64` significand `m` in `[1, 2)` (or zero)
//! and an `i64` exponent, so it neither overflows nor underflows over the
//! exponents the certificate admits. Every operation takes nonnegative
//! operands. For those, the nearest double `fl(s)` of an exact sum or product
//! `s` lies in the binade of `s` or at its upper end, and `s - fl(s)` is at
//! most half the spacing of doubles in that binade, which is at most the
//! spacing above `fl(s)`. The next double up from `fl(s)` is therefore at
//! least `s`: each [`Mag::add`] and [`Mag::mul`] returns an upper bound.
//! Normalizing `m` into `[1, 2)` only moves its exponent and is exact. An
//! addend `2^d` or more times smaller is replaced by `2^-999` relative to the
//! larger one when `d > 1000`, which exceeds it.
//!
//! # The shift step
//!
//! One step of the triangular Taylor shift replaces `a` by `a + b c` for a
//! stored center `c` (held exactly). Let `x, y` be any values in the balls of
//! `a, b`, with `δ = y - b.c`. The real part of `(x + y c) - (a.c + b.c c)` is
//! `(x - a.c).re + δ.re c.re - δ.im c.im`, at most
//! `a.r_re + b.r_re |c.re| + b.r_im |c.im|` in magnitude; the imaginary part is
//! at most `a.r_im + b.r_re |c.im| + b.r_im |c.re|`. Each part of
//! `S = a.c + b.c c` is accumulated from `T = 3` real products (the stored
//! `a.c` part enters as a product with one, [`super::fixed::Acc::add_real`])
//! into a register whose value `S'` differs from `S` by less than
//! `(L + 1) · 3 · ulp`, `ulp = 2^(`[`super::fixed::Acc::ulp_exponent`]`)`.
//! Rounding `S'` to nearest at `p` bits gives `c'` with
//! `|c' - S'| <= u |c'|`, `u = 2^-p`: if `S'` lies in `[2^(k-1), 2^k)`, the
//! error is at most half its unit `2^(k-1-p)`, and `|c'| >= 2^(k-1)` since
//! rounding is monotone and `2^(k-1)` is representable. The new radius of
//! each part is the sum of these three contributions, each rounded up.
//!
//! # The Horner step
//!
//! [`horner`] replaces `s` by `s z + a` for balls `s`, `z`, `a`. For values
//! `s.c + δ`, `z.c + ε` and `x` in them, `(s.c + δ)(z.c + ε) + x` differs
//! from `s.c z.c + a.c` by `δ z.c + s.c ε + δ ε + (x - a.c)`. Its real part
//! is `δ.re z.re - δ.im z.im + s.re ε.re - s.im ε.im + δ.re ε.re - δ.im ε.im
//! + (x - a.c).re`, at most
//! `s.r_re (|z.re| + z.r_re) + s.r_im (|z.im| + z.r_im) + |s.re| z.r_re +
//! |s.im| z.r_im + a.r_re` in magnitude; its imaginary part, `δ.re z.im +
//! δ.im z.re + s.re ε.im + s.im ε.re + δ.re ε.im + δ.im ε.re + (x - a.c).im`,
//! at most `s.r_re (|z.im| + z.r_im) + s.r_im (|z.re| + z.r_re) +
//! |s.re| z.r_im + |s.im| z.r_re + a.r_im`. Each part of `s.c z.c + a.c` is
//! accumulated from `T = 3` real products, as in the shift step, and rounded
//! to nearest at `p` bits, adding `(L + 1) 3 ulp + u |c'|` to each radius.
//!
//! Every center a step multiplies or stores is kept within
//! [`MAX_OPERAND_EXPONENT`] (the exponent guard of the fixed kernel), and any
//! operand the fixed form cannot hold exactly declines the whole shift or
//! evaluation, so the caller falls back to MPFR balls.
use super::fixed::{Complex, ComplexAcc, MAX_OPERAND_EXPONENT, Real};
use rug::Float as Mpfr;
use rug::float::Round;
use rug::ops::SubAssignRound;
use symbolica::domains::float::{ComplexBall, Float, RealBall};

/// An upper bound `m · 2^e` on a nonnegative real number.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Mag {
    /// Zero, or a double in `[1, 2)`.
    m: f64,
    e: i64,
}

impl Mag {
    pub(crate) const ZERO: Self = Self { m: 0.0, e: 0 };

    #[inline]
    pub(crate) fn is_zero(self) -> bool {
        self.m == 0.0
    }

    /// Exactly `x · 2^e` for a positive normal double `x`.
    #[inline]
    fn normalized(x: f64, e: i64) -> Self {
        debug_assert!(x.is_normal() && x > 0.0);
        let bits = x.to_bits();
        let binade = ((bits >> 52) & 0x7ff) as i64 - 1023;
        Self {
            m: f64::from_bits((bits & ((1 << 52) - 1)) | (1023 << 52)),
            e: e + binade,
        }
    }

    /// Exactly `n` for `n <= 2^53`.
    #[inline]
    pub(crate) fn integer(n: u64) -> Self {
        debug_assert!(n <= 1 << 53);
        if n == 0 {
            Self::ZERO
        } else {
            Self::normalized(n as f64, 0)
        }
    }

    /// An upper bound on `self + other`.
    #[inline]
    pub(crate) fn add(self, other: Self) -> Self {
        if self.is_zero() {
            return other;
        }
        if other.is_zero() {
            return self;
        }
        let (high, low) = if self.e >= other.e {
            (self, other)
        } else {
            (other, self)
        };
        let gap = high.e - low.e;
        // `2^-gap` is a normal double here, so the scaling is exact; past it,
        // `low.m · 2^-gap < 2^-1000 < 2^-999`.
        let low = if gap <= 1000 {
            low.m * f64::from_bits(((1023 - gap) as u64) << 52)
        } else {
            f64::from_bits(24u64 << 52)
        };
        Self::normalized((high.m + low).next_up(), high.e)
    }

    /// An upper bound on `self · other`.
    ///
    /// The exponents add as plain `i64`, unchecked. Centers stay within
    /// [`MAX_OPERAND_EXPONENT`], but a radius read from an MPFR ball
    /// ([`Mag::of_mpfr`]) may carry any exponent of MPFR's range, and a
    /// Horner evaluation multiplies the running radius by `|z| + r` once per
    /// power. In MPFR's default range (`|e| < 2^30`) that takes about `2^33`
    /// powers to wrap; only a range widened towards `2^62` with a radius near
    /// its ends could wrap at a realistic degree, and nothing would catch it
    /// in a release build.
    #[inline]
    pub(crate) fn mul(self, other: Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::ZERO;
        }
        Self::normalized((self.m * other.m).next_up(), self.e + other.e)
    }

    /// Exactly `self · 2^k`.
    #[inline]
    pub(crate) fn scale(self, k: i64) -> Self {
        if self.is_zero() {
            self
        } else {
            Self {
                m: self.m,
                e: self.e + k,
            }
        }
    }

    /// An upper bound on `|x|` from its top 53 significand bits `t`:
    /// `|x| < (t + 1) 2^(e - 53)`.
    #[inline]
    pub(crate) fn of_real<const L: usize>(x: &Real<L>) -> Self {
        if x.is_zero() {
            return Self::ZERO;
        }
        Self::normalized(((x.m[L - 1] >> 11) + 1) as f64, x.e - 53)
    }

    /// An upper bound on `|x|`, or `None` when `x` is not finite.
    pub(crate) fn of_mpfr(x: &Mpfr) -> Option<Self> {
        if x.is_zero() {
            return Some(Self::ZERO);
        }
        if !x.is_finite() {
            return None;
        }
        let raw = x.as_raw();
        // SAFETY: `raw` is a regular MPFR number owned by `x`, with
        // `ceil(prec / 64)` initialized limbs at `d`, the last one normalized.
        let (top, e) = unsafe {
            let limbs = ((*raw).prec as usize).div_ceil(64);
            (*(*raw).d.as_ptr().add(limbs - 1), (*raw).exp)
        };
        Some(Self::normalized(((top >> 11) + 1) as f64, e - 53))
    }

    /// The value rounded up to `bits` significand bits, or `None` outside
    /// MPFR's current exponent range.
    pub(crate) fn to_mpfr(self, bits: u32) -> Option<Mpfr> {
        if self.is_zero() {
            return Some(Mpfr::new(bits));
        }
        // `m` has 53 bits; rounding it up may carry to 2.
        let (mut x, _) = Mpfr::with_val_round(bits, self.m, Round::Up);
        let exponent = i64::from(x.get_exp()?) + self.e;
        if exponent < i64::from(rug::float::exp_min())
            || exponent > i64::from(rug::float::exp_max())
        {
            return None;
        }
        // Exact: the result is inside the exponent range.
        x <<= i32::try_from(self.e).ok()?;
        Some(x)
    }
}

/// A rectangular complex ball with a fixed-width center.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Ball<const L: usize> {
    pub(crate) c: Complex<L>,
    /// The radii of the real and imaginary parts.
    pub(crate) r: [Mag; 2],
}

/// Whether the fixed kernel may multiply `x`.
#[inline]
fn guarded<const L: usize>(x: &Real<L>) -> bool {
    x.is_zero() || x.e.unsigned_abs() <= MAX_OPERAND_EXPONENT as u64
}

impl<const L: usize> Ball<L> {
    /// Whether the fixed kernel may multiply the center.
    #[inline]
    pub(crate) fn guarded(&self) -> bool {
        guarded(&self.c.re) && guarded(&self.c.im)
    }

    /// The enclosure of `z` with its center held exactly, or `None` when a
    /// center has more than `64L` bits, a value is not finite, or an exponent
    /// is outside the fixed kernel's guard.
    pub(crate) fn of_complex_ball(z: &ComplexBall) -> Option<Self> {
        let c = Complex::from_mpfr(z.re.center.as_raw(), z.im.center.as_raw())?;
        if !guarded(&c.re) || !guarded(&c.im) {
            return None;
        }
        Some(Self {
            c,
            r: [
                Mag::of_mpfr(z.re.radius.as_raw())?,
                Mag::of_mpfr(z.im.radius.as_raw())?,
            ],
        })
    }

    /// The same enclosure as a `ComplexBall` at `bits`, center and radius
    /// both at that precision, the radius rounded up. `None` when the center
    /// does not fit `bits` or a value leaves MPFR's exponent range.
    pub(crate) fn to_complex_ball(&self, bits: u32) -> Option<ComplexBall> {
        if !self.c.fits(bits) {
            return None;
        }
        let part = |x: &Real<L>, r: Mag| {
            Some(RealBall {
                center: Float::from_raw(x.to_mpfr(bits)),
                radius: Float::from_raw(r.to_mpfr(bits)?),
            })
        };
        Some(ComplexBall::new(
            part(&self.c.re, self.r[0])?,
            part(&self.c.im, self.r[1])?,
        ))
    }
}

/// The bound `(L + 1) T ulp` of [`super::fixed`] on the register error of
/// one part after `T` real products, zero for a register that received no
/// nonzero product (its value is then exact).
#[inline]
fn register_error<const L: usize>(ulp_exponent: Option<i64>, products: u64) -> Mag {
    ulp_exponent.map_or(Mag::ZERO, |e| {
        Mag::integer(products * (L as u64 + 1)).scale(e)
    })
}

/// Translate `a(x) = Σ a_k x^k` to `a(c + t)` in place, in the triangular
/// order of the ball shift (`a_j ← a_j + a_{j+1} c` for `j` from `degree - 1`
/// down to `first`, for each `first`), at `bits <= 64L` bits. Returns `None`
/// when a center leaves the exponent guard; `a` is then unspecified.
pub(crate) fn shift<const L: usize, const A: usize>(
    a: &mut [Ball<L>],
    c: &Complex<L>,
    bits: u32,
) -> Option<()> {
    debug_assert!(A == L + 2 && bits as usize <= 64 * L);
    if !guarded(&c.re) || !guarded(&c.im) {
        return None;
    }
    let [cr, ci] = [Mag::of_real(&c.re), Mag::of_real(&c.im)];
    let degree = a.len().saturating_sub(1);
    let mut acc = ComplexAcc::<A>::default();
    for first in 0..degree {
        for j in (first..degree).rev() {
            let (x, y) = (&a[j], &a[j + 1]);
            acc.clear();
            acc.re.add_real(&x.c.re, false);
            acc.im.add_real(&x.c.im, false);
            acc.mul_add(&y.c, c, false);
            let center: Complex<L> = acc.round(bits);
            if !guarded(&center.re) || !guarded(&center.im) {
                return None;
            }
            let [yr, yi] = y.r;
            let re = x.r[0]
                .add(yr.mul(cr))
                .add(yi.mul(ci))
                .add(register_error::<L>(acc.re.ulp_exponent(), 3))
                .add(Mag::of_real(&center.re).scale(-i64::from(bits)));
            let im = x.r[1]
                .add(yr.mul(ci))
                .add(yi.mul(cr))
                .add(register_error::<L>(acc.im.ulp_exponent(), 3))
                .add(Mag::of_real(&center.im).scale(-i64::from(bits)));
            a[j] = Ball {
                c: center,
                r: [re, im],
            };
        }
    }
    Some(())
}

/// `Σ a_k z^k` by Horner's rule over balls at `bits <= 64L` bits (see the
/// module), or `None` when `a` is empty or a center is or would be outside
/// the exponent guard.
pub(crate) fn horner<const L: usize, const A: usize>(
    a: &[Ball<L>],
    z: &Ball<L>,
    bits: u32,
) -> Option<Ball<L>> {
    debug_assert!(A == L + 2 && bits as usize <= 64 * L);
    let (last, rest) = a.split_last()?;
    if !z.guarded() || !last.guarded() {
        return None;
    }
    let [zr, zi] = [Mag::of_real(&z.c.re), Mag::of_real(&z.c.im)];
    let [er, ei] = z.r;
    // `|z.re| + z.r_re` and `|z.im| + z.r_im`.
    let [wr, wi] = [zr.add(er), zi.add(ei)];
    let mut s = *last;
    let mut acc = ComplexAcc::<A>::default();
    for x in rest.iter().rev() {
        if !x.guarded() {
            return None;
        }
        acc.clear();
        acc.re.add_real(&x.c.re, false);
        acc.im.add_real(&x.c.im, false);
        acc.mul_add(&s.c, &z.c, false);
        let center: Complex<L> = acc.round(bits);
        if !guarded(&center.re) || !guarded(&center.im) {
            return None;
        }
        let [sr, si] = [Mag::of_real(&s.c.re), Mag::of_real(&s.c.im)];
        let [dr, di] = s.r;
        let re = dr
            .mul(wr)
            .add(di.mul(wi))
            .add(sr.mul(er))
            .add(si.mul(ei))
            .add(x.r[0])
            .add(register_error::<L>(acc.re.ulp_exponent(), 3))
            .add(Mag::of_real(&center.re).scale(-i64::from(bits)));
        let im = dr
            .mul(wi)
            .add(di.mul(wr))
            .add(sr.mul(ei))
            .add(si.mul(er))
            .add(x.r[1])
            .add(register_error::<L>(acc.im.ulp_exponent(), 3))
            .add(Mag::of_real(&center.im).scale(-i64::from(bits)));
        s = Ball {
            c: center,
            r: [re, im],
        };
    }
    Some(s)
}

impl<const L: usize> Ball<L> {
    /// Upper bounds on the center's one-norm `|c|₁` and on the one-norm
    /// radius `r_re + r_im`: every value in the ball is within the latter of
    /// the center in the one-norm.
    #[inline]
    pub(crate) fn norms(&self) -> (Mag, Mag) {
        (
            Mag::of_real(&self.c.re).add(Mag::of_real(&self.c.im)),
            self.r[0].add(self.r[1]),
        )
    }

    /// The ball of `k x` for a stored `x` and a positive integer `k`: each
    /// part is one product in a register, rounded to nearest at all `64L`
    /// bits, so its radius is the register error of one product plus
    /// `2^-64L` of the rounded value.
    pub(crate) fn of_multiple<const A: usize>(x: &Complex<L>, k: u64) -> Self {
        debug_assert!(k > 0 && A == L + 2);
        let zeros = k.leading_zeros();
        let mut m = [0u64; L];
        m[L - 1] = k << zeros;
        // `(k 2^zeros / 2^64) 2^(64 - zeros) = k`.
        let k = Real::<L> {
            m,
            e: 64 - i64::from(zeros),
            neg: 0,
        };
        let mut acc = ComplexAcc::<A>::default();
        acc.re.add_product(&x.re, &k, false);
        acc.im.add_product(&x.im, &k, false);
        let bits = 64 * L as u32;
        let c: Complex<L> = acc.round(bits);
        let radius = |register: &super::fixed::Acc<A>, part: &Real<L>| {
            register_error::<L>(register.ulp_exponent(), 1)
                .add(Mag::of_real(part).scale(-i64::from(bits)))
        };
        Self {
            r: [radius(&acc.re, &c.re), radius(&acc.im, &c.im)],
            c,
        }
    }
}

/// A sum `Σ ± a_t b_t` of products of balls, with one fixed register per
/// part and one one-norm radius.
///
/// For values `a + δ` and `b + ε` in the balls, `(a + δ)(b + ε) - a b` is
/// `δ b + a ε + δ ε`, whose one-norm is at most `|δ|₁ |b|₁ + |a|₁ |ε|₁ +
/// |δ|₁ |ε|₁` because the one-norm of a complex product is at most the
/// product of the one-norms. The registers hold `S'` with
/// `|S'_part - S_part| < (L + 1) T ulp_part` for the exact sum `S` of the
/// center products, `T = 2` real products per part and complex product.
/// Rounding a part of `S'` to nearest at 64 bits changes it by at most
/// `2^-64` of the rounded value. Hence the one-norm of every sum of values in
/// the balls lies within [`Self::upper`] and [`Self::lower`].
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct BallSum<const A: usize> {
    acc: ComplexAcc<A>,
    radius: Mag,
    products: u64,
}

impl Default for Mag {
    fn default() -> Self {
        Self::ZERO
    }
}

impl<const A: usize> BallSum<A> {
    /// Add `a b`, or subtract it when `negate`, for balls given by their
    /// centers and their [`Ball::norms`].
    #[inline(always)]
    pub(crate) fn add<const L: usize>(
        &mut self,
        a: &Complex<L>,
        (a_norm, a_radius): (Mag, Mag),
        b: &Complex<L>,
        (b_norm, b_radius): (Mag, Mag),
        negate: bool,
    ) {
        self.acc.mul_add(a, b, negate);
        self.products += 1;
        if !a_radius.is_zero() {
            self.radius = self.radius.add(a_radius.mul(b_norm.add(b_radius)));
        }
        if !b_radius.is_zero() {
            self.radius = self.radius.add(a_norm.mul(b_radius));
        }
    }

    /// The register parts rounded at 64 bits, and the bound on everything
    /// else: the radius plus the register errors.
    fn parts<const L: usize>(&self) -> (Real<L>, Real<L>, Mag) {
        let error = self
            .radius
            .add(register_error::<L>(
                self.acc.re.ulp_exponent(),
                2 * self.products,
            ))
            .add(register_error::<L>(
                self.acc.im.ulp_exponent(),
                2 * self.products,
            ));
        (self.acc.re.round(64), self.acc.im.round(64), error)
    }

    /// An upper bound on `|z|₁` for every sum `z` of values in the balls:
    /// `|S|₁ <= (1 + 2^-64)(|re| + |im|) + register errors`, plus the radius.
    pub(crate) fn upper<const L: usize>(&self) -> Mag {
        let (re, im, error) = self.parts::<L>();
        // `1 + 2^-52` exceeds `1 + 2^-64`.
        let slack = Mag {
            m: 1.0f64.next_up(),
            e: 0,
        };
        Mag::of_real(&re)
            .add(Mag::of_real(&im))
            .mul(slack)
            .add(error)
    }

    /// A lower bound on `|z|₁` for every sum `z` of values in the balls,
    /// rounded down at `bits` (zero when the bound is not positive), or
    /// `None` outside MPFR's exponent range.
    pub(crate) fn lower<const L: usize>(&self, bits: u32) -> Option<Mpfr> {
        let (re, im, error) = self.parts::<L>();
        if !re.fits(64) || !im.fits(64) {
            return None;
        }
        let (re, im) = (re.to_mpfr(64).abs(), im.to_mpfr(64).abs());
        let mut sum = Mpfr::with_val_round(bits, &re + &im, Round::Down).0;
        // `(1 - 2^-64)(|re| + |im|)`, both steps rounded down.
        let part = Mpfr::with_val_round(bits, &sum >> 64u32, Round::Up).0;
        sum.sub_assign_round(&part, Round::Down);
        sum.sub_assign_round(&error.to_mpfr(bits)?, Round::Down);
        if sum.is_sign_negative() {
            sum = Mpfr::new(bits);
        }
        Some(sum)
    }
}

/// [`shift`] of `ComplexBall` coefficients about the stored point
/// `(re, im)`, returned at `bits`, or `None` when the fixed form does not
/// apply (a width outside 2 to 16 limbs, an operand wider than the working
/// limbs, or an exponent outside the guards). The caller then uses the MPFR
/// ball shift.
pub(crate) fn shift_balls(
    bits: u32,
    a: &[ComplexBall],
    re: &Mpfr,
    im: &Mpfr,
) -> Option<Vec<ComplexBall>> {
    fn width<const L: usize, const A: usize>(
        bits: u32,
        a: &[ComplexBall],
        re: &Mpfr,
        im: &Mpfr,
    ) -> Option<Vec<ComplexBall>> {
        let c = Complex::<L>::from_mpfr(re, im)?;
        let mut balls = a
            .iter()
            .map(Ball::of_complex_ball)
            .collect::<Option<Vec<_>>>()?;
        shift::<L, A>(&mut balls, &c, bits)?;
        balls.iter().map(|b| b.to_complex_ball(bits)).collect()
    }
    macro_rules! widths {
        ($($l:literal => $a:literal),*) => {
            match (bits as usize).div_ceil(64) {
                $($l => width::<$l, $a>(bits, a, re, im),)*
                _ => None,
            }
        };
    }
    widths!(2 => 4, 3 => 5, 4 => 6, 5 => 7, 6 => 8, 7 => 9, 8 => 10, 9 => 11, 10 => 12,
        11 => 13, 12 => 14, 13 => 15, 14 => 16, 15 => 17, 16 => 18)
}

#[cfg(test)]
#[path = "fixed_ball_tests.rs"]
mod tests;
