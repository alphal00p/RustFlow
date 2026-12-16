//! Whole-disk defect bounds for the stored output of the native Taylor recurrence.
//!
//! Let P be that polynomial, Q the stored pre-division derivative, and N the
//! Taylor order. Write the exact translated row as D P' - sum A_j P_j, and
//! denote the rounded normalized row by d, a_j, with d_0 = 1. The stored
//! denominator divisor is λ. Below degree N the defect is the truncation of
//!
//!   λ(d Q - sum a_j P_j) + λ d(P' - Q)
//!       + (D - λ d)P' - sum (A_j - λ a_j)P_j.
//!
//! The first two terms use the rounding bounds of the actual recurrence.
//! Outward translation encloses the exact source discrepancies in the last
//! two terms. The weighted coefficient one-norm makes these bounds
//! submultiplicative and bounds the modulus throughout the disk. At and above
//! degree N, directly convolve the full exact source with the suffix of P
//! and its exact derivative. The complete source is needed there even when
//! the recurrence truncated the normalized rows.

use super::TaylorRecurrence;
use super::source::{
    self, BallPolynomial, DenominatorEnclosure, ExactPolynomialRow, Gaussian, ball, complex_upper,
    dyadic_ball, exact_ball, polynomials,
};
use crate::{CancellationToken, ComplexFloat as C, Precision, Result};
use std::sync::Arc;
use symbolica::domains::float::{
    ComplexBall, FloatField,
    RoundingDirection::{Down, Up},
};
use symbolica::poly::univariate::UnivariatePolynomial;
use symbolica::prelude::*;

const MAJORANT_BITS: u32 = 96;
pub(super) const MAX_BITS: u32 = 4096;
const MAX_ORDER: usize = 512;
pub(super) const MAX_SOURCE_LEN: usize = 128;
const MAX_OPERAND_EXP: i32 = 1_000_000;
const MAX_COORDINATE_EXP: i32 = 32_768;
const REQUIRED_EXP_RANGE: i32 = 1 << 27;
const MAX_WORD_WORK: usize = 4_000_000;
/// The most bytes a certificate may hold while it is built ([`Pricing`]),
/// whatever the memory budget: a sanity cap. Within it the storage is
/// governed: a transport's admission includes the certificate of its
/// charts (`CompiledSystem::transport_workspace_bytes`, from
/// [`certificate_bytes`]), so the fit's budget decides when it runs, never
/// whether a chart is certified (admission never changes what is computed).
/// A chart builds a certificate above [`UNGOVERNED_CERTIFICATE_BYTES`] only
/// within such an admission ([`storage_limits::admitted`]).
pub(super) const MAX_CERTIFICATE_BYTES: usize = 512 * 1024 * 1024;
/// The certificates priced up to this were admitted, ungoverned, before
/// the storage of a certificate was part of its transport's admission;
/// their exact source conversions stay cached on the thread across
/// transports ([`exact_balls`]). Larger ones are released when their
/// transport ends ([`release_governed_balls`]). A transport that no
/// admission covers (the spectral arm's before it was admitted, the FT,
/// differential-expansion and physical transports, the Python interface)
/// keeps this limit, as before E6.1 raised the cap.
const UNGOVERNED_CERTIFICATE_BYTES: usize = 64 * 1024 * 1024;
/// The most source coefficients of one row (denominator, its factors and
/// entries): a tail sum receives at most one product per source coefficient
/// of its row, and the exponent ranges ([`exponent_range_is_safe`]) and the
/// fixed-width tail sums (`recurrence_fixed`) are derived for fewer than
/// 2^17 products. D0247's 148-master boundary system has at most 4,133.
const MAX_ROW_COEFFICIENTS: usize = 1 << 16;

fn constant(value: i64) -> Float {
    Float::with_val(MAJORANT_BITS, value)
}

fn add(a: &Float, b: &Float) -> Float {
    a.add_round(b, MAJORANT_BITS, Up)
}

fn mul(a: &Float, b: &Float) -> Float {
    a.mul_round(b, MAJORANT_BITS, Up)
}

fn norm(value: &C) -> Float {
    add(&value.re.norm(), &value.im.norm())
}

fn polynomial_norm(coefficients: &[Float], radius: &Float) -> Float {
    coefficients
        .iter()
        .rev()
        .fold(constant(0), |sum, a| add(&mul(&sum, radius), a))
}

/// `log2 |x|`: minus infinity for zero, plus infinity when not finite (a
/// prediction that then fails).
fn log2_magnitude(x: &Float) -> f64 {
    let raw = x.as_raw();
    if raw.is_zero() {
        return f64::NEG_INFINITY;
    }
    if !raw.is_finite() {
        return f64::INFINITY;
    }
    let (mantissa, exponent) = raw.to_f64_exp();
    mantissa.abs().log2() + f64::from(exponent)
}

/// `log2 (2^a + 2^b)`.
fn log2_add(a: f64, b: f64) -> f64 {
    let (high, low) = if a >= b { (a, b) } else { (b, a) };
    if low == f64::NEG_INFINITY || high == f64::INFINITY {
        return high;
    }
    high + (low - high).exp2().ln_1p() / std::f64::consts::LN_2
}

/// A nonnegative magnitude `m 2^e`, `m` in `[1/2, 1)`, or zero (`m = 0`).
type Scaled = (f64, i64);

fn scaled(x: &Float) -> Scaled {
    let raw = x.as_raw();
    if raw.is_zero() {
        return (0.0, 0);
    }
    if !raw.is_finite() {
        return (f64::INFINITY, 0);
    }
    let (mantissa, exponent) = raw.to_f64_exp();
    (mantissa.abs(), i64::from(exponent))
}

/// `log2 Σ_{k >= from} a_k 2^(k x)`, minus infinity for an empty sum, by
/// Horner's rule on `s 2^e` with `s >= 1/2`, brought below `2^64` after each
/// added term, so that every alignment is an exact power of two and the
/// terms dropped below `2^-700` of the sum only move a prediction.
fn log2_series(a: &[Scaled], x: f64, from: usize) -> f64 {
    const LIMIT: f64 = 18_446_744_073_709_551_616.0; // 2^64
    const DROP: i64 = 1000;
    let pow2 = |d: i64| f64::from_bits(((d + 1023) as u64) << 52);
    let whole = x.floor();
    let (factor, shift) = ((x - whole).exp2(), whole as i64);
    let (mut s, mut e) = (0.0f64, 0i64);
    for &(m, k) in a.iter().skip(from).rev() {
        if s != 0.0 {
            s *= factor;
            e += shift;
        }
        if m == 0.0 {
            continue;
        }
        if s == 0.0 {
            (s, e) = (m, k);
            continue;
        }
        let d = k - e;
        if d > 0 {
            s = if d > DROP { m } else { m + s * pow2(-d) };
            e = k;
        } else if d >= -DROP {
            s += m * pow2(d);
        }
        if s >= LIMIT {
            s /= LIMIT;
            e += 64;
        }
    }
    if s == 0.0 {
        f64::NEG_INFINITY
    } else {
        s.log2() + e as f64 + from as f64 * x
    }
}

/// A complex value `(re + i im) 2^e` with `max(|re|, |im|)` in `[1/2, 1)`,
/// or zero (both parts zero), for the prediction's value estimate.
#[derive(Clone, Copy, Debug, PartialEq)]
struct ScaledComplex {
    re: f64,
    im: f64,
    e: i64,
}

impl ScaledComplex {
    const ZERO: Self = Self {
        re: 0.0,
        im: 0.0,
        e: 0,
    };
    /// Parts more than `2^DROP` below the larger one are dropped.
    const DROP: i64 = 1000;

    /// `2^d`, or zero below `2^-DROP` (`d` at most 1023).
    fn pow2(d: i64) -> f64 {
        debug_assert!(d <= 1023);
        if d < -Self::DROP {
            0.0
        } else {
            f64::from_bits(((d + 1023) as u64) << 52)
        }
    }

    /// `(re + i im) 2^e` brought to the form; `re` and `im` finite and at
    /// most `2^1000` apart in magnitude after their exact alignment.
    fn normalized(re: f64, im: f64, e: i64) -> Self {
        let m = re.abs().max(im.abs());
        // A subnormal remainder of a cancellation is dropped like any part
        // more than `2^DROP` below the terms it came from.
        if m < f64::MIN_POSITIVE {
            return Self::ZERO;
        }
        // `m = f 2^k` with `f` in `[1/2, 1)`. Products and sums of the form
        // stay below 4, so `2^-k` is a normal double and the scaling exact.
        let k = ((m.to_bits() >> 52) & 0x7ff) as i64 - 1022;
        let s = f64::from_bits(((1023 - k) as u64) << 52);
        Self {
            re: re * s,
            im: im * s,
            e: e + k,
        }
    }

    /// The value nearest `z` in the form, or `None` when it is not finite.
    fn of(z: &C) -> Option<Self> {
        let part = |x: &Float| {
            let raw = x.as_raw();
            if raw.is_zero() {
                Some(None)
            } else if raw.is_finite() {
                let (m, e) = raw.to_f64_exp();
                Some(Some((m, i64::from(e))))
            } else {
                None
            }
        };
        match (part(&z.re)?, part(&z.im)?) {
            (None, None) => Some(Self::ZERO),
            (Some((m, e)), None) => Some(Self::normalized(m, 0.0, e)),
            (None, Some((m, e))) => Some(Self::normalized(0.0, m, e)),
            (Some((a, ea)), Some((b, eb))) => {
                let e = ea.max(eb);
                Some(Self::normalized(
                    a * Self::pow2(ea - e),
                    b * Self::pow2(eb - e),
                    e,
                ))
            }
        }
    }

    fn is_zero(self) -> bool {
        self.re == 0.0 && self.im == 0.0
    }

    fn mul(self, other: Self) -> Self {
        Self::normalized(
            self.re * other.re - self.im * other.im,
            self.re * other.im + self.im * other.re,
            self.e + other.e,
        )
    }

    fn add(self, other: Self) -> Self {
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
        let s = Self::pow2(low.e - high.e);
        Self::normalized(high.re + low.re * s, high.im + low.im * s, high.e)
    }

    /// `log2 max(|re|, |im|)`, minus infinity for zero.
    fn log2(self) -> f64 {
        if self.is_zero() {
            f64::NEG_INFINITY
        } else {
            self.re.abs().max(self.im.abs()).log2() + self.e as f64
        }
    }
}

/// `Σ_k a_k 2^(k x)` by Horner's rule in [`ScaledComplex`]: within
/// `γ Σ_k |a_k| 2^(k x)` of the exact sum of the stored terms, `γ` the
/// usual `4 (n + 1) 2^-53` for `n + 1` terms (each step one complex product
/// by a real and one sum, both renormalized exactly).
fn scaled_series(a: &[ScaledComplex], x: f64) -> ScaledComplex {
    let whole = x.floor();
    let (factor, shift) = ((x - whole).exp2(), whole as i64);
    let mut s = ScaledComplex::ZERO;
    for &term in a.iter().rev() {
        if !s.is_zero() {
            s = ScaledComplex::normalized(s.re * factor, s.im * factor, s.e + shift);
        }
        s = s.add(term);
    }
    s
}

fn bounded(value: &C, exponent: i32) -> bool {
    [&value.re, &value.im].into_iter().all(|x| {
        x.is_finite()
            && x.as_raw().prec_64() <= u64::from(MAX_BITS)
            && source::stored_exponent(x).is_none_or(|e| e.unsigned_abs() <= exponent as u64)
    })
}

fn ball_is_finite(value: &ComplexBall) -> bool {
    [&value.re, &value.im].into_iter().all(|x| {
        x.center.is_finite()
            && x.radius.is_finite()
            && (!x.radius.is_sign_negative() || x.radius.is_zero())
            && x.lower_bound().is_finite()
            && x.upper_bound().is_finite()
    })
}

fn exponent_range_is_safe() -> bool {
    // Write D = MAX_SOURCE_LEN - 1 = 127 for the largest source degree,
    // N <= MAX_ORDER = 512 for the order, and recall that admitted operands
    // have |e| <= 1,000,000 and the center and step |e| <= 32,768, so the
    // center and the one-norm radius r lie in (2^-32,769, 2^32,769).
    //
    // A scalar recurrence operand (including a mixed-precision seed) is
    // < 2^1,000,000 in magnitude and a multiple of 2^(-1,000,000 - 4096).
    // Products and all sums of rounded products preserve the product lattice.
    // Their magnitudes grow by at most twice the term count, including the
    // internal complex addition. The exact integer divisor is at most 512.
    // The fixed-width generator (`numeric::fixed`) declines operands with
    // exponents beyond 2^26 and returns only values MPFR holds exactly, or
    // leaves the chart to this arithmetic.
    //
    // Translation needs a wider range. A source rational lies within
    // 2^±4096. A translated coefficient Σ_j binom(j, k) a_j c^(j-k) has at
    // most D + 1 terms, binomials below 2^D and at most D center factors, so
    // its modulus stays below 2^(4096 + 2·127 + 7 + 32,768·127) < 2^4,166,000.
    // Allowing two full mantissas (2·4096 bits) per translation level for
    // directed endpoint arithmetic and ball packing keeps every nonzero
    // translated endpoint above 2^-(4096 + 32,769·127 + 8192·127)
    // > 2^-5,207,000. The tail multiplies one translated coefficient by one
    // solution operand and an integer weight at most 512, and sums fewer than
    // 2^17 such products (one per source coefficient of its row at most, and
    // `admitted` bounds those by `MAX_ROW_COEFFICIENTS` = 2^16), staying
    // within 2^±6,300,000.
    //
    // For disk evaluation, at most N + 1 <= 513 powers of r below 2^32,769
    // multiply a coefficient below 2^6,300,000: the polynomial norms stay
    // below 2^(6,300,000 + 32,769·513 + 10) < 2^23,120,000, and a product of
    // two of them (an entry norm with a solution norm, or the tail with
    // r^N) below 2^(5,207,000 + 4,162,000 + 1,000,000 + 16,811,000 + 20)
    // < 2^27,200,000; at the other end r^513 stays above 2^-16,811,000. A
    // denominator enclosure multiplies at most 128 factor bounds (degrees
    // summing to at most 127) and the final division takes one positive
    // lower bound. Every such step is directed: an upper bound that left the
    // range would be infinite and is refused by the finiteness checks, and a
    // lower bound that underflowed would be zero and is refused as not
    // positive, so the range only decides how often the certificate applies,
    // never what it proves. Requiring 2^27 (far inside MPFR's default range
    // of about 2^30) leaves the bounds above a margin of over 100,000,000.
    rug::float::exp_min() <= -REQUIRED_EXP_RANGE && rug::float::exp_max() >= REQUIRED_EXP_RANGE
}

/// Building and bounding the placeholder residual `P'` of a masked
/// diagnostic row cannot fail for this step and these stored coefficients.
///
/// Each stored coefficient is below 2^1,000,000 in modulus, so `k P_k` for
/// k <= 512 has binary exponent at most 1,000,010 and is exact in the native
/// convolution. With the one-norm radius below 2^32,769 and at most 513
/// powers, the upward Horner disk bound, its unit-denominator quotient and
/// the final radius product stay below 2^(1,000,010 + 32,769·514 + 10)
/// < 2^17,850,000, and with the radius above 2^-32,769 every nonzero term
/// stays above 2^-(1,004,096 + 32,769·513) > 2^-17,815,000, inside the
/// required 2^134,217,728 range. The residual, its packing and its bound are
/// therefore finite, and the unit denominator bound is one.
pub(super) fn placeholder_rows_succeed(step: &C, coefficients: &[Vec<C>]) -> bool {
    exponent_range_is_safe()
        && bounded(step, MAX_COORDINATE_EXP)
        && (1..=MAX_ORDER + 1).contains(&coefficients.len())
        && coefficients
            .iter()
            .flatten()
            .all(|a| bounded(a, MAX_OPERAND_EXP))
}

/// Significant bits of the numerators and denominators of the parts of
/// `a`, or `None` when one exceeds [`MAX_BITS`].
fn rational_bits(a: &Gaussian) -> Option<u64> {
    let mut total = 0;
    for part in [&a.re, &a.im] {
        for bits in [
            part.numerator_ref().significant_bits(),
            part.denominator_ref().significant_bits(),
        ] {
            if bits > u64::from(MAX_BITS) {
                return None;
            }
            total += bits;
        }
    }
    Some(total)
}

fn source_length(a: &[Gaussian]) -> Option<usize> {
    if a.is_empty() || a.len() > MAX_SOURCE_LEN {
        return None;
    }
    a.iter().all(|value| rational_bits(value).is_some()).then_some(a.len())
}

/// What a certificate of these rows costs: its storage while it is built,
/// its ball operations, and the ball products of the complete residual
/// convolution that it replaces.
#[derive(Debug, Default, Clone, PartialEq)]
struct Pricing {
    /// Masters, order, nonzero entries and exact source coefficients.
    masters: usize,
    order: usize,
    entries: usize,
    coefficients: usize,
    /// Rounded normalized coefficients of the recurrence rows.
    rounded: usize,
    /// The most exact source coefficients of one row.
    max_row_coefficients: usize,
    /// The longest denominator or entry polynomial, the widest numerator or
    /// denominator of a source rational, and the largest factor degree and
    /// total multiplicity of one row.
    max_source_len: usize,
    max_rational_bits: u64,
    max_factor_degree: usize,
    max_multiplicities: usize,
    /// Ball operations of the certificate: coefficient scans and retained
    /// magnitudes, the triangular Taylor shifts and the tail convolutions.
    work: usize,
    /// Ball products of the complete residual `D P' - Σ A_j P_j`, which the
    /// chart builds instead when the certificate is refused: every source
    /// coefficient times every Taylor coefficient of its column, after the
    /// same shifts and scans.
    fallback: usize,
    /// Upper bound on the bytes the construction holds at once.
    bytes: usize,
}

impl Pricing {
    /// Price rows with the shapes that [`admitted`] requires (non-empty
    /// source polynomials). Saturating: a huge system prices above every
    /// limit instead of wrapping.
    fn new(p: Precision, exact: &[ExactPolynomialRow], generated: &TaylorRecurrence) -> Self {
        Self::of(
            p,
            exact,
            generated.derivative.len(),
            generated.rows.iter().map(|row| {
                let polynomials = &row.polynomials;
                polynomials.denominator.len()
                    + polynomials.entries.iter().map(|(_, a)| a.len()).sum::<usize>()
            }),
        )
    }

    /// [`Self::new`] from the order and the number of rounded normalized
    /// coefficients of each row, which are all it reads of the recurrence.
    fn of(
        p: Precision,
        exact: &[ExactPolynomialRow],
        order: usize,
        rounded: impl IntoIterator<Item = usize>,
    ) -> Self {
        let n = exact.len();
        let mut price = Self {
            masters: n,
            order,
            work: n.saturating_mul(2 * order + 1),
            fallback: n.saturating_mul(2 * order + 1),
            ..Self::default()
        };
        let mut rational_bytes = 0usize;
        let mut gaussians = |a: &[Gaussian], price: &mut Self| {
            for value in a {
                let bits = rational_bits(value).unwrap_or(u64::MAX);
                price.max_rational_bits = price.max_rational_bits.max(bits);
                rational_bytes = rational_bytes.saturating_add(
                    usize::try_from(bits.div_ceil(8)).unwrap_or(usize::MAX),
                );
            }
            price.coefficients = price.coefficients.saturating_add(a.len());
        };
        for (row, rounded) in exact.iter().zip(rounded) {
            price.entries += row.entries.len();
            let before = price.coefficients;
            let (mut degree, mut multiplicities) = (0usize, 0usize);
            for (factor, multiplicity) in &row.denominator_factors {
                gaussians(factor, &mut price);
                let length = factor.len();
                degree = degree.saturating_add(length.saturating_sub(1).saturating_mul(*multiplicity));
                multiplicities = multiplicities.saturating_add(*multiplicity);
                price.work = price
                    .work
                    .saturating_add(length.saturating_mul(length).saturating_add(*multiplicity));
                price.fallback = price.fallback.saturating_add(length.saturating_mul(length));
            }
            price.max_factor_degree = price.max_factor_degree.max(degree);
            price.max_multiplicities = price.max_multiplicities.max(multiplicities);
            price.rounded = price.rounded.saturating_add(rounded);
            for a in std::iter::once(&row.denominator).chain(row.entries.iter().map(|(_, a)| a)) {
                gaussians(a, &mut price);
                let length = a.len();
                price.max_source_len = price.max_source_len.max(length);
                // The shift and the tail convolution; the discrepancies
                // are charged with the rounded coefficients below.
                price.work = price.work.saturating_add(
                    length
                        .saturating_mul(length)
                        .saturating_add(length.saturating_mul(length.min(order + 1))),
                );
                // The shift and the residual convolution.
                price.fallback = price.fallback.saturating_add(
                    length
                        .saturating_mul(length)
                        .saturating_add(length.saturating_mul(order + 1)),
                );
            }
            price.max_row_coefficients =
                price.max_row_coefficients.max(price.coefficients - before);
        }
        price.work = price.work.saturating_add(price.rounded);
        // One full working-precision ball: four MPFR numbers, each a header
        // and its limbs plus allocator slack, and the complex wrapper (640
        // bytes at 890 bits are charged 768).
        let ball_bytes = 4 * (p.bits.div_ceil(8) as usize + 64) + 64;
        // One magnitude at `MAJORANT_BITS`, likewise.
        let majorant_bytes = MAJORANT_BITS.div_ceil(64) as usize * 8 + 64;
        // A retained exact Gaussian rational: four integers with headers,
        // plus the limbs counted in `rational_bytes`.
        let gaussian_bytes = 4 * 64;
        let s = price.coefficients;
        let m = price.max_source_len;
        let nm = n.saturating_mul(m);
        // Balls alive at once: the cached exact conversions (kept on the
        // thread for the next chart) and their translations (the fixed path
        // translates every row before the rows are read; the enclosures
        // keep the denominators), one row's shifts in flight (fixed-width or
        // MPFR), the stored suffix of P and its derivative weights for every
        // master, and one row's tail and derivative suffix.
        let balls = s
            .saturating_mul(2)
            .saturating_add(price.max_row_coefficients)
            .saturating_add(nm.saturating_add(m).saturating_mul(2));
        // Magnitudes: the solution and derivative norms, the normalized
        // (rounded) and discrepancy (at most the longer of the exact and
        // rounded polynomial) norms of every term, and two tail bounds per
        // power of every row.
        let majorants = n
            .saturating_mul(2 * order + 1)
            .saturating_add(price.rounded.saturating_mul(2))
            .saturating_add(s)
            .saturating_add(nm.saturating_mul(2));
        price.bytes = balls
            .saturating_mul(ball_bytes)
            .saturating_add(majorants.saturating_mul(majorant_bytes))
            .saturating_add(s.saturating_mul(gaussian_bytes))
            .saturating_add(rational_bytes);
        price
    }

    /// Whether the certificate fits [`MAX_CERTIFICATE_BYTES`] while it is
    /// built, no row has more than [`MAX_ROW_COEFFICIENTS`] source
    /// coefficients, and it costs no more word operations than the larger
    /// of [`MAX_WORD_WORK`] and the residual convolution it replaces.
    ///
    /// The storage was capped at 64 MiB, outside every memory budget, which
    /// refused every chart of the 148- and 142-master boundary systems of
    /// D0247 and D0471 (priced 240.8 and 148.5 MB at order 240 and 1,016
    /// bits; work and shapes within the limits), so each built the complete
    /// residual chart: 24 to 46 s against a 1.1 to 2.6 s certificate. Their
    /// transports now include the certificate in their admission.
    ///
    /// The second test keeps the certificate from costing more than its
    /// fallback. A source polynomial of length `L <= N + 1` costs the
    /// certificate `L^2 + L min(L, N + 1)` operations and the residual
    /// `L^2 + L (N + 1)`; `work` also counts rounded (discrepancy) terms and
    /// factor multiplicities that `fallback` leaves out, so systems with
    /// `L <= N + 1` above the fixed floor can still be refused by a small
    /// margin, while the test mainly refuses systems whose sources are longer
    /// than their order. The earlier
    /// limit charged these operations against the storage cap instead
    /// (`min(4,000,000 / limbs, 64 MiB / ball bytes)`, 87,381 at 890 bits)
    /// and refused the two four-loop boundary systems that dominate the
    /// five-loop D1725 fit. Measured on their captured transports (order
    /// 240, `certificate_against_residual_on_captured_transports`):
    ///
    /// | masters | work    | convolution | priced  | peak RSS | certificate | residual chart |
    /// |---------|---------|-------------|---------|----------|-------------|----------------|
    /// | 34      | 106,948 | 1,095,501   | 12.1 MB | 7.5 MB   | 0.06 s      | 0.76 s         |
    /// | 62      | 788,496 | 5,727,766   | 52.5 MB | 31.4 MB  | 0.37 s      | 9.6 s          |
    ///
    /// (peak RSS of a cold construction, exact-ball cache included).
    fn within_limits(&self, p: Precision) -> std::result::Result<(), &'static str> {
        let limbs = p.bits.div_ceil(64) as usize;
        #[cfg(test)]
        if force_admission::FORCE.with(std::cell::Cell::get) {
            return Ok(());
        }
        if self.bytes > storage_limits::cap() {
            return Err("storage");
        }
        if self.max_row_coefficients > MAX_ROW_COEFFICIENTS {
            return Err("row_coefficients");
        }
        let words = self.work.saturating_mul(limbs);
        if words > MAX_WORD_WORK.max(self.fallback.saturating_mul(limbs)) {
            return Err("work");
        }
        Ok(())
    }

    fn trace(&self, p: Precision, reason: &str) -> serde_json::Value {
        serde_json::json!({
            "reason": reason,
            "bits": p.bits,
            "masters": self.masters,
            "order": self.order,
            "nnz": self.entries,
            "coefficients": self.coefficients,
            "rounded": self.rounded,
            "max_row_coefficients": self.max_row_coefficients,
            "max_source_len": self.max_source_len,
            "max_rational_bits": self.max_rational_bits,
            "max_factor_degree": self.max_factor_degree,
            "max_multiplicities": self.max_multiplicities,
            "work": self.work,
            "fallback": self.fallback,
            "bytes": self.bytes,
        })
    }
}

/// The storage limits of a certificate: [`MAX_CERTIFICATE_BYTES`] and
/// [`UNGOVERNED_CERTIFICATE_BYTES`], which tests may replace on their thread
/// (the offline comparison builds the residual charts under the former
/// 64 MiB cap; the cache tests govern small certificates).
pub(super) mod storage_limits {
    #[cfg(test)]
    thread_local! {
        pub(crate) static CAP: std::cell::Cell<Option<usize>> = const { std::cell::Cell::new(None) };
        pub(crate) static UNGOVERNED: std::cell::Cell<Option<usize>> =
            const { std::cell::Cell::new(None) };
    }

    pub(super) fn cap() -> usize {
        #[cfg(test)]
        if let Some(cap) = CAP.with(std::cell::Cell::get) {
            return cap;
        }
        super::MAX_CERTIFICATE_BYTES
    }

    /// What a certificate built on this thread may hold: up to [`cap`]
    /// within the transport admission that priced it
    /// ([`crate::governor::admitted_transport_bytes`], which holds
    /// `CompiledSystem::transport_workspace_bytes`), and the ungoverned
    /// limit where no admission covers it (a transport outside a fit, or
    /// one whose caller admits none). An admission of a transport always
    /// holds the same estimate, so neither the budget nor how long it waited
    /// changes which of its charts are certified.
    pub(super) fn admitted() -> usize {
        crate::governor::admitted_transport_bytes()
            .min(cap())
            .max(ungoverned())
    }

    pub(super) fn ungoverned() -> usize {
        #[cfg(test)]
        if let Some(limit) = UNGOVERNED.with(std::cell::Cell::get) {
            return limit;
        }
        super::UNGOVERNED_CERTIFICATE_BYTES
    }
}

/// Benchmarks build certificates above the limits to measure them.
#[cfg(test)]
pub(super) mod force_admission {
    thread_local! {
        pub(crate) static FORCE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    }
    pub(crate) fn with<T>(f: impl FnOnce() -> T) -> T {
        FORCE.with(|force| force.set(true));
        let value = f();
        FORCE.with(|force| force.set(false));
        value
    }
}

/// What [`admitted`] learned about the rows that the construction needs.
struct Admission {
    /// The longest source denominator or entry polynomial: only the last
    /// `max_source_len` stored powers of P reach the tail at powers `N` and
    /// above.
    max_source_len: usize,
    /// Whether its storage is above [`UNGOVERNED_CERTIFICATE_BYTES`]: its
    /// transport's admission holds it, and its exact conversions are
    /// released with the transport.
    governed: bool,
}

fn admitted(
    p: Precision,
    exact: &[ExactPolynomialRow],
    center: &C,
    generated: &TaylorRecurrence,
    cancellation: &CancellationToken,
) -> Result<std::result::Result<Admission, &'static str>> {
    let n = exact.len();
    let order = generated.derivative.len();
    if !(32..=MAX_BITS).contains(&p.bits)
        || !(1..=MAX_ORDER).contains(&order)
        || !exponent_range_is_safe()
        || !bounded(center, MAX_COORDINATE_EXP)
        || generated.coefficients.len() != order + 1
        || generated.rows.len() != n
        || n == 0
    {
        return Ok(Err("shape"));
    }

    // Check the shapes of the source rows, which bound every translation and
    // tail, then price the storage and work by the actual topology and limb
    // width before scanning the Taylor coefficients or allocating proof
    // storage (see [`Pricing`]). Suffixes and source rows coexist with the
    // recurrence only while constructing the proof; the proof is released
    // before fallback.
    for (exact, rounded) in exact.iter().zip(&generated.rows) {
        cancellation.check()?;
        let rounded_polynomials = &rounded.polynomials;
        if !bounded(&rounded.divisor, MAX_OPERAND_EXP)
            || rounded_polynomials.entries.len() != exact.entries.len()
            || exact.denominator_factors.len() > MAX_SOURCE_LEN
            || exact
                .entries
                .iter()
                .zip(&rounded_polynomials.entries)
                .any(|((j, _), (k, _))| j != k || *j >= n)
        {
            return Ok(Err("row_shape"));
        }
        let mut factor_degree = 0usize;
        let mut multiplicities = 0usize;
        for (factor, multiplicity) in &exact.denominator_factors {
            let Some(length) = source_length(factor) else {
                return Ok(Err("factor_source_length"));
            };
            if !(1..=MAX_SOURCE_LEN).contains(multiplicity) {
                return Ok(Err("factor_multiplicity"));
            }
            factor_degree += (length - 1) * multiplicity;
            multiplicities += multiplicity;
        }
        if factor_degree >= MAX_SOURCE_LEN || multiplicities > MAX_SOURCE_LEN {
            return Ok(Err("factor_degree_or_multiplicities"));
        }

        for (exact, rounded) in
            std::iter::once((&exact.denominator, &rounded_polynomials.denominator)).chain(
                exact
                    .entries
                    .iter()
                    .zip(&rounded_polynomials.entries)
                    .map(|((_, a), (_, b))| (a, b)),
            )
        {
            if source_length(exact).is_none() {
                return Ok(Err("source_length"));
            }
            if rounded.is_empty()
                || rounded.len() > MAX_SOURCE_LEN
                || !rounded.iter().all(|a| bounded(a, MAX_OPERAND_EXP))
            {
                return Ok(Err("rounded_shape"));
            }
        }
    }
    let price = Pricing::new(p, exact, generated);
    if let Err(reason) = price.within_limits(p) {
        return Ok(Err(reason));
    }
    // Above the ungoverned size only within the transport's admission.
    if price.bytes > storage_limits::admitted() {
        return Ok(Err("ungoverned"));
    }
    if source::validate_inputs(p, exact, center, &generated.coefficients, 1).is_err() {
        return Ok(Err("validate_inputs"));
    }
    for power in generated.coefficients.iter().chain(&generated.derivative) {
        cancellation.check()?;
        if power.len() != n || !power.iter().all(|a| bounded(a, MAX_OPERAND_EXP)) {
            return Ok(Err("power_bounds"));
        }
    }
    Ok(Ok(Admission {
        max_source_len: price.max_source_len,
        governed: price.bytes > storage_limits::ungoverned(),
    }))
}

/// The bytes the certificate of a chart of the rows `exact` at `order` and
/// precision `p` holds while it is built ([`Pricing`]) where
/// [`Pricing::within_limits`] admits it, otherwise zero: the chart then
/// builds the complete residual instead, which the transport's Taylor
/// workspace covers. `rounded` gives the number of rounded normalized
/// coefficients of each row at `order`, the only part of a chart's
/// recurrence the price reads, and the same at every center: so every chart
/// of a transport at `order` prices exactly this.
pub(super) fn certificate_bytes(
    p: Precision,
    exact: &[ExactPolynomialRow],
    order: usize,
    rounded: impl IntoIterator<Item = usize>,
) -> usize {
    let price = Pricing::of(p, exact, order, rounded);
    if price.within_limits(p).is_ok() { price.bytes } else { 0 }
}

/// The sizes that [`admitted`] prices, for the transport trace of a
/// rejection.
fn admission_profile(
    p: Precision,
    exact: &[ExactPolynomialRow],
    generated: &TaylorRecurrence,
    reason: &str,
) -> serde_json::Value {
    Pricing::new(p, exact, generated).trace(p, reason)
}

struct Term {
    normalized: Vec<Float>,
    discrepancy: Vec<Float>,
}

impl Term {
    fn new(
        p: Precision,
        exact: &BallPolynomial,
        rounded: &[C],
        divisor: &ComplexBall,
        kernel: &mut source::scratch::BallKernel,
    ) -> Option<Self> {
        let zero = dyadic_ball(p, &p.zero());
        let coefficients = exact.coefficients();
        let length = coefficients.len().max(rounded.len());
        let mut discrepancy = Vec::with_capacity(length);
        for i in 0..length {
            let a = coefficients.get(i).unwrap_or(&zero);
            let point = rounded.get(i).map(|x| dyadic_ball(p, x));
            // The same product and directed difference, in reused registers.
            let mut difference = a.clone();
            if !point
                .as_ref()
                .is_some_and(|point| kernel.accumulate(&mut difference, divisor, point, true))
            {
                let scaled = point.map_or_else(
                    || zero.clone(),
                    |point| polynomials::multiply_coefficient(divisor, &point),
                );
                difference =
                    ComplexBall::new(ball::sub(&a.re, &scaled.re), ball::sub(&a.im, &scaled.im));
            }
            if !ball_is_finite(&difference) {
                return None;
            }
            discrepancy.push(add(&complex_upper(&difference, p), &constant(0)));
        }
        Some(Self {
            normalized: rounded.iter().map(norm).collect(),
            discrepancy,
        })
    }
}

struct Row {
    scale: Float,
    gamma: Float,
    denominator: Term,
    enclosure: DenominatorEnclosure,
    entries: Vec<(usize, Term)>,
    tail: Vec<Float>,
    width_guard: Option<WidthGuard>,
}

struct WidthGuard {
    gamma: Float,
    tail_lower: Vec<Float>,
    denominator_upper: Float,
}

pub(super) enum GuardDecision {
    Reject {
        bounds: Vec<Float>,
        diagnostic_rows: Vec<usize>,
        budgets: Vec<Float>,
        witness: usize,
    },
    Accept(Vec<Float>),
    Inconclusive,
}

pub(super) struct Certificate {
    order: usize,
    /// The longest source denominator or entry polynomial of the rows.
    max_source_len: usize,
    guard_ranged: bool,
    division_roundoff: Float,
    rows: Vec<Row>,
    solution_norms: Vec<Vec<Float>>,
    derivative_norms: Vec<Vec<Float>>,
}

fn accumulate_tail(
    tail: &mut [ComplexBall],
    order: usize,
    source: &BallPolynomial,
    solution: &[ComplexBall],
    start: usize,
    subtract: bool,
    kernel: &mut source::scratch::BallKernel,
) {
    for (i, a) in source.coefficients().iter().enumerate() {
        if a.is_exact_zero() {
            continue;
        }
        let first = start.max(order.saturating_sub(i));
        for (j, b) in (first..).zip(solution.iter().skip(first - start)) {
            if b.is_exact_zero() {
                continue;
            }
            let slot = &mut tail[i + j - order];
            // The same product and directed sum, in reused registers.
            if kernel.accumulate(slot, a, b, subtract) {
                continue;
            }
            let product = polynomials::multiply_coefficient(a, b);
            *slot = if subtract {
                ComplexBall::new(
                    ball::sub(&slot.re, &product.re),
                    ball::sub(&slot.im, &product.im),
                )
            } else {
                ball::add_complex(slot, &product)
            };
        }
    }
}

/// The fraction `2^PREDICTION_MARGIN_LOG2` of its budget that
/// [`Certificate::predicted_radius`] aims the high-order tail of a first
/// step's defect at. The certificate bounds a chart's defect, and the
/// truncation error a chart leaves in the transported values follows the
/// tail it is accepted at; endpoint matching after the transport cancels
/// divergent combinations of those values far below the check tolerance.
/// With the whole bound aimed at a quarter of the budget, the D187
/// production fit took 30 auxiliary-mass retries instead of 16. Each factor
/// `2^-16` shortens a step by `2^(-16/N)` at order `N`: on 11 heavy D186 and
/// D187 replays (order 189, 415 bits) the tail aimed at `2^-8`, `2^-16`,
/// `2^-32` and `2^-48` takes 288, 292, 303 and 316 charts, none rejected,
/// and ends 36.5, 38.7, 43.4 and 47.9 digits accurate at worst against a
/// replay aimed at `2^-150`.
pub(super) const PREDICTION_MARGIN_LOG2: f64 = -32.0;

/// The fraction of its budget that the prediction aims the low-order part of
/// the bound at: the stored recurrence's discrepancy and rounding, which
/// shrink only linearly with the step and leave the transported values at
/// the working precision whatever the step. Aiming them at
/// `2^PREDICTION_MARGIN_LOG2` too would ask for a step below the rounding
/// floor whenever the tolerance is less than `2^32` units of the working
/// precision away (guards below about 18 digits), and collapse the steps.
///
/// Known limit: within about 15 bits of the rounding floor (guards of 7
/// digits and below under the default tolerance rule) this part lies between
/// a quarter and the whole of the budget. The unshortened proposal then
/// passes its checks and the prediction still shortens it, by less than four
/// times since the part is linear in the step (measured up to 3.3 times the
/// charts; `prediction_tests`). Aiming it at the whole budget removes that,
/// and accepts charts at the budget: two of 59 ill-conditioned transports
/// measured at guard 12 then lost 1.5 digits and fell below the 20 requested.
pub(super) const ROUNDING_MARGIN_LOG2: f64 = -2.0;

/// The prediction never proposes less than `2^-PREDICTION_FLOOR_BITS` of the
/// tail and pole proposals: below that it leaves them unchanged. With the
/// transport's [`LOCAL_TRIALS`](crate::ode) halvings counted from the
/// unshortened proposal, a chart that cannot meet its tolerance then ends
/// with the same accuracy error as without a prediction, at a smallest trial
/// within a factor two below the unpredicted one, never at a step that
/// rounds back to its center.
pub(super) const PREDICTION_FLOOR_BITS: u32 = 31;

#[cfg(test)]
thread_local! {
    /// Benchmarks and tests compare the fixed-width shifts and tails with
    /// the MPFR balls by forcing the latter.
    pub(crate) static FORCE_BALL_CERTIFICATE: std::cell::Cell<bool> =
        const { std::cell::Cell::new(false) };
    /// Benchmarks compare step predictions at other tail aims (log2 of the
    /// budget fraction); `None` keeps `PREDICTION_MARGIN_LOG2`.
    pub(crate) static PREDICTION_MARGIN: std::cell::Cell<Option<f64>> =
        const { std::cell::Cell::new(None) };
}

#[cfg(feature = "native")]
#[path = "recurrence_fixed.rs"]
mod fixed;

#[cfg(test)]
#[path = "recurrence_admission_tests.rs"]
mod admission_tests;

/// The rows of the certificate from [`fixed::rows`], or `None` where the
/// fixed form does not apply.
fn fixed_rows(
    p: Precision,
    exact: &[ExactPolynomialRow],
    balls: &[BallRow],
    center: &C,
    generated: &TaylorRecurrence,
    max_source_len: usize,
    lower: bool,
    cancellation: &CancellationToken,
) -> Result<Option<Vec<fixed::FixedRow>>> {
    #[cfg(test)]
    if FORCE_BALL_CERTIFICATE.with(|force| force.get()) {
        return Ok(None);
    }
    let order = generated.derivative.len();
    fixed::rows(
        p,
        exact,
        balls,
        center,
        &generated.coefficients,
        order,
        max_source_len,
        lower,
        cancellation,
    )
}

/// The Taylor shift of `a` about the stored point `center` in fixed-width
/// midpoint-radius arithmetic ([`crate::numeric::fixed_ball`]), or `None`
/// where it does not apply; the caller then shifts the MPFR balls. Both
/// enclose the exact translation of every point of the input balls, with
/// centers and radii at the working precision, so everything downstream
/// (exponent guards, discrepancies, tails and denominator bounds) reads them
/// the same way. A constant is left to the ball path, which returns it as is.
fn fixed_shift(p: Precision, a: &[ComplexBall], center: &C) -> Option<Vec<ComplexBall>> {
    #[cfg(test)]
    if FORCE_BALL_CERTIFICATE.with(|force| force.get()) {
        return None;
    }
    #[cfg(feature = "native")]
    if a.len() > 1 {
        return crate::numeric::fixed_ball::shift_balls(
            p.bits,
            a,
            center.re.as_raw(),
            center.im.as_raw(),
        );
    }
    let _ = (p, a, center);
    None
}

/// Directed balls of one exact source row at the working precision.
struct BallRow {
    denominator: Vec<ComplexBall>,
    factors: Vec<Vec<ComplexBall>>,
    entries: Vec<Vec<ComplexBall>>,
}

/// The exact-to-ball conversions of the most recent source on this thread.
///
/// `exact_ball` is a pure function of the rational, the precision and the
/// MPFR exponent range. A transport certifies every chart against the same
/// rows, so the conversions are reused after an exact comparison of the
/// complete rational source, never by identity or shape alone. A hit returns
/// the same balls as a fresh conversion; it does not raise the MPFR sticky
/// status flags (such as inexact) that the conversion would, which RustFlow
/// never reads. One entry is retained per thread (about 0.68 MB for the
/// 933-bit D186 holdout source) until a different source replaces it, or,
/// once a certificate priced above [`UNGOVERNED_CERTIFICATE_BYTES`] has
/// read it, until the transport ends ([`release_governed_balls`]): that
/// transport's admission held it (priced at about 115 MB for D0247's 148
/// masters at 1,016 bits).
struct BallCache {
    bits: u32,
    range: (i32, i32),
    exact: Vec<ExactPolynomialRow>,
    rows: Vec<BallRow>,
    governed: std::cell::Cell<bool>,
}

thread_local! {
    static EXACT_BALLS: std::cell::RefCell<Option<std::rc::Rc<BallCache>>> =
        const { std::cell::RefCell::new(None) };
}

fn same_source(a: &[ExactPolynomialRow], b: &[ExactPolynomialRow]) -> bool {
    a.len() == b.len()
        && a.iter().zip(b).all(|(a, b)| {
            a.denominator == b.denominator
                && a.denominator_factors == b.denominator_factors
                && a.entries == b.entries
        })
}

fn exact_balls(p: Precision, exact: &[ExactPolynomialRow], governed: bool) -> std::rc::Rc<BallCache> {
    let range = (rug::float::exp_min(), rug::float::exp_max());
    if let Some(cache) = EXACT_BALLS.with(|cache| {
        cache
            .borrow()
            .as_ref()
            .filter(|cache| {
                cache.bits == p.bits && cache.range == range && same_source(&cache.exact, exact)
            })
            .cloned()
    }) {
        cache.governed.set(cache.governed.get() || governed);
        return cache;
    }
    // The entry this one replaces is not read again: release it first.
    EXACT_BALLS.with(|slot| slot.borrow_mut().take());
    let balls = |a: &[Gaussian]| a.iter().map(|x| exact_ball(x, p)).collect::<Vec<_>>();
    let cache = std::rc::Rc::new(BallCache {
        bits: p.bits,
        range,
        exact: exact.to_vec(),
        rows: exact
            .iter()
            .map(|row| BallRow {
                denominator: balls(&row.denominator),
                factors: row.denominator_factors.iter().map(|(a, _)| balls(a)).collect(),
                entries: row.entries.iter().map(|(_, a)| balls(a)).collect(),
            })
            .collect(),
        governed: std::cell::Cell::new(governed),
    });
    EXACT_BALLS.with(|slot| *slot.borrow_mut() = Some(cache.clone()));
    cache
}

/// Release the exact conversions cached on this thread if a certificate
/// priced above [`UNGOVERNED_CERTIFICATE_BYTES`] read them: called when a
/// transport ends, whose admission held them
/// (`CompiledSystem::transport_workspace_bytes`). Smaller entries stay for
/// the next transport of the same source, as before.
pub(super) fn release_governed_balls() {
    EXACT_BALLS.with(|slot| {
        let mut slot = slot.borrow_mut();
        if slot.as_ref().is_some_and(|cache| cache.governed.get()) {
            *slot = None;
        }
    });
}

/// Whether this thread holds cached conversions, and whether a governed
/// certificate read them; read by the tests.
#[cfg(test)]
pub(super) fn cached_balls() -> Option<bool> {
    EXACT_BALLS.with(|slot| slot.borrow().as_ref().map(|cache| cache.governed.get()))
}

/// `None`, recording in the transport trace why an admitted certificate was
/// not built.
fn declined<T>(reason: &'static str) -> Option<T> {
    super::transport_trace::record("certificate_declined", || serde_json::json!({ "reason": reason }));
    None
}

impl Certificate {
    /// This constructor accepts only the private result of the Taylor solve.
    /// The rounded derivative is the witness for P, including canceled terms.
    pub(super) fn new(
        p: Precision,
        exact: &[ExactPolynomialRow],
        center: &C,
        generated: &TaylorRecurrence,
        cancellation: &CancellationToken,
    ) -> Result<Option<Self>> {
        let admission = match admitted(p, exact, center, generated, cancellation)? {
            Ok(admission) => admission,
            Err(reason) => {
                super::transport_trace::record("certificate_rejected", || {
                    admission_profile(p, exact, generated, reason)
                });
                return Ok(None);
            }
        };
        let max_source_len = admission.max_source_len;
        let order = generated.derivative.len();
        let n = exact.len();
        let u = Float::from_raw(rug::Float::with_val(MAJORANT_BITS, 1) >> p.bits);
        let division_roundoff = mul(&constant(2), &u);
        let zero = dyadic_ball(p, &p.zero());
        // A genuinely complex stored coefficient or center forces the same
        // native shift even in a diagnostic chart with some source rows masked.
        let complex_lane = !center.im.is_zero()
            || generated.coefficients.iter().flatten().any(|a| !a.im.is_zero());
        let mut guard_ranged = complex_lane;
        let point = center;
        let center = dyadic_ball(p, center);
        let ring = FloatField::from_rep(zero.clone());
        let variable = Arc::new(PolyVariable::Temporary(0));
        let balls = exact_balls(p, exact, admission.governed);
        // Translate a source polynomial, or take its translation from the
        // fixed path, and check the result.
        let mut shift = |a: &[ComplexBall], translated: Option<Vec<ComplexBall>>| {
            let shifted = match translated.or_else(|| fixed_shift(p, a, point)) {
                Some(shifted) => {
                    UnivariatePolynomial::from_coefficients(&ring, shifted, variable.clone())
                }
                None => polynomials::shift_complex_source(
                    UnivariatePolynomial::from_coefficients(&ring, a.to_vec(), variable.clone()),
                    &center,
                    &variable,
                ),
            };
            if guard_ranged {
                guard_ranged = shifted.coefficients().iter().all(|z| {
                    [&z.re, &z.im].into_iter().all(|part| {
                        [&part.lower_bound(), &part.upper_bound()].into_iter().all(|x| {
                            source::stored_exponent(x)
                                .is_none_or(|e| e.unsigned_abs() <= MAX_OPERAND_EXP as u64)
                        })
                    })
                });
            }
            shifted
                .coefficients()
                .iter()
                .all(ball_is_finite)
                .then_some(shifted)
        };

        // A source coefficient of power `i < max_source_len` meets the
        // stored powers `j >= N - i` in the tail.
        let y_start = order.saturating_sub(max_source_len - 1);
        let q_start = y_start;
        // The translated rows and their tails in fixed-width arithmetic,
        // where it applies; otherwise MPFR balls below.
        let mut fixed = fixed_rows(
            p,
            exact,
            &balls.rows,
            point,
            generated,
            max_source_len,
            complex_lane,
            cancellation,
        )?;
        super::transport_trace::note("fixed_rows", || f64::from(u8::from(fixed.is_some())));
        let suffix = |i| {
            generated.coefficients[y_start..]
                .iter()
                .map(|power| dyadic_ball(p, &power[i]))
                .collect::<Vec<_>>()
        };
        // Only the suffix can contribute at powers N or higher. The
        // derivative here comes from P itself, since the stored Q is rounded.
        let suffixes = if fixed.is_none() {
            (0..n).map(suffix).collect::<Vec<_>>()
        } else {
            Vec::new()
        };
        let mut kernel = source::scratch::BallKernel::new(p.bits);
        let mut rows = Vec::with_capacity(n);
        for (i, ((exact, rounded), source)) in
            exact.iter().zip(&generated.rows).zip(&balls.rows).enumerate()
        {
            cancellation.check()?;
            let mut fixed_row = fixed.as_mut().map(|rows| std::mem::take(&mut rows[i]));
            let Some(expanded) = shift(
                &source.denominator,
                fixed_row.as_mut().map(|row| std::mem::take(&mut row.expanded)),
            ) else {
                return Ok(declined("denominator_shift"));
            };
            let mut fixed_factors = fixed_row.as_mut().map(|row| std::mem::take(&mut row.factors).into_iter());
            let Some(factors) = exact
                .denominator_factors
                .iter()
                .zip(&source.factors)
                .map(|((_, k), a)| {
                    Some((shift(a, fixed_factors.as_mut().and_then(Iterator::next))?, *k))
                })
                .collect::<Option<Vec<_>>>()
            else {
                return Ok(declined("factor_shift"));
            };
            let rounded_row = &rounded.polynomials;
            let divisor = dyadic_ball(p, &rounded.divisor);
            let mut normalized_denominator = rounded_row.denominator.clone();
            normalized_denominator[0] = p.i(1);
            let Some(denominator) =
                Term::new(p, &expanded, &normalized_denominator, &divisor, &mut kernel)
            else {
                return Ok(declined("denominator_term"));
            };
            let mut tail = Vec::new();
            if fixed_row.is_none() {
                tail = vec![zero.clone(); expanded.coefficients().len()];
                let derivative_suffix = suffixes[i]
                    .iter()
                    .skip(1)
                    .enumerate()
                    .map(|(k, value)| {
                        let weight = dyadic_ball(p, &p.i((q_start + k + 1) as i64));
                        polynomials::multiply_coefficient(value, &weight)
                    })
                    .collect::<Vec<_>>();
                accumulate_tail(
                    &mut tail,
                    order,
                    &expanded,
                    &derivative_suffix,
                    q_start,
                    false,
                    &mut kernel,
                );
            }

            // Each scalar monomial contribution sees a product rounding, at
            // most one complex component combination and at most M summation
            // roundings. For (M+2)u <= 1/2, (1+u)^(M+2)-1 <= 2(M+2)u.
            // The fixed-width generator (`numeric::fixed`) rounds each sum
            // once instead: its error is at most 2u times the same sum of
            // magnitudes, inside this charge for every M.
            let mut operations = normalized_denominator.len() - 1;
            let mut entries = Vec::with_capacity(exact.entries.len());
            let mut tail_len = expanded.coefficients().len();
            let mut convolution_depth = 2 * tail_len + 4;
            let mut fixed_entries = fixed_row.as_mut().map(|row| std::mem::take(&mut row.entries).into_iter());
            for (((j, _), polynomial), (_, numeric)) in
                exact.entries.iter().zip(&source.entries).zip(&rounded_row.entries)
            {
                cancellation.check()?;
                let Some(polynomial) =
                    shift(polynomial, fixed_entries.as_mut().and_then(Iterator::next))
                else {
                    return Ok(declined("entry_shift"));
                };
                let Some(term) = Term::new(p, &polynomial, numeric, &divisor, &mut kernel) else {
                    return Ok(declined("entry_term"));
                };
                operations += numeric.len();
                let source_len = polynomial.coefficients().len();
                tail_len = tail_len.max(source_len);
                convolution_depth += 2 * source_len + 1;
                if fixed_row.is_none() {
                    if tail.len() < source_len {
                        tail.resize(source_len, zero.clone());
                    }
                    accumulate_tail(
                        &mut tail,
                        order,
                        &polynomial,
                        &suffixes[*j],
                        y_start,
                        true,
                        &mut kernel,
                    );
                }
                entries.push((*j, term));
            }
            let gamma = mul(&constant(2 * (operations as i64 + 2)), &u);
            if gamma > constant(1) || !tail.iter().all(ball_is_finite) {
                return Ok(declined("gamma_or_tail"));
            }
            // One-norm bounds on the tail coefficients: from the fixed sums,
            // whose powers cover every translated polynomial, or from the
            // ball tail.
            let (tail_upper, tail_lower) = match fixed_row {
                Some(mut row) => {
                    row.tail_upper.truncate(tail_len);
                    row.tail_lower.truncate(tail_len);
                    (row.tail_upper, row.tail_lower)
                }
                None => (
                    tail[..tail_len].iter().map(|a| complex_upper(a, p)).collect(),
                    if complex_lane {
                        tail[..tail_len].iter().map(|part| {
                            let abs_lower = |value: &symbolica::domains::float::RealBall| {
                                let lower = value.lower_bound();
                                let upper = value.upper_bound();
                                if lower > constant(0) { lower }
                                else if upper < constant(0) { -upper }
                                else { constant(0) }
                            };
                            abs_lower(&part.re).add_round(&abs_lower(&part.im), MAJORANT_BITS, Down)
                        }).collect()
                    } else {
                        Vec::new()
                    },
                ),
            };
            rows.push(Row {
                scale: norm(&rounded.divisor),
                gamma,
                denominator,
                width_guard: complex_lane.then(|| WidthGuard {
                    gamma: mul(&constant(2 * convolution_depth as i64), &division_roundoff),
                    tail_lower,
                    denominator_upper: complex_upper(&expanded.get_constant(), p),
                }),
                enclosure: DenominatorEnclosure { expanded, factors },
                entries,
                tail: tail_upper,
            });
        }
        cancellation.check()?;
        let magnitudes = |coefficients: &[Vec<C>]| {
            (0..n)
                .map(|i| coefficients.iter().map(|power| norm(&power[i])).collect())
                .collect()
        };
        Ok(Some(Self {
            order,
            max_source_len,
            guard_ranged,
            division_roundoff,
            rows,
            solution_norms: magnitudes(&generated.coefficients),
            derivative_norms: magnitudes(&generated.derivative),
        }))
    }

    fn bounds(&self, p: Precision, step: &C) -> Option<Vec<Float>> {
        if !bounded(step, MAX_COORDINATE_EXP) || !exponent_range_is_safe() {
            return None;
        }
        let radius = step.re.norm().add_round(&step.im.norm(), p.bits, Up);
        let y = self
            .solution_norms
            .iter()
            .map(|a| polynomial_norm(a, &radius))
            .collect::<Vec<_>>();
        let q = self
            .derivative_norms
            .iter()
            .map(|a| polynomial_norm(a, &radius))
            .collect::<Vec<_>>();
        let tail_scale = (0..self.order).fold(constant(1), |a, _| mul(&a, &radius));
        self.rows
            .iter()
            .zip(q)
            .map(|(row, q)| {
                let lower = row.enclosure.lower(&radius, p);
                if !lower.is_finite() || lower <= constant(0) {
                    return None;
                }
                let d = polynomial_norm(&row.denominator.normalized, &radius);
                let d_diff = polynomial_norm(&row.denominator.discrepancy, &radius);
                // The division uses the exact positive integer k+1 and
                // nearest rounding, so ||P'-Q|| <= 2u ||Q||.
                let division_error = mul(&self.division_roundoff, &q);
                let mut normalized = mul(&d, &q);
                let mut discrepancy = mul(&d_diff, &add(&q, &division_error));
                for (j, a) in &row.entries {
                    normalized = add(
                        &normalized,
                        &mul(&polynomial_norm(&a.normalized, &radius), &y[*j]),
                    );
                    discrepancy = add(
                        &discrepancy,
                        &mul(&polynomial_norm(&a.discrepancy, &radius), &y[*j]),
                    );
                }
                let roundoff = add(&mul(&row.gamma, &normalized), &mul(&d, &division_error));
                let low = add(&discrepancy, &mul(&row.scale, &roundoff));
                let high = mul(&tail_scale, &polynomial_norm(&row.tail, &radius));
                let bound = add(&low, &high)
                    .div_round(&lower, p.bits, Up)
                    .mul_round(&radius, p.bits, Up);
                (bound.is_finite() && bound >= constant(0)).then_some(bound)
            })
            .collect()
    }

    pub(super) fn guard_legacy_arithmetic(
        &self,
        p: Precision,
        step: &C,
        values: &[C],
        tolerance: &Float,
        cancellation: &CancellationToken,
    ) -> GuardDecision {
        if !self.guard_ranged {
            return GuardDecision::Inconclusive;
        }
        if !exponent_range_is_safe()
            || !bounded(step, MAX_COORDINATE_EXP)
            || values.len() != self.rows.len()
            || values.iter().any(|a| !bounded(a, MAX_OPERAND_EXP))
            || !tolerance.is_finite()
            || *tolerance <= constant(0)
            || source::stored_exponent(tolerance).is_some_and(|e| {
                e.unsigned_abs() > MAX_OPERAND_EXP as u64
            })
        {
            return GuardDecision::Inconclusive;
        }
        let radius = step.re.norm().add_round(&step.im.norm(), p.bits, Up);
        let mut y = Vec::with_capacity(self.solution_norms.len());
        let mut q = Vec::with_capacity(self.derivative_norms.len());
        for (solution, derivative) in self.solution_norms.iter().zip(&self.derivative_norms) {
            if cancellation.is_cancelled() {
                return GuardDecision::Inconclusive;
            }
            y.push(polynomial_norm(solution, &radius));
            q.push(polynomial_norm(derivative, &radius));
        }
        let tail_scale = (0..self.order).fold(constant(1), |a, _| mul(&a, &radius));
        let tail_scale_down = (0..self.order).fold(constant(1), |a, _| {
            a.mul_round(&radius, MAJORANT_BITS, Down)
        });
        // `max_source_len` tracks the exact source polynomials; this guard is
        // only a step-proposal heuristic (`Accept` still returns rigorous
        // recurrence bounds and `Reject` runs `certified_rejection`).
        let l = self.order + self.max_source_len;
        // Two upward Horner operations per retained power, plus endpoint
        // reconstruction, complex width summation and the final scaling.
        let inflation = mul(&constant(2 * (2 * l + 8) as i64), &self.division_roundoff);
        if inflation > constant(1) {
            return GuardDecision::Inconclusive;
        }
        let k = add(&constant(1), &inflation);
        let mut accepted = true;
        let mut witness = None;
        let mut recurrence_bounds = Vec::with_capacity(values.len());
        let mut legacy_bounds = Vec::with_capacity(values.len());
        let mut diagnostic_rows = Vec::new();
        let mut budgets = Vec::with_capacity(values.len());
        for (i, ((row, q), value)) in self.rows.iter().zip(q).zip(values).enumerate() {
            if cancellation.is_cancelled() {
                return GuardDecision::Inconclusive;
            }
            let guard = row.width_guard.as_ref().unwrap();
            let lower = row.enclosure.lower(&radius, p);
            if !lower.is_finite() || lower <= constant(0)
                || source::stored_exponent(&lower).is_some_and(|e| {
                    e.unsigned_abs() > MAX_OPERAND_EXP as u64
                })
            {
                return GuardDecision::Inconclusive;
            }
            if guard.gamma > constant(1) {
                return GuardDecision::Inconclusive;
            }
            let d = polynomial_norm(&row.denominator.normalized, &radius);
            let d_diff = polynomial_norm(&row.denominator.discrepancy, &radius);
            let division_error = mul(&self.division_roundoff, &q);
            let mut normalized = mul(&d, &q);
            let mut discrepancy = mul(&d_diff, &add(&q, &division_error));
            for (j, a) in &row.entries {
                normalized = add(
                    &normalized,
                    &mul(&polynomial_norm(&a.normalized, &radius), &y[*j]),
                );
                discrepancy = add(
                    &discrepancy,
                    &mul(&polynomial_norm(&a.discrepancy, &radius), &y[*j]),
                );
            }
            let dq_error = mul(&d, &division_error);
            let b = add(&mul(&row.scale, &add(&normalized, &dq_error)), &discrepancy);
            // The source endpoint widths are at most twice the normalization
            // discrepancy. Roundoff in the native convolution and packing
            // adds an absolute allowance proportional to the endpoint mass.
            let h = add(
                &mul(&constant(4), &discrepancy),
                &mul(&mul(&constant(8), &add(&guard.gamma, &self.division_roundoff)), &b),
            );
            let scale = |majorant: &Float| {
                mul(&mul(&k, &radius), majorant).div_round(&lower, MAJORANT_BITS, Up)
            };
            let re = value.re.norm();
            let im = value.im.norm();
            let magnitude = if re >= im { re } else { im };
            let allowed_scale = if magnitude > p.real(1) { magnitude } else { p.real(1) };
            let threshold = tolerance.mul_round(&allowed_scale, p.bits, Down);
            let width = scale(&h);
            if !width.is_finite() || !threshold.is_finite() || threshold <= constant(0)
                || width > threshold
            {
                return GuardDecision::Inconclusive;
            }
            let magnitude = p.norm(value);
            let controller_scale = if magnitude > p.real(1) { magnitude } else { p.real(1) };
            let budget = tolerance.clone() * controller_scale;
            if !budget.is_finite() || budget <= constant(0) {
                return GuardDecision::Inconclusive;
            }
            let roundoff = add(&mul(&row.gamma, &normalized), &dq_error);
            let low = add(&discrepancy, &mul(&row.scale, &roundoff));
            let high = mul(&tail_scale, &polynomial_norm(&row.tail, &radius));
            let upper = add(&low, &high);
            let recurrence = upper.div_round(&lower, p.bits, Up).mul_round(&radius, p.bits, Up);
            let legacy = scale(&add(&upper, &h));
            if !legacy.is_finite() || !recurrence.is_finite() {
                return GuardDecision::Inconclusive;
            }
            // Integer arithmetic may return as soon as every local threshold is met.
            // Its returned bound must also fit the controller budget on every row.
            accepted &= threshold <= budget && recurrence <= threshold && legacy <= budget;
            recurrence_bounds.push(recurrence);
            if witness.is_none() && legacy > budget {
                diagnostic_rows.push(i);
            }
            legacy_bounds.push(legacy);
            if witness.is_none() && guard.denominator_upper.is_finite() && guard.denominator_upper > constant(0) {
                let high = guard.tail_lower.iter().rev().fold(constant(0), |sum, a| {
                    sum.mul_round(&radius, MAJORANT_BITS, Down).add_round(a, MAJORANT_BITS, Down)
                });
                let numerator = high.mul_round(&tail_scale_down, MAJORANT_BITS, Down)
                    .mul_round(&radius, MAJORANT_BITS, Down);
                let ball = numerator.div_round(&lower, MAJORANT_BITS, Down);
                let integer = numerator.div_round(&guard.denominator_upper, MAJORANT_BITS, Down);
                if ball.is_finite() && integer.is_finite() && ball > budget && integer > threshold {
                    witness = Some(i);
                }
            }
            budgets.push(budget);
        }
        if let Some(witness) = witness {
            if diagnostic_rows.len() > 4 {
                return GuardDecision::Inconclusive;
            }
            GuardDecision::Reject { bounds: legacy_bounds, diagnostic_rows, budgets, witness }
        } else if accepted {
            GuardDecision::Accept(recurrence_bounds)
        } else {
            GuardDecision::Inconclusive
        }
    }

    /// The largest radius `r <= cap`, `cap = |step.re| + |step.im|`, at which
    /// the certificate's own model of [`Self::bounds`] predicts that every
    /// row meets its budget, `tolerance` times the larger of one and the
    /// endpoint value `|y_i(r u)|`, `u = step / cap`, with the high-order tail
    /// aimed at `2^PREDICTION_MARGIN_LOG2` of it and the low-order part at
    /// `2^ROUNDING_MARGIN_LOG2`; `None` when no radius down to
    /// `2^-PREDICTION_FLOOR_BITS` of the cap is predicted to pass. Like
    /// `bounds`, `r` and `cap` measure a step by `|re| + |im|`, and like
    /// `source::bounds_fit_budget` the value scale is the larger of `|re|`
    /// and `|im|`. `coefficients` are the chart's Taylor coefficients
    /// (indexed by power and component) and `step` the proposal to shorten.
    ///
    /// The model is `bounds` itself in f64 logarithms: the high-order tail
    /// `r^N Σ |T_s| r^s` is the leading part of the differential defect at
    /// every point of the disk, coupling included, and the low-order part is
    /// the rounding of the stored recurrence. The endpoint value is the
    /// Taylor polynomial along the step, summed in f64 with an exponent
    /// (`scaled_series`); when its rounding allowance `4 (N + 1) 2^-53 Σ |P_k|
    /// r^k` leaves nothing of it, the lower estimate `|y_i(0)| - Σ_{k >= 1}
    /// |P_k| r^k` stands in. The trials measure their budgets with the same
    /// endpoint values at the working precision, so a growing solution keeps
    /// the budget that grows with it. It is a prediction only: it chooses a
    /// step to try, never accepts one, and its rounding only moves the
    /// proposal.
    pub(super) fn predicted_radius(
        &self,
        p: Precision,
        coefficients: &[Vec<C>],
        step: &C,
        tolerance: &Float,
    ) -> Option<Float> {
        #[cfg(test)]
        let margin = PREDICTION_MARGIN
            .with(std::cell::Cell::get)
            .unwrap_or(PREDICTION_MARGIN_LOG2);
        #[cfg(not(test))]
        let margin = PREDICTION_MARGIN_LOG2;
        // A proposal within 1.1% of the predicted radius.
        const RESOLUTION_LOG2: f64 = 1.0 / 64.0;
        let n = self.rows.len();
        let values = coefficients.first()?;
        if values.len() != n
            || self.solution_norms.len() != n
            || coefficients.iter().any(|row| row.len() != n)
        {
            return None;
        }
        let cap = step.re.norm() + step.im.norm();
        // `P_k u^k` per component, `u = step / cap` (`|u|_1 = 1`).
        let direction = {
            let s = ScaledComplex::of(step)?;
            let (m, e) = cap.as_raw().to_f64_exp();
            if s.is_zero() || !m.is_finite() || m == 0.0 {
                return None;
            }
            ScaledComplex::normalized(s.re / m, s.im / m, s.e - i64::from(e))
        };
        let mut along = vec![Vec::with_capacity(coefficients.len()); n];
        let mut power = ScaledComplex::normalized(1.0, 0.0, 0);
        for row in coefficients {
            for (series, c) in along.iter_mut().zip(row) {
                series.push(ScaledComplex::of(c)?.mul(power));
            }
            power = power.mul(direction);
        }
        // `log2 (4 (N + 1) 2^-53)`, the relative allowance of the f64 sums.
        let allowance = (4.0 * coefficients.len() as f64).log2() - 53.0;
        let logs = |a: &[Float]| a.iter().map(scaled).collect::<Vec<_>>();
        let solution = self
            .solution_norms
            .iter()
            .map(|a| logs(a))
            .collect::<Vec<_>>();
        let derivative = self
            .derivative_norms
            .iter()
            .map(|a| logs(a))
            .collect::<Vec<_>>();
        let lower_terms = |a: &BallPolynomial| {
            let c = a.coefficients();
            (
                log2_magnitude(&source::complex_lower(&a.get_constant(), p)),
                // Zero at power zero, so that the powers keep their indices.
                std::iter::once((0.0, 0))
                    .chain(c.iter().skip(1).map(|z| scaled(&complex_upper(z, p))))
                    .collect::<Vec<_>>(),
            )
        };
        struct Model {
            denominator: (Vec<Scaled>, Vec<Scaled>),
            entries: Vec<(usize, Vec<Scaled>, Vec<Scaled>)>,
            tail: Vec<Scaled>,
            scale: f64,
            gamma: f64,
            expanded: (f64, Vec<Scaled>),
            factors: Vec<(f64, Vec<Scaled>, f64)>,
        }
        let rows = self
            .rows
            .iter()
            .map(|row| Model {
                denominator: (
                    logs(&row.denominator.normalized),
                    logs(&row.denominator.discrepancy),
                ),
                entries: row
                    .entries
                    .iter()
                    .map(|(j, a)| (*j, logs(&a.normalized), logs(&a.discrepancy)))
                    .collect(),
                tail: logs(&row.tail),
                scale: log2_magnitude(&row.scale),
                gamma: log2_magnitude(&row.gamma),
                expanded: lower_terms(&row.enclosure.expanded),
                factors: row
                    .enclosure
                    .factors
                    .iter()
                    .map(|(a, k)| {
                        let (c, terms) = lower_terms(a);
                        (c, terms, *k as f64)
                    })
                    .collect(),
            })
            .collect::<Vec<_>>();
        let division = log2_magnitude(&self.division_roundoff);
        let tolerance = log2_magnitude(tolerance);
        let center = values
            .iter()
            .map(|v| log2_magnitude(&v.re.norm()).max(log2_magnitude(&v.im.norm())))
            .collect::<Vec<_>>();
        let order = self.order as f64;
        // `log2 (c_0 - Σ_{k >= 1} c_k r^k)`, or minus infinity.
        let lower = |c: f64, terms: &[Scaled], x: f64| {
            let rest = log2_series(terms, x, 1) - c;
            if rest < 0.0 {
                c + (-(rest.exp2())).ln_1p() / std::f64::consts::LN_2
            } else {
                f64::NEG_INFINITY
            }
        };
        let passes = |x: f64| {
            let y = solution
                .iter()
                .map(|a| log2_series(a, x, 0))
                .collect::<Vec<_>>();
            rows.iter()
                .zip(&derivative)
                .zip(&center)
                .zip(&solution)
                .zip(&along)
                .zip(&y)
                .all(|(((((row, derivative), center), own), along), majorant)| {
                    let q = log2_series(derivative, x, 0);
                    let d = log2_series(&row.denominator.0, x, 0);
                    let division_error = division + q;
                    let mut normalized = d + q;
                    let mut discrepancy =
                        log2_series(&row.denominator.1, x, 0) + log2_add(q, division_error);
                    for (j, norm, defect) in &row.entries {
                        normalized = log2_add(normalized, log2_series(norm, x, 0) + y[*j]);
                        discrepancy = log2_add(discrepancy, log2_series(defect, x, 0) + y[*j]);
                    }
                    let roundoff = log2_add(row.gamma + normalized, d + division_error);
                    let low = log2_add(discrepancy, row.scale + roundoff);
                    let high = order * x + log2_series(&row.tail, x, 0);
                    // As `DenominatorEnclosure::lower`: the better of the
                    // expanded and the factored bound, when there are factors.
                    let factored = if row.factors.is_empty() {
                        f64::NEG_INFINITY
                    } else {
                        row.factors
                            .iter()
                            .map(|(c, terms, k)| k * lower(*c, terms, x))
                            .sum::<f64>()
                    };
                    let denominator = lower(row.expanded.0, &row.expanded.1, x).max(factored);
                    // The tail aimed at `2^margin` of the budget, the rounding
                    // part at `2^ROUNDING_MARGIN_LOG2`.
                    let bound = log2_add(low - ROUNDING_MARGIN_LOG2, high - margin)
                        - denominator
                        + x;
                    // The endpoint value `|y(r u)|` less the rounding of its
                    // f64 sum, or the lower estimate `|y(0)| - Σ_{k >= 1}
                    // |P_k| r^k`, whichever is larger.
                    let moved = log2_series(own, x, 1) - center;
                    let estimate = if moved < 0.0 {
                        center + (-(moved.exp2())).ln_1p() / std::f64::consts::LN_2
                    } else {
                        f64::NEG_INFINITY
                    };
                    let summed = scaled_series(along, x).log2();
                    let error = majorant + allowance;
                    let evaluated = if summed > error + 1.0 {
                        summed + (-((error - summed).exp2())).ln_1p() / std::f64::consts::LN_2
                    } else {
                        f64::NEG_INFINITY
                    };
                    let value = estimate.max(evaluated);
                    bound <= tolerance + value.max(0.0)
                })
        };
        let x_cap = log2_magnitude(&cap);
        if !x_cap.is_finite() || !tolerance.is_finite() {
            return None;
        }
        if passes(x_cap) {
            return Some(cap);
        }
        // Trial radii 1, 2, 4, 8 and 16 bits down, then the floor.
        let floor = x_cap - f64::from(PREDICTION_FLOOR_BITS);
        let (mut low, mut high) = (x_cap - 1.0, x_cap);
        while !passes(low) {
            if low <= floor {
                return None;
            }
            high = low;
            low = (low - (x_cap - low).max(1.0)).max(floor);
        }
        while high - low > RESOLUTION_LOG2 {
            let middle = 0.5 * (low + high);
            if passes(middle) {
                low = middle;
            } else {
                high = middle;
            }
        }
        let exponent = low.floor();
        let mut radius = rug::Float::with_val(p.bits, (low - exponent).exp2());
        radius <<= exponent as i32;
        let radius = Float::from_raw(radius);
        (radius.is_finite() && radius < cap).then_some(radius)
    }

    pub(super) fn certify(
        &self,
        p: Precision,
        step: &C,
        values: &[C],
        tolerance: &Float,
    ) -> Option<Vec<Float>> {
        if values.len() != self.rows.len()
            || values.iter().any(|a| !p.finite(a))
            || !tolerance.is_finite()
            || *tolerance <= p.real(0)
            // The full certificate treats a zero downward-rounded budget as
            // insufficient precision, even for a zero defect.
            || tolerance.mul_round(&p.real(1), p.bits, Down).is_zero()
        {
            return None;
        }
        let bounds = self.bounds(p, step)?;
        source::bounds_fit_budget(p, &bounds, values, tolerance).then_some(bounds)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ode::{CompiledSystem, DifferentialSystem};

    fn compile(p: Precision, x: Symbol, matrix: Vec<Vec<Atom>>) -> Result<CompiledSystem> {
        DifferentialSystem {
            variable: x,
            matrix,
        }
        .compile(p, &Default::default())
    }

    fn proof(
        system: &CompiledSystem,
        center: &C,
        values: &[C],
        order: usize,
    ) -> Result<(TaylorRecurrence, Certificate)> {
        let generated = system.taylor_recurrence(center, values, order, 1)?;
        let certificate = Certificate::new(
            system.p,
            &system.exact_source_rows,
            center,
            &generated,
            &CancellationToken::default(),
        )?
        .expect("fixture must be admissible");
        Ok((generated, certificate))
    }

    #[test]
    fn rounded_cancellation_leaves_a_low_degree_defect() -> Result<()> {
        let p = Precision { bits: 80 };
        let x = symbol!("recurrence_cancellation::x");
        let big = Atom::num(2).pow(80);
        let zero = Atom::num(0);
        let system = compile(
            p,
            x,
            vec![
                vec![big.clone(), Atom::num(1), -big],
                vec![zero.clone(); 3],
                vec![zero; 3],
            ],
        )?;
        // The MPFR kernel rounds 2^80 + 1 to 2^80 before subtracting 2^80.
        crate::ode::FORCE_MPFR_RECURRENCE.with(|force| force.set(true));
        let rounded = proof(&system, &p.zero(), &vec![p.i(1); 3], 1);
        crate::ode::FORCE_MPFR_RECURRENCE.with(|force| force.set(false));
        let (generated, certificate) = rounded?;
        assert_eq!(generated.derivative[0][0], p.zero());
        assert!(certificate.bounds(p, &p.i(1)).unwrap()[0] >= p.real(1));
        // The fixed-width generator rounds the whole sum once: it is exact.
        let (generated, certificate) = proof(&system, &p.zero(), &vec![p.i(1); 3], 1)?;
        assert_eq!(generated.derivative[0][0], p.i(1));
        assert!(certificate.bounds(p, &p.i(1)).unwrap()[0] >= p.real(1));
        Ok(())
    }

    #[test]
    fn discrepancy_covers_a_missing_numeric_source_coefficient() -> Result<()> {
        let p = Precision { bits: 80 };
        let x = symbol!("recurrence_discrepancy::x");
        let mut system = compile(p, x, vec![vec![Atom::num(Rational::from((1, 3)))]])?;
        // Model a rounded zero in the stored source. The exact numerator
        // remains 1/3 and the derivative comes from the real recurrence.
        system.polynomial_rows[0].entries[0].1[0] = p.zero();
        let (generated, certificate) = proof(&system, &p.zero(), &[p.i(1)], 1)?;
        assert_eq!(generated.derivative[0][0], p.zero());
        assert!(certificate.bounds(p, &p.i(1)).unwrap()[0].to_rational() >= Rational::from((1, 3)));
        Ok(())
    }

    #[test]
    fn final_integer_division_is_included_in_the_low_defect() -> Result<()> {
        let p = Precision { bits: 80 };
        let x = symbol!("recurrence_division::x");
        let z = Atom::var(x);
        let zero = Atom::num(0);
        let system = compile(p, x, vec![vec![zero.clone(), z.pow(2)], vec![zero; 2]])?;
        let (generated, certificate) = proof(&system, &p.zero(), &[p.i(0), p.i(1)], 3)?;
        assert_eq!(generated.derivative[2][0], p.i(1));
        let defect =
            generated.coefficients[3][0].re.to_rational() * Rational::from(3) - Rational::one();
        assert!(!defect.is_zero());
        assert!(certificate.bounds(p, &p.i(1)).unwrap()[0].to_rational() >= defect.abs());
        Ok(())
    }

    #[test]
    fn tail_uses_the_full_source_degree() -> Result<()> {
        let p = Precision { bits: 80 };
        let x = symbol!("recurrence_tail::x");
        let system = compile(p, x, vec![vec![Atom::var(x).pow(5)]])?;
        let (generated, certificate) = proof(&system, &p.zero(), &[p.i(1)], 1)?;
        assert_eq!(generated.rows[0].polynomials.entries[0].1, vec![p.zero()]);
        assert!(certificate.bounds(p, &p.i(1)).unwrap()[0] >= p.real(1));
        Ok(())
    }

    #[test]
    fn factored_denominator_can_certify_before_a_pole() -> Result<()> {
        let p = Precision { bits: 80 };
        let x = symbol!("recurrence_factors::x");
        let denominator = (Atom::num(1) - Atom::var(x)).pow(2);
        let system = compile(p, x, vec![vec![Atom::num(1) / denominator]])?;
        let (_, certificate) = proof(&system, &p.zero(), &[p.i(1)], 1)?;
        let half = p.scale(&p.i(1), 1, 2);
        assert!(
            source::polynomial_lower(&certificate.rows[0].enclosure.expanded, &half.re, p)
                .is_zero()
        );
        assert!(certificate.bounds(p, &half).is_some());
        assert!(certificate.bounds(p, &p.i(1)).is_none());
        assert!(certificate.bounds(p, &p.i(2)).is_none());
        Ok(())
    }

    fn complex_fixture(p: Precision) -> Result<CompiledSystem> {
        let x = symbol!("recurrence_complex::x");
        let z = Atom::var(x);
        let i = Atom::var(crate::family::imaginary_parameter());
        let one = Atom::num(1);
        compile(
            p,
            x,
            vec![
                vec![
                    (one.clone() + &i * &z) / (one.clone() - Atom::num(2) * &z),
                    z.pow(5) / Atom::num(3),
                ],
                vec![
                    (Atom::num(2) * &z - i) / Atom::num(7),
                    one / (Atom::num(2) - z),
                ],
            ],
        )
    }

    /// The fixed path's tail bounds bracket the one-norm of the exact tail
    /// `Σ D_i (j + 1) P_{j+1} - Σ A_i P_j` of the exactly translated source,
    /// with and without a suffix of P (orders 7 and 30).
    #[test]
    fn fixed_tail_brackets_the_exact_rational_tail() -> Result<()> {
        fixed_tail_brackets_at(Precision { bits: 112 })
    }

    /// The same bracket at every limb count up to beyond the production
    /// width, where the short products skip partial products (three limbs
    /// and up) and the register-error term is what keeps the balls closed.
    #[test]
    fn fixed_tail_brackets_at_every_width() -> Result<()> {
        for bits in [129, 190, 256, 300, 448, 640, 933, 1024] {
            fixed_tail_brackets_at(Precision { bits })?;
        }
        Ok(())
    }

    fn fixed_tail_brackets_at(p: Precision) -> Result<()> {
        type Pair = (Rational, Rational);
        let system = complex_fixture(p)?;
        let center = p.scale(&p.complex(1, -1), 1, 31);
        let initial = [p.scale(&p.complex(2, 1), 1, 7), p.complex(-3, 2)];
        let dyadic = |a: &C| -> Pair { (a.re.to_rational(), a.im.to_rational()) };
        let multiply = |a: &Pair, b: &Pair| -> Pair {
            (&a.0 * &b.0 - &a.1 * &b.1, &a.0 * &b.1 + &a.1 * &b.0)
        };
        let c = dyadic(&center);
        // b_k = Σ_{j >= k} binom(j, k) a_j c^(j - k), exactly.
        let translate = |a: &[Gaussian]| -> Vec<Pair> {
            let mut powers = vec![(Rational::one(), Rational::zero())];
            for _ in 1..a.len() {
                let next = multiply(powers.last().unwrap(), &c);
                powers.push(next);
            }
            (0..a.len())
                .map(|k| {
                    let mut sum = (Rational::zero(), Rational::zero());
                    let mut binomial = Rational::one();
                    for j in k..a.len() {
                        if j > k {
                            binomial = &binomial * &Rational::from(j as i64)
                                / &Rational::from((j - k) as i64);
                        }
                        let term = multiply(&(a[j].re.clone(), a[j].im.clone()), &powers[j - k]);
                        sum = (&sum.0 + &(&term.0 * &binomial), &sum.1 + &(&term.1 * &binomial));
                    }
                    sum
                })
                .collect()
        };
        for order in [7, 30] {
            let (generated, certificate) = proof(&system, &center, &initial, order)?;
            let balls = exact_balls(p, &system.exact_source_rows, false);
            assert!(
                fixed_rows(p, &system.exact_source_rows, &balls.rows, &center, &generated,
                    MAX_SOURCE_LEN, true,
                    &CancellationToken::default())?.is_some()
            );
            let start = order.saturating_sub(MAX_SOURCE_LEN - 1);
            for (index, row) in system.exact_source_rows.iter().enumerate() {
                let mut tail = vec![(Rational::zero(), Rational::zero()); MAX_SOURCE_LEN];
                let mut add = |slot: usize, t: Pair, negate: bool| {
                    let (re, im) = &mut tail[slot];
                    if negate {
                        *re = &*re - &t.0;
                        *im = &*im - &t.1;
                    } else {
                        *re = &*re + &t.0;
                        *im = &*im + &t.1;
                    }
                };
                for (i, a) in translate(&row.denominator).iter().enumerate() {
                    for j in start.max(order.saturating_sub(i))..order {
                        let w = dyadic(&generated.coefficients[j + 1][index]);
                        let weight = Rational::from((j + 1) as i64);
                        let t = multiply(a, &(&w.0 * &weight, &w.1 * &weight));
                        add(i + j - order, t, false);
                    }
                }
                for (column, entry) in &row.entries {
                    for (i, a) in translate(entry).iter().enumerate() {
                        for j in start.max(order.saturating_sub(i))..=order {
                            let t = multiply(a, &dyadic(&generated.coefficients[j][*column]));
                            add(i + j - order, t, true);
                        }
                    }
                }
                let certified = &certificate.rows[index];
                let guard = certified.width_guard.as_ref().expect("a complex lane");
                for (s, (re, im)) in tail.iter().enumerate() {
                    let norm = re.abs() + im.abs();
                    let Some(upper) = certified.tail.get(s) else {
                        assert!(norm.is_zero(), "power {s} beyond the tail");
                        continue;
                    };
                    assert!(
                        upper.to_rational() >= norm,
                        "{} bits, order {order}, row {index}, power {s}",
                        p.bits
                    );
                    assert!(guard.tail_lower[s].to_rational() <= norm);
                    if !norm.is_zero() {
                        let spread = (upper.to_rational() - guard.tail_lower[s].to_rational()) / &norm;
                        assert!(spread < Rational::from((1, 1i64 << 40)), "{spread}");
                    }
                }
            }
        }
        Ok(())
    }

    /// The prediction's Horner sums match 256-bit sums over coefficients
    /// with exponents from -10^6 to 10^6, zeros, and radii far above and
    /// below one.
    #[test]
    fn scaled_series_match_high_precision_sums() {
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        for case in 0..400 {
            let len = 1 + (next() % 200) as usize;
            let spread = [4_i64, 60, 3000, 1_000_000][case % 4];
            let coefficients = (0..len)
                .map(|_| {
                    if next() % 5 == 0 {
                        return rug::Float::with_val(256, 0);
                    }
                    let exponent = (next() % (2 * spread as u64 + 1)) as i64 - spread;
                    let mantissa = rug::Float::with_val(256, next()) >> 64;
                    (mantissa + 1u32) << exponent as i32
                })
                .collect::<Vec<_>>();
            let x = [-1e4, -37.25, -0.5, 0.0, 0.75, 13.0, 2e3][(next() % 7) as usize]
                + (next() % 1000) as f64 / 997.0;
            let from = (next() % 3) as usize;
            let terms = coefficients
                .iter()
                .map(|a| scaled(&Float::from_raw(a.clone())))
                .collect::<Vec<_>>();
            let predicted = log2_series(&terms, x, from);
            let exact = coefficients
                .iter()
                .enumerate()
                .skip(from)
                .fold(rug::Float::with_val(256, 0), |sum, (k, a)| {
                    sum + a.clone() * (rug::Float::with_val(256, x) * k as u32).exp2()
                });
            if exact.is_zero() {
                assert_eq!(predicted, f64::NEG_INFINITY);
                continue;
            }
            let (mantissa, exponent) = exact.to_f64_exp();
            let expected = mantissa.log2() + f64::from(exponent);
            assert!(
                (predicted - expected).abs() <= 1e-9 * expected.abs().max(1.0),
                "case {case}: {predicted} against {expected}"
            );
        }
    }

    /// The prediction's complex Horner sums stay within `4 (n + 1) 2^-53
    /// Σ |a_k| 2^(k x)` (per part) of 256-bit sums, over coefficients with
    /// exponents from -10^5 to 10^5, zeros, cancelling neighbours, and radii
    /// far above and below one.
    #[test]
    fn complex_scaled_series_match_high_precision_sums() {
        let mut state = 0x2545_f491_4f6c_dd1d_u64;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        let bits = 256;
        for case in 0..400 {
            let len = 1 + (next() % 120) as usize;
            let spread = [4_i64, 60, 3000, 100_000][case % 4];
            let part = |next: &mut dyn FnMut() -> u64| {
                if next() % 5 == 0 {
                    return rug::Float::with_val(bits, 0);
                }
                let exponent = (next() % (2 * spread as u64 + 1)) as i64 - spread;
                let mantissa: rug::Float = (rug::Float::with_val(bits, next()) >> 64) + 1u32;
                let signed = if next() % 2 == 0 { mantissa } else { -mantissa };
                signed << exponent as i32
            };
            let mut coefficients = (0..len)
                .map(|_| (part(&mut next), part(&mut next)))
                .collect::<Vec<_>>();
            // Cancelling neighbours: `a_{k+1} = -a_k 2^-x` up to rounding.
            let x = [-300.0, -2.5, -0.25, 0.0, 0.5, 7.0, 400.0][(next() % 7) as usize]
                + (next() % 1000) as f64 / 997.0;
            if case % 3 == 0 && len > 1 {
                let k = (next() as usize) % (len - 1);
                let scale = rug::Float::with_val(bits, -x).exp2();
                let (re, im) = coefficients[k].clone();
                coefficients[k + 1] = (-(re * &scale), -(im * &scale));
            }
            let terms = coefficients
                .iter()
                .map(|(re, im)| {
                    let z = C::new(Float::from_raw(re.clone()), Float::from_raw(im.clone()));
                    ScaledComplex::of(&z).expect("finite")
                })
                .collect::<Vec<_>>();
            let sum = scaled_series(&terms, x);
            let weight = |k: usize| (rug::Float::with_val(bits, x) * k as u32).exp2();
            let (mut re, mut im, mut norm) = (
                rug::Float::with_val(bits, 0),
                rug::Float::with_val(bits, 0),
                rug::Float::with_val(bits, 0),
            );
            for (k, (a, b)) in coefficients.iter().enumerate() {
                let w = weight(k);
                re += a.clone() * &w;
                im += b.clone() * &w;
                norm += (a.clone().abs() + b.clone().abs()) * &w;
            }
            let gamma = 4.0 * (len + 1) as f64 * f64::EPSILON / 2.0;
            let allowance = norm * gamma;
            let computed = |m: f64| rug::Float::with_val(bits, m) << sum.e as i32;
            for (got, exact) in [(computed(sum.re), &re), (computed(sum.im), &im)] {
                let error = (got - exact).abs();
                assert!(error <= allowance, "case {case}: {error} above {allowance}");
            }
        }
    }

    /// The prediction is the certificate's own model: in every direction a
    /// step of one-norm equal to the predicted radius is certified, four times
    /// it is not, and a cap the model passes comes back unchanged.
    #[test]
    fn predicted_radius_is_where_the_certificate_stops_certifying() -> Result<()> {
        let p = Precision { bits: 112 };
        let system = complex_fixture(p)?;
        let center = p.scale(&p.complex(1, -1), 1, 31);
        let initial = [p.scale(&p.complex(2, 1), 1, 7), p.complex(-3, 2)];
        let power = |k: u32| (0..k).fold(p.real(1), |x, _| x / p.real(2));
        let tolerance = power(50);
        // The budget the prediction aims the tail at; the rounding part is
        // far below it at 112 bits.
        let aimed = tolerance.clone() * power((-PREDICTION_MARGIN_LOG2) as u32);
        for order in [12, 40] {
            let (generated, certificate) = proof(&system, &center, &initial, order)?;
            for (re, im) in [(1, 0), (0, -1), (1, 1), (-3, 1)] {
                // The one-norm of `(re, im) / (|re| + |im|)` is one.
                let unit = p.scale(&p.complex(re, im), 1, re.abs() + im.abs());
                let along = |r: &Float| p.mul(&unit, &C::new(r.clone(), p.real(0)));
                let cap = p.real(1) / p.real(4);
                let radius = certificate
                    .predicted_radius(p, &generated.coefficients, &along(&cap), &tolerance)
                    .expect("a radius must be predicted");
                assert!(radius < cap);
                let at = |scale: i64, tolerance: &Float| {
                    let step = along(&(radius.clone() * p.real(scale)));
                    let values = crate::ode::evaluate_taylor(p, &generated.coefficients, &step).0;
                    certificate.certify(p, &step, &values, tolerance)
                };
                let case = format!("order {order}, direction ({re}, {im})");
                assert!(at(1, &tolerance).is_some(), "{case}");
                assert!(at(1, &aimed).is_some(), "{case}");
                assert!(at(4, &aimed).is_none(), "{case}");
                // A proposal the model passes comes back unchanged.
                let small = along(&(radius.clone() / p.real(16)));
                let returned =
                    certificate.predicted_radius(p, &generated.coefficients, &small, &tolerance);
                assert_eq!(returned, Some(small.re.norm() + small.im.norm()), "{case}");
                // Below the rounding of the stored recurrence nothing passes
                // down to the floor: the proposal is left alone.
                let unreachable = power(400);
                let none = certificate.predicted_radius(
                    p,
                    &generated.coefficients,
                    &along(&cap),
                    &unreachable,
                );
                assert_eq!(none, None, "{case}");
                // The floor: a proposal `2^20` times the predicted radius is
                // shortened to it, and one `2^40` times it, whose passing
                // radius lies below `2^-PREDICTION_FLOOR_BITS` of the
                // proposal, is left alone.
                let scaled = |bits: u32| {
                    let cap = (0..bits).fold(radius.clone(), |x, _| x * p.real(2));
                    certificate.predicted_radius(p, &generated.coefficients, &along(&cap), &tolerance)
                };
                let within = scaled(20).expect("a radius within the floor must be predicted");
                let ratio = (within / radius.clone()).to_f64();
                assert!((0.95..=1.05).contains(&ratio), "{case}: {ratio}");
                assert!(PREDICTION_FLOOR_BITS < 40);
                assert_eq!(scaled(40), None, "{case}");
            }
        }
        Ok(())
    }

    #[test]
    fn complex_proof_bounds_the_exact_rational_defect_with_mixed_precision() -> Result<()> {
        // A center wider than the working limbs leaves the shifts to the MPFR
        // balls; one at the working precision takes the fixed-width shift.
        let p = Precision { bits: 112 };
        complex_proof_bounds_the_exact_rational_defect(p, Precision { bits: 156 }, false)?;
        complex_proof_bounds_the_exact_rational_defect(p, p, true)?;
        let fixed = complex_proof_bounds_the_exact_rational_defect(p, p, false)?;
        FORCE_BALL_CERTIFICATE.with(|force| force.set(true));
        let balls = complex_proof_bounds_the_exact_rational_defect(p, p, false);
        FORCE_BALL_CERTIFICATE.with(|force| force.set(false));
        // Both shifts enclose the same exact source; their bounds agree to
        // within the rounding of the shifts.
        for (fixed, balls) in fixed.iter().zip(&balls?) {
            let ratio = (fixed.clone() / balls.clone()).to_f64();
            println!("fixed / ball shift bound: {ratio}");
            assert!((0.5..=1.01).contains(&ratio));
        }
        Ok(())
    }

    /// Above two limbs the fixed certificate still bounds the exact
    /// rational defect, and agrees with the MPFR ball certificate.
    #[test]
    fn complex_proof_bounds_the_exact_defect_at_wide_limbs() -> Result<()> {
        for bits in [190, 448, 933] {
            let p = Precision { bits };
            let fixed = complex_proof_bounds_the_exact_rational_defect(p, p, false)?;
            FORCE_BALL_CERTIFICATE.with(|force| force.set(true));
            let balls = complex_proof_bounds_the_exact_rational_defect(p, p, false);
            FORCE_BALL_CERTIFICATE.with(|force| force.set(false));
            for (fixed, balls) in fixed.iter().zip(&balls?) {
                let ratio = (fixed.clone() / balls.clone()).to_f64();
                println!("{bits} bits: fixed / ball bound {ratio}");
                assert!((0.5..=1.01).contains(&ratio), "{bits} bits: {ratio}");
            }
        }
        Ok(())
    }

    fn complex_proof_bounds_the_exact_rational_defect(
        p: Precision,
        wide: Precision,
        check_path: bool,
    ) -> Result<Vec<Float>> {
        let system = complex_fixture(p)?;
        // 1/31 at the center's precision: inexact, so all of its bits count.
        let center = wide.scale(&wide.complex(1, -1), 1, 31);
        if check_path {
            let third = exact_ball(&Gaussian::new(Rational::from((1, 3)), Rational::zero()), p);
            let source = [third.clone(), third];
            let fixed = fixed_shift(p, &source, &center);
            assert_eq!(fixed.is_some(), wide.bits <= 64 * p.bits.div_ceil(64));
            return Ok(Vec::new());
        }
        let initial = [wide.scale(&wide.complex(2, 1), 1, 7), p.complex(-3, 2)];
        let (generated, certificate) = proof(&system, &center, &initial, 7)?;
        let step = p.scale(&p.complex(1, -1), 1, 16);
        let bounds = certificate.bounds(p, &step).unwrap();

        // Evaluate the complete defect over Gaussian rationals. The grid
        // includes the center, axis boundary points and complex interior.
        let dyadic = |a: &C| Gaussian::new(a.re.to_rational(), a.im.to_rational());
        let zero = Gaussian::new(Rational::zero(), Rational::zero());
        let ring = FloatField::from_rep(zero);
        let variable = Arc::new(PolyVariable::Temporary(0));
        let polynomial = |a| UnivariatePolynomial::from_coefficients(&ring, a, variable.clone());
        let solutions = (0..2)
            .map(|j| {
                polynomial(
                    generated
                        .coefficients
                        .iter()
                        .map(|v| dyadic(&v[j]))
                        .collect(),
                )
            })
            .collect::<Vec<_>>();
        let modulus_squared = |a: &Gaussian| &a.re * &a.re + &a.im * &a.im;
        let radius_squared = Rational::from((1, 64));
        for (index, row) in system.exact_source_rows.iter().enumerate() {
            for a in -4_i32..=4 {
                for b in -4_i32..=4 {
                    if a * a + b * b > 16 {
                        continue;
                    }
                    let h = Gaussian::new(Rational::from((a, 32)), Rational::from((b, 32)));
                    let x = dyadic(&center) + &h;
                    let denominator = polynomial(row.denominator.clone()).evaluate(&x);
                    let mut defect = solutions[index].derivative().evaluate(&h);
                    for (j, a) in &row.entries {
                        let numerator = polynomial(a.clone()).evaluate(&x);
                        defect -= numerator / &denominator * solutions[*j].evaluate(&h);
                    }
                    let upper = bounds[index].to_rational();
                    assert!(&upper * &upper >= modulus_squared(&defect) * &radius_squared);
                }
            }
        }
        Ok(bounds)
    }

    fn same_ball(a: &ComplexBall, b: &ComplexBall) -> bool {
        [(&a.re, &b.re), (&a.im, &b.im)].into_iter().all(|(a, b)| {
            [(&a.center, &b.center), (&a.radius, &b.radius)]
                .into_iter()
                .all(|(a, b)| a.prec() == b.prec() && a.serialize() == b.serialize())
        })
    }

    /// The cached balls are exactly the fresh conversions of `exact`.
    fn assert_fresh(cache: &BallCache, p: Precision, exact: &[ExactPolynomialRow]) {
        assert_eq!(cache.rows.len(), exact.len());
        for (row, exact) in cache.rows.iter().zip(exact) {
            let polynomials = std::iter::once((&row.denominator, &exact.denominator))
                .chain(row.factors.iter().zip(exact.denominator_factors.iter().map(|(a, _)| a)))
                .chain(row.entries.iter().zip(exact.entries.iter().map(|(_, a)| a)));
            for (balls, gaussians) in polynomials {
                assert_eq!(balls.len(), gaussians.len());
                for (ball, x) in balls.iter().zip(gaussians) {
                    assert!(same_ball(ball, &exact_ball(x, p)));
                }
            }
        }
    }

    fn cache_source(c: i64, multiplicity: usize) -> Vec<ExactPolynomialRow> {
        let g = |a: i64, b: i64| Gaussian::new(Rational::from((a, b)), Rational::from((1, 7)));
        vec![ExactPolynomialRow {
            denominator: vec![g(2, 3), g(-1, 5)],
            denominator_factors: vec![(vec![g(2, 3), g(-1, 5)], multiplicity)],
            entries: vec![(0, vec![g(c, 11), g(1, 3)])],
        }]
    }

    #[test]
    fn exact_ball_cache_reuses_only_equal_sources() {
        use std::ffi::{c_int, c_long};
        use std::rc::Rc;
        unsafe extern "C" {
            fn mpfr_buildopt_tls_p() -> c_int;
            fn mpfr_set_emin(exponent: c_long) -> c_int;
            fn mpfr_set_emax(exponent: c_long) -> c_int;
        }
        // A fresh thread starts without an entry and keeps its own.
        std::thread::spawn(|| {
            EXACT_BALLS.with(|cache| assert!(cache.borrow().is_none()));
            let p = Precision { bits: 53 };
            let first = exact_balls(p, &cache_source(1, 1), false);
            assert_fresh(&first, p, &cache_source(1, 1));
            // Equal but separately allocated rows hit.
            let hit = exact_balls(p, &cache_source(1, 1), false);
            assert!(Rc::ptr_eq(&first, &hit));
            // A changed entry coefficient, factor multiplicity or factor misses.
            let changed = exact_balls(p, &cache_source(2, 1), false);
            assert!(!Rc::ptr_eq(&hit, &changed));
            assert_fresh(&changed, p, &cache_source(2, 1));
            let multiplicity = exact_balls(p, &cache_source(2, 2), false);
            assert!(!Rc::ptr_eq(&changed, &multiplicity));
            let mut factor = cache_source(2, 2);
            factor[0].denominator_factors[0].0[1] =
                Gaussian::new(Rational::from((-1, 5)), Rational::from((2, 7)));
            let refactored = exact_balls(p, &factor, false);
            assert!(!Rc::ptr_eq(&multiplicity, &refactored));
            assert_fresh(&refactored, p, &factor);
            // A precision change misses.
            let wide = Precision { bits: 54 };
            let wider = exact_balls(wide, &factor, false);
            assert!(!Rc::ptr_eq(&refactored, &wider));
            assert_fresh(&wider, wide, &factor);
            assert!(Rc::ptr_eq(&wider, &exact_balls(wide, &factor, false)));
            // Another thread neither sees nor replaces this entry.
            std::thread::spawn(move || {
                EXACT_BALLS.with(|cache| assert!(cache.borrow().is_none()));
                assert_fresh(&exact_balls(wide, &cache_source(5, 1), false), wide, &cache_source(5, 1));
            })
            .join()
            .unwrap();
            assert!(Rc::ptr_eq(&wider, &exact_balls(wide, &factor, false)));
            // An entry only ungoverned certificates read stays when a
            // transport ends; one a governed certificate read is released
            // then, and the next conversion is fresh.
            release_governed_balls();
            assert_eq!(cached_balls(), Some(false));
            assert!(Rc::ptr_eq(&wider, &exact_balls(wide, &factor, true)));
            assert_eq!(cached_balls(), Some(true));
            assert!(Rc::ptr_eq(&wider, &exact_balls(wide, &factor, false)));
            assert_eq!(cached_balls(), Some(true));
            release_governed_balls();
            assert_eq!(cached_balls(), None);
            let wider = exact_balls(wide, &factor, false);
            assert_fresh(&wider, wide, &factor);
            assert_eq!(cached_balls(), Some(false));
            // An exponent-range change misses (MPFR limits are thread-local).
            // SAFETY: a query without pointers; ordered limits on this thread.
            if unsafe { mpfr_buildopt_tls_p() } != 0 {
                unsafe {
                    assert_eq!(mpfr_set_emin(-100_000), 0);
                    assert_eq!(mpfr_set_emax(100_000), 0);
                }
                let narrow = exact_balls(wide, &factor, false);
                assert!(!Rc::ptr_eq(&wider, &narrow));
                assert_eq!(narrow.range, (-100_000, 100_000));
                assert_fresh(&narrow, wide, &factor);
            }
        })
        .join()
        .unwrap();
    }

    /// Two rows as `diagnostic_bounds` builds them, one active and one unit
    /// placeholder, with `powers` stored powers of `bits`-bit components whose
    /// binary exponent is `exponent`.
    fn masked_fixture(
        exponent: i32,
        powers: usize,
        bits: u32,
    ) -> (Vec<ExactPolynomialRow>, Vec<Vec<C>>) {
        let one = Gaussian::new(Rational::one(), Rational::zero());
        let rows = vec![
            ExactPolynomialRow {
                denominator: vec![one.clone()],
                denominator_factors: Vec::new(),
                entries: vec![(
                    1,
                    vec![Gaussian::new(Rational::from((1, 3)), Rational::from((-2, 7)))],
                )],
            },
            ExactPolynomialRow {
                denominator: vec![one],
                denominator_factors: Vec::new(),
                entries: Vec::new(),
            },
        ];
        let component = |k: usize, negative: bool| {
            let odd = (rug::Integer::from(1) << (bits - 1)) + (2 * k as u64 + 1);
            let x = rug::Float::with_val(bits, &odd) << (exponent - bits as i32);
            let x = Float::from_raw(if negative { -x } else { x });
            assert_eq!(source::stored_exponent(&x), Some(i64::from(exponent)));
            assert_eq!(x.prec(), bits);
            x
        };
        let coefficients = (0..powers)
            .map(|k| {
                let negative = k % 2 == 1;
                vec![
                    C::new(component(k, negative), component(k + 1, !negative)),
                    C::new(component(k + 2, !negative), component(k, negative)),
                ]
            })
            .collect();
        (rows, coefficients)
    }

    fn extreme_step(exponent: i32) -> C {
        let x = Float::from_raw(rug::Float::with_val(32, 1) << (exponent - 1));
        C::new(x.clone(), -x)
    }

    #[test]
    fn masked_placeholders_hold_at_the_admitted_extremes() {
        let p = Precision { bits: 32 };
        let active = [true, false];
        let center = p.zero();
        for (coefficient_exponent, step_exponent) in [(1_000_000, 32_768), (-1_000_000, -32_768)] {
            let (rows, coefficients) =
                masked_fixture(coefficient_exponent, MAX_ORDER + 1, MAX_BITS);
            let step = extreme_step(step_exponent);
            assert_eq!(source::stored_exponent(&step.re), Some(i64::from(step_exponent)));
            assert!(placeholder_rows_succeed(&step, &coefficients));
            let full = source::ExactSourceResidual::new(p, &rows, &center, &coefficients, 1)
                .unwrap()
                .defect_bounds(p, &step, None)
                .unwrap();
            let (masked, was_masked) = super::super::residual::placeholder_source(
                p, &rows, &active, &center, &coefficients, &step,
            )
            .unwrap();
            assert!(was_masked);
            let masked = masked.defect_bounds(p, &step, None).unwrap();
            assert!(full[1].is_finite() && full[1] > constant(0));
            assert!(masked[1].is_zero());
            assert!(full[0].is_finite());
            assert_eq!(masked[0].prec(), full[0].prec());
            assert_eq!(masked[0].serialize(), full[0].serialize());
        }
    }

    #[test]
    fn placeholders_outside_the_admitted_ranges_keep_the_full_construction() {
        let p = Precision { bits: 32 };
        let active = [true, false];
        let center = p.zero();
        let (rows, ordinary) = masked_fixture(1000, 12, 64);
        let (_, wide) = masked_fixture(1_000_001, 12, 64);
        let (_, long) = masked_fixture(1000, MAX_ORDER + 2, 64);
        let (_, deep) = masked_fixture(1000, 12, MAX_BITS + 1);
        let small = extreme_step(8);
        let cases = [
            (extreme_step(32_769), &ordinary),
            (extreme_step(-32_769), &ordinary),
            (small.clone(), &wide),
            (small.clone(), &long),
            (small.clone(), &deep),
        ];
        for (step, coefficients) in cases {
            assert!(!placeholder_rows_succeed(&step, coefficients));
            let (source, was_masked) = super::super::residual::placeholder_source(
                p, &rows, &active, &center, coefficients, &step,
            )
            .unwrap();
            assert!(!was_masked);
            // The placeholder residual is built in full, as before masking.
            let full = source::ExactSourceResidual::new(p, &rows, &center, coefficients, 1).unwrap();
            assert!(!source.residuals[1].coefficients().is_empty());
            for (a, b) in source.residuals.iter().zip(&full.residuals) {
                assert_eq!(a.coefficients().len(), b.coefficients().len());
                for (a, b) in a.coefficients().iter().zip(b.coefficients()) {
                    assert!(same_ball(a, b));
                }
            }
        }
        assert!(placeholder_rows_succeed(&small, &ordinary));
        let (source, was_masked) = super::super::residual::placeholder_source(
            p, &rows, &active, &center, &ordinary, &small,
        )
        .unwrap();
        assert!(was_masked && source.residuals[1].coefficients().is_empty());
    }
}
