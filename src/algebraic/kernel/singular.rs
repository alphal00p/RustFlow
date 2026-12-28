//! Singular points of the connection on one straight line.
//!
//! Whether a singular polynomial vanishes on the closed segment is decided
//! exactly: both ends by evaluation, the interior by Descartes' rule of signs
//! or by Sturm's theorem applied to the square-free part of the greatest
//! common divisor of the real and imaginary parts of the restricted
//! polynomial, all over the rationals. The zeros themselves choose the steps,
//! and a lower bound of the distance of the nearest one bounds the tails of
//! the letters that are polynomials along the segment (`PartTail::bound`).
//!
//! The zeros of linear restrictions, and the double zero of a real quadratic,
//! are exact Gaussian rationals. The others are approximated in
//! multiprecision: by the quadratic formula from the exact discriminant, or by
//! the checked numerical root finder, applied to the exact square-free part
//! only where it refuses the restriction itself (a line tangent to a singular
//! surface has repeated zeros). Where one of them lies next to the segment,
//! every zero of such a polynomial lies within an inclusion radius of one of
//! its approximations, from their Weierstrass corrections and the bounds of
//! their rounding; where a radius is not small next to the distance of its
//! approximation from the segment, the zeros are computed again at doubled
//! precision. The distance from a chart center is reduced by the inclusion
//! radius. Where binary64 cannot resolve it, for a
//! zero next to an end of the segment or next to the real line, it is
//! computed exactly from the exact center and the exact zero or
//! approximation, and rounded down.
use super::*;
use symbolica::domains::float::RoundingDirection;

/// A Gaussian rational `re + i im`.
pub(crate) type Gaussian = (Rational, Rational);

/// Bits at which the approximate zeros near the segment are kept at least.
const ZERO_BITS: u32 = 256;

/// Bits beyond which approximate zeros are not refined: a chart center
/// closer than `2^-1022` to a singular point is refused anyway (see
/// `Run::step`).
const MAX_ZERO_BITS: u32 = 2048;

/// The largest fraction of the distance of an approximate zero from the
/// segment that its inclusion radius may reach before the approximations of
/// its polynomial are refined.
const INCLUSION_FRACTION: f64 = 1.0 / (1u64 << 30) as f64;

/// Zeros within this fraction of `max(1, |zero|)` of the segment get
/// inclusion radii: only they can come closer to a chart center than the
/// binary64 resolution of the distance (see [`Singularities::radius`]).
const NEAR_SEGMENT: f64 = 1.0 / (1u64 << 20) as f64;

/// Distances below this fraction of `max(1, |zero|)` are computed exactly;
/// above it the binary64 distance is accurate to `1e-6`.
const BINARY64_RESOLUTION: f64 = 1.0 / (1u64 << 30) as f64;

/// Singular parameters of one line, for step selection and the tails of the
/// letters that are polynomials along the segment.
pub(super) struct Singularities {
    /// Binary64 images `(re, im)` of the zeros.
    pub(super) points: Vec<(f64, f64)>,
    /// The zeros as Gaussian rationals: exact where they are rational,
    /// otherwise the approximations whose images are `points`.
    zeros: Vec<Gaussian>,
    /// Upper bounds of the inclusion radii: every zero of a singular
    /// polynomial lies within `inclusion[i]` of one of the `zeros[i]` of that
    /// polynomial. Zero for exact zeros.
    inclusion: Vec<f64>,
}

/// Minimum of two distances that keeps a NaN instead of dropping it.
fn nan_min(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else {
        a.min(b)
    }
}

/// A lower bound in binary64 of the square root of a nonnegative rational;
/// below the binary64 normal range it may lose its relative accuracy, where
/// `Run::step` refuses a distance anyway.
fn sqrt_down(square: &Rational) -> f64 {
    if square.is_zero() {
        return 0.0;
    }
    let root = Float::from_rational_round(square, 128, RoundingDirection::Down)
        .sqrt()
        .to_f64();
    // The square root at 129 bits and its conversion each round to the
    // nearest: together less than `2^-52` above.
    root * (1.0 - 2.0 * f64::EPSILON)
}

/// An upper bound in binary64 of a nonnegative multiprecision number.
fn above_in_binary64(value: &Float) -> f64 {
    if value.is_zero() {
        return 0.0;
    }
    let rounded = value.to_f64();
    if rounded < f64::MIN_POSITIVE {
        return f64::MIN_POSITIVE;
    }
    // One rounding to the nearest, at most `2^-53` below.
    rounded * (1.0 + 2.0 * f64::EPSILON)
}

/// A lower bound of the distance from `zero` to the real segment `[0, 1]`.
fn segment_distance(zero: &Gaussian) -> f64 {
    let one = Rational::one();
    let gap = if zero.0.is_negative() {
        zero.0.clone()
    } else if zero.0 > one {
        &zero.0 - &one
    } else {
        Rational::zero()
    };
    sqrt_down(&(&(&gap * &gap) + &(&zero.1 * &zero.1)))
}

/// Upper bounds of the inclusion radii `n |W_i|` of distinct approximations
/// `z_i` of all `n` zeros of `line`, a polynomial of degree `n`, with at most
/// `bits` bits each, from the Weierstrass corrections
/// `W_i = line(z_i) / (a_n prod_{j != i} (z_i - z_j))`: every zero of `line`
/// lies within `n |W_i|` of some `z_i`. Lagrange interpolation at the `z_i`
/// gives `line(x) = a_n prod_j (x - z_j) (1 + sum_i W_i / (x - z_i))`, which
/// away from the `z_i` vanishes only where `sum_i |W_i| / |x - z_i| >= 1`.
///
/// The corrections are evaluated with 64 bits more than the approximations,
/// rounded to the nearest, and bounded with the a priori bounds of their
/// rounding: with the unit roundoff `u` and `gamma_m = m u / (1 - m u)`, a
/// complex product is within `2 sqrt(2) u` of the modulus of the exact one,
/// a sum or difference and a rounded coefficient within `u`, so Horner's
/// scheme is within `gamma_{4n+2} sum_k |a_k| |z|^k` of `line(z)`, and the
/// product within `gamma_{4n}` of its modulus. Infinite for coinciding
/// approximations.
fn inclusion_radii(line: &[Gaussian], zeros: &[C], bits: u32) -> Vec<f64> {
    use RoundingDirection::{Down, Up};
    let n = zeros.len();
    if line.len() != n + 1 {
        return vec![f64::INFINITY; n];
    }
    let prec = bits + 64;
    let p = Precision { bits: prec };
    let real = |value: usize| Float::with_val(prec, value as u64);
    let unit = Float::from_rational_round(
        &(&Rational::one() / &Rational::from(2).pow(u64::from(prec) - 1)),
        prec,
        Up,
    );
    let gamma = |m: usize| {
        let multiple = unit.mul_round(&real(m), prec, Up);
        multiple.div_round(&real(1).sub_round(&multiple, prec, Down), prec, Up)
    };
    let (value_slack, product_slack) = (gamma(4 * n + 2), gamma(4 * n));
    // `|re| + |im|`, at least the modulus, rounded up.
    let above = |re: &Float, im: &Float| re.norm().add_round(&im.norm(), prec, Up);
    let moduli = line
        .iter()
        .map(|(re, im)| {
            above(
                &Float::from_rational_round(&re.abs(), prec, Up),
                &Float::from_rational_round(&im.abs(), prec, Up),
            )
        })
        .collect::<Vec<_>>();
    let coefficients = to_complex(p, line);
    let points = zeros.iter().map(|zero| p.round(zero)).collect::<Vec<_>>();
    points
        .iter()
        .enumerate()
        .map(|(i, z)| {
            let value = coefficients
                .iter()
                .rev()
                .fold(p.zero(), |sum, c| p.add(&p.mul(&sum, z), c));
            let size = above(&z.re, &z.im);
            let reach = moduli.iter().rev().fold(real(0), |sum, modulus| {
                sum.mul_round(&size, prec, Up).add_round(modulus, prec, Up)
            });
            let numerator = above(&value.re, &value.im).add_round(
                &value_slack.mul_round(&reach, prec, Up),
                prec,
                Up,
            );
            let product = points
                .iter()
                .enumerate()
                .filter(|&(j, _)| j != i)
                .fold(coefficients[n].clone(), |product, (_, other)| {
                    p.mul(&product, &p.sub(z, other))
                });
            // `max(|re|, |im|)`, at most the modulus.
            let (re, im) = (product.re.norm(), product.im.norm());
            let largest = if re >= im { re } else { im };
            let denominator =
                largest.div_round(&real(1).add_round(&product_slack, prec, Up), prec, Down);
            if denominator.is_zero() || !numerator.is_finite() {
                return f64::INFINITY;
            }
            above_in_binary64(&numerator.mul_round(&real(n), prec, Up).div_round(
                &denominator,
                prec,
                Up,
            ))
        })
        .collect()
}

impl Singularities {
    /// A lower bound of the distance from the exact chart center `center` to
    /// the nearest singular point, up to the relative accuracy `1e-6` of a
    /// binary64 distance where that resolves it; NaN if any binary64 account
    /// is NaN.
    pub(super) fn radius(&self, center: &Rational) -> f64 {
        let rounded = center.to_f64();
        let mut nearest = f64::INFINITY;
        for ((&(re, im), zero), &inclusion) in
            self.points.iter().zip(&self.zeros).zip(&self.inclusion)
        {
            let mut distance = (re - rounded).hypot(im);
            // Also when the binary64 distance is NaN.
            if !(distance > BINARY64_RESOLUTION * re.abs().max(rounded.abs()).max(1.0)) {
                let gap = &zero.0 - center;
                distance = sqrt_down(&(&(&gap * &gap) + &(&zero.1 * &zero.1)));
            }
            let lower = if inclusion == 0.0 || distance.is_nan() {
                distance
            } else if inclusion < distance {
                (distance - inclusion) * (1.0 - f64::EPSILON)
            } else {
                0.0
            };
            nearest = nan_min(nearest, lower);
        }
        nearest
    }

    /// An exact zero.
    fn push_exact(&mut self, zero: Gaussian) {
        self.points.push((zero.0.to_f64(), zero.1.to_f64()));
        self.zeros.push(zero);
        self.inclusion.push(0.0);
    }

    /// A number from [`approximate_zeros`], with a bound of its inclusion
    /// radius. Away from the segment it keeps its binary64 distance, accurate
    /// to `1e-6` like those of the other zeros there.
    fn push_approximation(&mut self, zero: Gaussian, radius: f64) {
        let (re, im) = (zero.0.to_f64(), zero.1.to_f64());
        let distance = (re - re.clamp(0.0, 1.0)).hypot(im);
        let near = distance <= NEAR_SEGMENT * re.abs().max(im.abs()).max(1.0);
        self.points.push((re, im));
        self.zeros.push(zero);
        self.inclusion.push(if near { radius } else { 0.0 });
    }

    /// The approximations `zeros`, at `bits`, of all zeros of `line`, with
    /// their inclusion radii where one of them lies within `NEAR_SEGMENT` of
    /// the segment. While a radius exceeds `INCLUSION_FRACTION` of the
    /// distance of its approximation from the segment, the zeros are computed
    /// again by `solve` at doubled precision, up to `MAX_ZERO_BITS`; where that
    /// fails, the last radii are kept.
    fn push_approximations(
        &mut self,
        line: &[Gaussian],
        bits: u32,
        zeros: Vec<C>,
        solve: impl Fn(u32) -> Result<Vec<C>>,
    ) -> Result<()> {
        let not_a_number = || Error::Numerical("singular point of the path is not a number".into());
        let mut bits = bits;
        let mut zeros = zeros;
        loop {
            let exact = zeros
                .iter()
                .map(|z| Some((z.re.try_to_rational()?, z.im.try_to_rational()?)))
                .collect::<Option<Vec<_>>>()
                .ok_or_else(not_a_number)?;
            // The other zeros keep their binary64 distance, accurate to `1e-6`
            // like that of an exact zero there, which the margin of the tail
            // bounds covers.
            let near = zeros.iter().any(|z| {
                let (re, im) = (z.re.to_f64(), z.im.to_f64());
                let gap = if re < 0.0 {
                    re
                } else if re > 1.0 {
                    re - 1.0
                } else {
                    0.0
                };
                gap.hypot(im) <= NEAR_SEGMENT * re.abs().max(im.abs()).max(1.0)
            });
            let inclusion = if near {
                inclusion_radii(line, &zeros, bits)
            } else {
                vec![0.0; zeros.len()]
            };
            let resolved = !near
                || exact
                    .iter()
                    .zip(&inclusion)
                    .all(|(zero, &radius)| radius <= INCLUSION_FRACTION * segment_distance(zero));
            let refined = if resolved || bits >= MAX_ZERO_BITS {
                None
            } else {
                solve(2 * bits)
                    .ok()
                    .filter(|refined| refined.len() == zeros.len())
            };
            let Some(refined) = refined else {
                for (zero, radius) in exact.into_iter().zip(inclusion) {
                    let (re, im) = (zero.0.to_f64(), zero.1.to_f64());
                    if re.is_nan() || im.is_nan() {
                        return Err(not_a_number());
                    }
                    self.points.push((re, im));
                    self.zeros.push(zero);
                    self.inclusion.push(radius);
                }
                return Ok(());
            };
            bits *= 2;
            zeros = refined;
        }
    }
}

// ---------------------------------------------------------------------------
// Exact univariate polynomials, coefficients from the constant term upward
// ---------------------------------------------------------------------------

fn trim(mut a: Vec<Gaussian>) -> Vec<Gaussian> {
    while a.len() > 1 && Exact.is_zero(a.last().unwrap()) {
        a.pop();
    }
    a
}

fn is_zero_polynomial(a: &[Gaussian]) -> bool {
    a.iter().all(|c| Exact.is_zero(c))
}

/// `a / b` exactly, for `b != 0`.
pub(super) fn quotient_of(a: &Gaussian, b: &Gaussian) -> Gaussian {
    // a / b = a conj(b) / |b|^2
    let norm = &(&b.0 * &b.0) + &(&b.1 * &b.1);
    let product = Exact.mul(a, &(b.0.clone(), -b.1.clone()));
    (&product.0 / &norm, &product.1 / &norm)
}

fn derivative(a: &[Gaussian]) -> Vec<Gaussian> {
    if a.len() <= 1 {
        return vec![(Rational::zero(), Rational::zero())];
    }
    a.iter()
        .enumerate()
        .skip(1)
        .map(|(k, (re, im))| {
            let k = Rational::from(k as i64);
            (re * &k, im * &k)
        })
        .collect()
}

/// Quotient and remainder of `a` by `b`, which is not zero.
pub(super) fn divide(a: &[Gaussian], b: &[Gaussian]) -> (Vec<Gaussian>, Vec<Gaussian>) {
    let zero = || (Rational::zero(), Rational::zero());
    let b = trim(b.to_vec());
    let mut remainder = trim(a.to_vec());
    if remainder.len() < b.len() {
        return (vec![zero()], remainder);
    }
    let leading = b.last().unwrap().clone();
    let mut quotient = vec![zero(); remainder.len() - b.len() + 1];
    while remainder.len() >= b.len() && !is_zero_polynomial(&remainder) {
        let shift = remainder.len() - b.len();
        let factor = quotient_of(remainder.last().unwrap(), &leading);
        for (k, coefficient) in b.iter().enumerate() {
            let product = Exact.mul(&factor, coefficient);
            let target = &mut remainder[shift + k];
            target.0 = &target.0 - &product.0;
            target.1 = &target.1 - &product.1;
        }
        quotient[shift] = factor;
        // The leading coefficient is now exactly zero.
        remainder.pop();
        remainder = trim(remainder);
        if remainder.is_empty() {
            remainder.push(zero());
        }
    }
    (trim(quotient), remainder)
}

/// Monic greatest common divisor.
fn gcd(a: &[Gaussian], b: &[Gaussian]) -> Vec<Gaussian> {
    let (mut a, mut b) = (trim(a.to_vec()), trim(b.to_vec()));
    while !is_zero_polynomial(&b) {
        let (_, remainder) = divide(&a, &b);
        a = b;
        b = remainder;
    }
    let leading = a.last().unwrap().clone();
    if Exact.is_zero(&leading) {
        return a;
    }
    a.iter().map(|c| quotient_of(c, &leading)).collect()
}

/// The square-free part `a / gcd(a, a')`, with the zeros of `a` once each.
fn square_free(a: &[Gaussian]) -> Vec<Gaussian> {
    let common = gcd(a, &derivative(a));
    if common.len() <= 1 {
        return trim(a.to_vec());
    }
    divide(a, &common).0
}

fn value_at(a: &[Gaussian], x: &Rational) -> Rational {
    // Real coefficients only.
    a.iter()
        .rev()
        .fold(Rational::zero(), |sum, c| &(&sum * x) + &c.0)
}

/// Number of distinct real zeros in `(0, 1)` of a real square-free polynomial
/// that vanishes at neither end, by Sturm's theorem.
fn sturm_zeros_inside(a: &[Gaussian]) -> usize {
    let mut sequence = vec![trim(a.to_vec()), derivative(a)];
    loop {
        let last = &sequence[sequence.len() - 1];
        if last.len() <= 1 {
            break;
        }
        let (_, remainder) = divide(&sequence[sequence.len() - 2], last);
        if is_zero_polynomial(&remainder) {
            break;
        }
        sequence.push(remainder.into_iter().map(|(re, im)| (-re, -im)).collect());
    }
    let changes = |x: &Rational| {
        let mut count = 0_usize;
        let mut previous: Option<bool> = None;
        for polynomial in &sequence {
            let value = value_at(polynomial, x);
            if value.is_zero() {
                continue;
            }
            let negative = value.is_negative();
            if previous.is_some_and(|p| p != negative) {
                count += 1;
            }
            previous = Some(negative);
        }
        count
    };
    changes(&Rational::zero()).saturating_sub(changes(&Rational::one()))
}

/// Sign variations of the coefficients of `(1 + x)^n a(1 / (1 + x))`, whose
/// positive zeros are the images of the zeros of `a` in `(0, 1)`: by
/// Descartes' rule of signs `a` has no zero there when the count is zero and
/// exactly one when it is one.
fn interval_sign_variations(a: &[Gaussian]) -> usize {
    let reversed = a.iter().rev().cloned().collect::<Vec<_>>();
    let transformed = LinePolynomial(reversed).shifted(&Rational::one(), &Rational::one(), a.len());
    let mut variations = 0;
    let mut previous: Option<bool> = None;
    for (coefficient, _) in &transformed {
        if coefficient.is_zero() {
            continue;
        }
        let negative = coefficient.is_negative();
        if previous.is_some_and(|p| p != negative) {
            variations += 1;
        }
        previous = Some(negative);
    }
    variations
}

/// Whether the restriction `line` has a real zero in `(0, 1)`, exactly. A real
/// zero of a Gaussian polynomial is a common real zero of its real and
/// imaginary parts. Descartes' rule on `(0, 1)` decides most cases from one
/// exact Taylor shift; otherwise Sturm's theorem is applied to the
/// square-free part of the common divisor.
fn vanishes_inside(line: &[Gaussian]) -> bool {
    let real = line
        .iter()
        .map(|c| (c.0.clone(), Rational::zero()))
        .collect::<Vec<_>>();
    let imaginary = line
        .iter()
        .map(|c| (c.1.clone(), Rational::zero()))
        .collect::<Vec<_>>();
    let common = if is_zero_polynomial(&imaginary) {
        trim(real)
    } else {
        gcd(&real, &imaginary)
    };
    if common.len() <= 1 {
        return false;
    }
    match interval_sign_variations(&common) {
        0 => false,
        1 => true,
        _ => sturm_zeros_inside(&square_free(&common)) > 0,
    }
}

// ---------------------------------------------------------------------------
// Numerical zeros
// ---------------------------------------------------------------------------

fn to_complex(p: Precision, a: &[Gaussian]) -> Vec<C> {
    a.iter().map(|(re, im)| Ring::rational(p, re, im)).collect()
}

/// Zeros of the real quadratic `c0 + c1 z + c2 z^2` with the exact
/// discriminant `c1^2 - 4 c0 c2`, without cancellation: `q = -(c1 + s)/2` with
/// the square root `s` of the discriminant on the side of `c1`, then `q / c2`
/// and `c0 / q`. All in multiprecision, so no intermediate overflows binary64.
/// The discriminant is rounded once, from its exact value: recomputed from
/// rounded coefficients it can cancel to zero or change its sign for complex
/// zeros next to the real line, which would then appear real.
fn quadratic_zeros(p: Precision, a: &[Gaussian], discriminant: &Rational) -> Result<Vec<C>> {
    let c = to_complex(p, a);
    let mut root = if discriminant.is_zero() {
        p.zero()
    } else {
        principal_sqrt(p, &Ring::rational(p, discriminant, &Rational::zero()))?
    };
    // Re(conj(c1) s) >= 0 keeps |c1 + s| >= |c1 - s|.
    let alignment = c[1].re.clone() * root.re.clone() + c[1].im.clone() * root.im.clone();
    if alignment < p.real(0) {
        root = p.neg(&root);
    }
    let q = p.div(&p.add(&c[1], &root), &p.i(-2));
    if q == p.zero() {
        // c1 = 0 and a zero discriminant: a double zero at 0, which the
        // nonzero value at the start excludes.
        return Err(Error::Numerical(
            "degenerate quadratic singular polynomial".into(),
        ));
    }
    Ok(vec![p.div(&q, &c[2]), p.div(&c[0], &q)])
}

/// Newton corrections of a simple zero `z` of `a` at the precision of `p`,
/// starting from a zero of a lower precision. Corrections stop when they no
/// longer shrink.
fn polished(p: Precision, a: &[C], z: C) -> C {
    let mut z = z;
    let mut last = None;
    for _ in 0..8 {
        let mut value = p.zero();
        let mut slope = p.zero();
        for coefficient in a.iter().rev() {
            slope = p.add(&p.mul(&slope, &z), &value);
            value = p.add(&p.mul(&value, &z), coefficient);
        }
        if slope == p.zero() {
            break;
        }
        let correction = p.div(&value, &slope);
        let size = p.norm(&correction);
        if last
            .as_ref()
            .is_some_and(|previous: &Float| size >= *previous)
        {
            break;
        }
        z = p.sub(&z, &correction);
        if size <= p.norm(&z) * p.tolerance(p.bits * 3 / 10) {
            break;
        }
        last = Some(size);
    }
    z
}

/// The zeros of `polynomial` from the checked numerical root finder at
/// `bits`, those within `2^-20` of the segment, whose distance to a chart
/// center may need more than binary64, polished at `ZERO_BITS` or more.
fn solved(polynomial: &[Gaussian], variable: Symbol, bits: u32) -> Result<Vec<C>> {
    let q = Precision { bits };
    let found = crate::ode::polynomial_roots(q, &to_complex(q, polynomial), variable)?;
    let p = Precision {
        bits: bits.max(ZERO_BITS),
    };
    let near = 2.0_f64.powi(-20);
    let mut numeric = None;
    Ok(found
        .into_iter()
        .map(|zero| {
            let (re, im) = (zero.re.to_f64(), zero.im.to_f64());
            if im.abs() <= near && re >= -near && re <= 1.0 + near {
                let numeric = numeric.get_or_insert_with(|| to_complex(p, polynomial));
                polished(p, numeric, p.round(&zero))
            } else {
                zero
            }
        })
        .collect())
}

/// Zeros of a restriction of degree three or more, or of a quadratic with
/// complex coefficients, from the checked numerical root finder (see
/// [`solved`]): the polynomial whose zeros they are, the precision and the
/// zeros. A line tangent to a singular surface has repeated zeros, which the
/// root finder may refuse; the exact square-free part, with the same zeros,
/// is then used instead.
fn numerical_zeros(line: &[Gaussian], variable: Symbol) -> Result<(Vec<Gaussian>, u32, Vec<C>)> {
    let attempt = |polynomial: &[Gaussian]| {
        let mut last = None;
        for bits in [128, 256, 512] {
            match solved(polynomial, variable, bits) {
                Ok(zeros) => return Ok((bits.max(ZERO_BITS), zeros)),
                Err(error) => last = Some(error),
            }
        }
        Err(last.unwrap_or_else(|| {
            Error::Numerical("singular points of the path are unresolved".into())
        }))
    };
    match attempt(line) {
        Ok((bits, zeros)) => Ok((line.to_vec(), bits, zeros)),
        Err(error) => {
            let simple = square_free(line);
            if simple.len() == line.len() {
                return Err(error);
            }
            let (bits, zeros) = attempt(&simple)?;
            Ok((simple, bits, zeros))
        }
    }
}

/// Relative accuracy of the distance of a zero from the segment that
/// [`approximate_zeros`] must reach.
const DISTANCE_ACCURACY: f64 = 1e-7;

/// Zeros of a restriction of degree three or more in binary64 arithmetic,
/// where their distances from the segment `[0, 1]` need no more, with bounds of
/// their inclusion radii: `None` unless every zero lies within
/// [`DISTANCE_ACCURACY`] of its distance from the segment of one of the
/// returned numbers.
///
/// A line through a region where all invariants are much larger than a mass
/// meets many singular surfaces next to the point where the invariants
/// vanish: the zeros of one polynomial then lie close to each other and far
/// from the segment. The polynomial is moved exactly to the mean of its zeros
/// and scaled by a bound of their distances from it, which spreads such a group
/// over the unit disk, and solved there by Aberth's iteration. The zeros of a
/// polynomial of degree `n` lie in the union of the disks of radius
/// `n |p(z_i)| / |a_n prod_(j != i) (z_i - z_j)|` around any distinct numbers
/// `z_i`; the disks, with the rounding of `p(z_i)`, decide. Where they do not,
/// repeated zeros may be the reason (a line through a singular point of the
/// surface): the exact square-free part is tried then.
pub(super) fn approximate_zeros(line: &[Gaussian]) -> Option<Vec<(Gaussian, f64)>> {
    if let Some(zeros) = binary64_zeros(line) {
        return Some(zeros);
    }
    let simple = square_free(line);
    if simple.len() == line.len() {
        return None;
    }
    if simple.len() == 2 {
        let zero = quotient_of(&simple[0], &simple[1]);
        return Some(vec![((-zero.0, -zero.1), 0.0)]);
    }
    binary64_zeros(&simple)
}

/// See [`approximate_zeros`].
fn binary64_zeros(line: &[Gaussian]) -> Option<Vec<(Gaussian, f64)>> {
    // Also when any of them is not a number.
    let small = |zero: &Approximation| zero.radius <= DISTANCE_ACCURACY * zero.distance;
    let zeros = binary64_iteration(line)?;
    zeros
        .iter()
        .all(small)
        .then(|| zeros.into_iter().map(|z| (z.zero, z.radius)).collect())
}

/// A number next to a zero of a polynomial.
struct Approximation {
    zero: Gaussian,
    /// Radius of its disk, see [`approximate_zeros`].
    radius: f64,
    /// Its distance from the closest other one.
    nearest: f64,
    /// Its distance from the segment `[0, 1]`.
    distance: f64,
}

/// Aberth's iteration in binary64 arithmetic, whatever its disks are.
fn binary64_iteration(line: &[Gaussian]) -> Option<Vec<Approximation>> {
    type Pair = (f64, f64);
    let add = |a: Pair, b: Pair| (a.0 + b.0, a.1 + b.1);
    let sub = |a: Pair, b: Pair| (a.0 - b.0, a.1 - b.1);
    let mul = |a: Pair, b: Pair| (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0);
    let modulus = |a: Pair| a.0.hypot(a.1);
    let div = |a: Pair, b: Pair| {
        let norm = b.0 * b.0 + b.1 * b.1;
        let product = mul(a, (b.0, -b.1));
        (product.0 / norm, product.1 / norm)
    };
    let degree = line.len() - 1;
    // The mean of the zeros, rounded to a short binary number: the shift by
    // it is exact.
    let leading = &line[degree];
    let mean = quotient_of(&line[degree - 1], leading);
    let mean = -(&mean.0 / &Rational::from(degree as i64));
    let mean = Rational::try_from(mean.to_f64()).ok()?;
    let shifted = LinePolynomial(line.to_vec()).shifted(&mean, &Rational::one(), line.len());
    // Bound of the moduli of the zeros (Fujiwara), as a power of two.
    let ratio = |c: &Gaussian| {
        let value = quotient_of(c, leading);
        (value.0.to_f64(), value.1.to_f64())
    };
    let mut exponent = i32::MIN;
    for (power, coefficient) in shifted[..degree].iter().enumerate() {
        if Exact.is_zero(coefficient) {
            continue;
        }
        // The size of the exact quotient, also beyond the binary64 range.
        let quotient = quotient_of(coefficient, leading);
        let bits = |x: &Rational| {
            if x.is_zero() {
                i64::MIN
            } else {
                x.numerator_ref().significant_bits() as i64
                    - x.denominator_ref().significant_bits() as i64
                    + 1
            }
        };
        let size = bits(&quotient.0).max(bits(&quotient.1)) + 1;
        let n = (degree - power) as i64;
        exponent = exponent.max((size.div_euclid(n) + 2) as i32);
    }
    if exponent == i32::MIN || exponent.abs() > 500 {
        return None;
    }
    let scale = Rational::try_from(power_of_two(exponent)).ok()?;
    let mut power = Rational::one();
    let mut coefficients = Vec::with_capacity(line.len());
    for coefficient in shifted.iter().rev() {
        // a_(n - k) scale^-k / a_n
        coefficients.push(ratio(&(&coefficient.0 / &power, &coefficient.1 / &power)));
        power = &power * &scale;
    }
    coefficients.reverse();
    let evaluate = |z: Pair| {
        let mut value = (0.0, 0.0);
        let mut slope = (0.0, 0.0);
        let mut size = 0.0;
        for &c in coefficients.iter().rev() {
            slope = add(mul(slope, z), value);
            value = add(mul(value, z), c);
            size = size * modulus(z) + modulus(c);
        }
        (value, slope, size)
    };
    // Aberth's iteration from points of a circle without symmetry.
    let mut zeros = (0..degree)
        .map(|k| {
            let angle = 0.7 + std::f64::consts::TAU * (k as f64 + 0.25) / degree as f64;
            (0.6 * angle.cos(), 0.6 * angle.sin())
        })
        .collect::<Vec<Pair>>();
    for _ in 0..200 {
        let mut change = 0.0_f64;
        for i in 0..degree {
            let (value, slope, size) = evaluate(zeros[i]);
            if modulus(value) <= 4.0 * f64::EPSILON * size {
                continue;
            }
            let newton = div(value, slope);
            let mut attraction = (0.0, 0.0);
            for j in (0..degree).filter(|&j| j != i) {
                attraction = add(attraction, div((1.0, 0.0), sub(zeros[i], zeros[j])));
            }
            let step = div(newton, sub((1.0, 0.0), mul(newton, attraction)));
            if !step.0.is_finite() || !step.1.is_finite() {
                return None;
            }
            zeros[i] = sub(zeros[i], step);
            change = change.max(modulus(step));
        }
        if change <= 1e-15 {
            break;
        }
    }
    let p = Precision { bits: ZERO_BITS };
    let unit = power_of_two(exponent);
    let origin = Ring::rational(p, &mean, &Rational::zero());
    let mut result = Vec::with_capacity(degree);
    for i in 0..degree {
        let (value, _, size) = evaluate(zeros[i]);
        let bound = modulus(value) + 16.0 * degree as f64 * f64::EPSILON * size;
        let separation = (0..degree)
            .filter(|&j| j != i)
            .map(|j| modulus(sub(zeros[i], zeros[j])))
            .product::<f64>();
        // With the rounding of the radius itself.
        let radius = degree as f64 * bound / separation * unit * (1.0 + 1e-9);
        let zero = C::new(
            Float::with_val(ZERO_BITS, zeros[i].0 * unit) + &origin.re,
            Float::with_val(ZERO_BITS, zeros[i].1 * unit),
        );
        let zero = p.round(&zero);
        let (re, im) = (zero.re.to_f64(), zero.im.to_f64());
        let distance = (re - re.clamp(0.0, 1.0)).hypot(im);
        let nearest = (0..degree)
            .filter(|&j| j != i)
            .map(|j| modulus(sub(zeros[i], zeros[j])))
            .fold(f64::INFINITY, f64::min);
        let nearest = nearest * unit;
        let zero = (zero.re.try_to_rational()?, zero.im.try_to_rational()?);
        result.push(Approximation {
            zero,
            radius,
            nearest,
            distance,
        });
    }
    Some(result)
}

/// The zeros of a polynomial without repeated ones by Aberth's iteration at `bits`
/// from the numbers that binary64 arithmetic reaches, `None` unless the disks of
/// [`approximate_zeros`] prove every zero to a third of the bits of its distance from
/// the closest other one.
#[cfg(feature = "native")]
fn long_zeros(line: &[Gaussian], bits: u32) -> Option<Vec<C>> {
    let p = Precision { bits };
    let a = to_complex(p, line);
    let degree = a.len() - 1;
    let mut zeros = binary64_iteration(line)?
        .iter()
        .map(|z| Ring::rational(p, &z.zero.0, &z.zero.1))
        .collect::<Vec<C>>();
    let one = p.i(1);
    let power = |n: u32| p.powi(&p.i(2), -i64::from(n)).re;
    let (unit, small) = (power(bits), power(bits / 3));
    for _ in 0..60 {
        let mut proved = true;
        for i in 0..degree {
            let z = zeros[i].clone();
            let distances = (0..degree)
                .filter(|&j| j != i)
                .map(|j| p.sub(&z, &zeros[j]))
                .collect::<Vec<_>>();
            if distances.iter().any(|d| *d == p.zero()) {
                return None;
            }
            let length = p.norm(&z);
            let (mut value, mut slope, mut size) = (p.zero(), p.zero(), p.real(0));
            for coefficient in a.iter().rev() {
                slope = p.add(&p.mul(&slope, &z), &value);
                value = p.add(&p.mul(&value, &z), coefficient);
                size = size * &length + p.norm(coefficient);
            }
            let moduli = distances.iter().map(|d| p.norm(d)).collect::<Vec<_>>();
            let mut radius = p.norm(&value) + size * &unit * p.real(16 * degree as i64);
            radius = radius * p.real(degree as i64) / p.norm(&a[degree]);
            for modulus in &moduli {
                radius /= modulus;
            }
            let nearest = moduli
                .into_iter()
                .reduce(|a, b| if a < b { a } else { b })?;
            if radius <= nearest * &small {
                continue;
            }
            proved = false;
            let attraction = distances
                .iter()
                .fold(p.zero(), |sum, d| p.add(&sum, &p.div(&one, d)));
            // p / (p' - p sum 1 / (z - z_j))
            let below = p.sub(&slope, &p.mul(&value, &attraction));
            if below == p.zero() {
                return None;
            }
            zeros[i] = p.sub(&z, &p.div(&value, &below));
        }
        if proved {
            return Some(zeros);
        }
    }
    None
}

impl Singularities {
    /// Zeros in the line parameter of the restrictions of all singular
    /// polynomials of a `connection`, as errors call it. A zero on the closed
    /// segment `[0, 1]` rejects the path; that decision is exact. With
    /// `approximate`, zeros whose distances from the segment binary64 arithmetic
    /// resolves are not refined further.
    pub(super) fn of_lines(
        connection: &str,
        lines: impl Iterator<Item = Vec<Gaussian>>,
        approximate: bool,
        context: &RunContext,
    ) -> Result<Self> {
        let variable = symbol!("symbolica_amflow::canonical_kernel_parameter");
        let on_path = || {
            Error::Unsupported(format!(
                "straight path meets a singular point of the {connection}; use explicit prescribed physical transport"
            ))
        };
        let mut zeros = Singularities {
            points: Vec::new(),
            zeros: Vec::new(),
            inclusion: Vec::new(),
        };
        for line in lines {
            context.cancellation.check()?;
            let line = trim(line);
            if line.len() == 1 && Exact.is_zero(&line[0]) {
                return Err(Error::InvalidInput(format!(
                    "straight path lies identically on a singular surface of the {connection}"
                )));
            }
            // Both ends are tested exactly: the start is the constant term and
            // the destination the sum of all coefficients.
            let at_destination = line.iter().fold(Exact.zero(), |sum, coefficient| {
                Exact.add(&sum, coefficient)
            });
            if Exact.is_zero(&line[0]) || Exact.is_zero(&at_destination) {
                return Err(on_path());
            }
            if line.len() == 1 {
                continue;
            }
            let real = line.iter().all(|c| c.1.is_zero());
            match (real, line.len()) {
                (_, 2) => {
                    // Exact Gaussian rational zero: decide the segment test
                    // exactly.
                    let zero = quotient_of(&line[0], &line[1]);
                    let zero = (-zero.0, -zero.1);
                    if zero.1.is_zero() && !zero.0.is_negative() && zero.0 <= Rational::one() {
                        return Err(on_path());
                    }
                    zeros.push_exact(zero);
                }
                (true, 3) => {
                    // Real quadratic: its discriminant and its values at both
                    // ends decide the segment test exactly.
                    let (c, b, a) = (&line[0].0, &line[1].0, &line[2].0);
                    let discriminant = &(b * b) - &(&Rational::from(4) * &(a * c));
                    if !discriminant.is_negative() {
                        // The ends are nonzero. A sign change brackets one
                        // zero; otherwise both zeros lie inside exactly when
                        // the vertex does and the ends have the sign of `a`.
                        let vertex = -(b / &(&Rational::from(2) * a));
                        let vertex_inside = !vertex.is_negative() && vertex <= Rational::one();
                        if c.is_negative() != at_destination.0.is_negative()
                            || (vertex_inside && c.is_negative() == a.is_negative())
                        {
                            return Err(on_path());
                        }
                        if discriminant.is_zero() {
                            // A double zero at the vertex, exactly.
                            zeros.push_exact((vertex.clone(), Rational::zero()));
                            zeros.push_exact((vertex, Rational::zero()));
                            continue;
                        }
                    }
                    let solve = |bits| quadratic_zeros(Precision { bits }, &line, &discriminant);
                    zeros.push_approximations(&line, ZERO_BITS, solve(ZERO_BITS)?, solve)?;
                }
                _ => {
                    if vanishes_inside(&line) {
                        return Err(on_path());
                    }
                    if let Some(found) = approximate.then(|| approximate_zeros(&line)).flatten() {
                        for (zero, radius) in found {
                            zeros.push_approximation(zero, radius);
                        }
                        continue;
                    }
                    let (polynomial, bits, found) = numerical_zeros(&line, variable)?;
                    zeros.push_approximations(&polynomial, bits, found, |bits| {
                        solved(&polynomial, variable, bits)
                    })?;
                }
            }
        }
        Ok(zeros)
    }
}

impl CanonicalKernel {
    /// Zeros in the line parameter of every singular polynomial. A zero on the
    /// closed segment rejects the path; that decision is exact.
    pub(super) fn singularities(
        &self,
        start: &[Rational],
        direction: &[Rational],
        context: &RunContext,
    ) -> Result<Singularities> {
        let exact_start = start
            .iter()
            .map(|x| (x.clone(), Rational::zero()))
            .collect::<Vec<_>>();
        let exact_direction = direction
            .iter()
            .map(|x| (x.clone(), Rational::zero()))
            .collect::<Vec<_>>();
        let powers = linear_powers(
            Exact,
            &exact_start,
            &exact_direction,
            &self.max_exponents,
            usize::MAX - 1,
        );
        let lines = self.singular.iter().map(|polynomial| {
            let coefficients = polynomial
                .groups
                .iter()
                .flat_map(|group| &group.terms)
                .map(|term| {
                    (
                        (term.re.clone(), term.im.clone()),
                        term.exponents.as_slice(),
                    )
                })
                .collect::<Vec<_>>();
            exact_line_polynomial(coefficients.iter().map(|(c, e)| (c, *e)), &powers)
        });
        Singularities::of_lines("canonical connection", lines, false, context)
    }
}

/// Binary64 images of the zeros of one polynomial on a line with the parameter
/// `x`, from its exact Gaussian rational coefficients of ascending powers. A
/// zero on the closed segment `[0, 1]` is an error that names the `surface`;
/// that decision is exact.
#[cfg(feature = "native")]
pub(crate) fn segment_zeros(
    surface: &str,
    line: Vec<Gaussian>,
    context: &RunContext,
) -> Result<Vec<(f64, f64)>> {
    Ok(Singularities::of_lines(surface, std::iter::once(line), true, context)?.points)
}

/// Zeros of irreducible factors by their coefficients.
#[cfg(feature = "native")]
pub(crate) type KnownZeros = std::collections::HashMap<Vec<Gaussian>, Vec<Gaussian>>;

/// Zeros of [`line_zeros`] closer than this to the segment are polished.
#[cfg(feature = "native")]
const POLISHED_DISTANCE: f64 = 0.25;

/// Bits at which they are polished.
#[cfg(feature = "native")]
const POLISHED_BITS: u32 = 2048;

/// The zeros of one polynomial from its exact coefficients of ascending powers, every
/// zero once with its multiplicity, those near the segment `[0, 1]` to more than 1200
/// bits; zeros on the segment are allowed. `None` if the root finder does not resolve
/// them. Factors that several polynomials share are solved once: `known` keeps them.
#[cfg(feature = "native")]
pub(crate) fn line_zeros(
    line: Vec<Gaussian>,
    known: &mut KnownZeros,
) -> Option<Vec<(Gaussian, usize)>> {
    let line = trim(line);
    if line.len() < 2 {
        return Some(Vec::new());
    }
    if line.len() == 2 {
        let zero = quotient_of(&line[0], &line[1]);
        return Some(vec![((-zero.0, -zero.1), 1)]);
    }
    if let Some(zeros) = separate_zeros(&line) {
        let zeros = near_ones_polished(&line, zeros)?;
        return Some(zeros.into_iter().map(|zero| (zero, 1)).collect());
    }
    // A zero next to the segment: the exact factors have simple zeros, and most of
    // them are far away again.
    let variable = symbol!("symbolica_amflow::canonical_kernel_parameter");
    let exact = |zeros: Vec<C>| {
        zeros
            .into_iter()
            .map(|zero| Some((zero.re.try_to_rational()?, zero.im.try_to_rational()?)))
            .collect::<Option<Vec<_>>>()
    };
    let mut result = Vec::new();
    for (factor, multiplicity) in rational_factors(&line, variable) {
        let mut add = |zeros: &[Gaussian]| {
            result.extend(zeros.iter().map(|zero| (zero.clone(), multiplicity)));
        };
        if factor.len() == 2 {
            let zero = quotient_of(&factor[0], &factor[1]);
            add(&[(-zero.0, -zero.1)]);
            continue;
        }
        if let Some(zeros) = known.get(&factor) {
            add(zeros);
            continue;
        }
        let zeros = if let Some(zeros) = separate_zeros(&factor) {
            zeros
        } else {
            // Two zeros close to each other next to the segment need many bits.
            let zeros = [512, 1024, 2048]
                .into_iter()
                .find_map(|bits| long_zeros(&factor, bits))
                .or_else(|| {
                    [512, 1024, 2048]
                        .into_iter()
                        .find_map(|bits| solved(&factor, variable, bits).ok())
                })?;
            exact(zeros)?
        };
        let zeros = near_ones_polished(&factor, zeros)?;
        add(&zeros);
        known.insert(factor, zeros);
    }
    Some(result)
}

/// The zeros of a polynomial from binary64 arithmetic, if those near the segment are
/// isolated and the others good to a small fraction of their distance from it.
#[cfg(feature = "native")]
fn separate_zeros(line: &[Gaussian]) -> Option<Vec<Gaussian>> {
    let zeros = binary64_iteration(line)?;
    let good = |z: &Approximation| {
        z.radius
            <= if z.distance > POLISHED_DISTANCE {
                DISTANCE_ACCURACY * z.distance
            } else {
                1e-3 * z.nearest
            }
    };
    let all = zeros.iter().all(good);
    all.then(|| zeros.into_iter().map(|z| z.zero).collect())
}

/// These zeros of `line`, those near the segment after Newton's iteration. They are simple.
#[cfg(feature = "native")]
fn near_ones_polished(line: &[Gaussian], zeros: Vec<Gaussian>) -> Option<Vec<Gaussian>> {
    let p = Precision {
        bits: POLISHED_BITS,
    };
    let mut numeric = None;
    let polish = |zero: Gaussian| {
        if segment_distance(&zero) > POLISHED_DISTANCE {
            return Some(zero);
        }
        let numeric = numeric.get_or_insert_with(|| to_complex(p, line));
        // The first run can end where one more step matters for two zeros close to each
        // other.
        let zero = polished(p, numeric, Ring::rational(p, &zero.0, &zero.1));
        let zero = polished(p, numeric, zero);
        Some((zero.re.try_to_rational()?, zero.im.try_to_rational()?))
    };
    zeros.into_iter().map(polish).collect()
}

/// Polynomials with simple zeros that together are those of `line`, and their
/// multiplicities there: its irreducible factors over the rationals if it is real,
/// otherwise its square-free part, for which the largest multiplicity is given.
#[cfg(feature = "native")]
fn rational_factors(line: &[Gaussian], variable: Symbol) -> Vec<(Vec<Gaussian>, usize)> {
    use symbolica::poly::factor::Factorize;
    let real = line.iter().all(|c| c.1.is_zero());
    let polynomial = real.then(|| {
        let sum = line
            .iter()
            .enumerate()
            .fold(Atom::new(), |sum, (power, c)| {
                sum + Atom::num(c.0.clone()) * Atom::var(variable).pow(power as i64)
            });
        sum.try_to_rational_polynomial::<_, _, u16>(
            &Q,
            &Z,
            None::<std::sync::Arc<Vec<PolyVariable>>>,
        )
    });
    let Some(Ok(polynomial)) = polynomial else {
        let mut multiplicity = 1;
        let mut common = gcd(line, &derivative(line));
        while common.len() > 1 {
            multiplicity += 1;
            common = gcd(&common, &derivative(&common));
        }
        return vec![(square_free(line), multiplicity)];
    };
    polynomial
        .numerator
        .factor()
        .into_iter()
        .filter(|(factor, _)| !factor.is_constant())
        .map(|(factor, multiplicity)| {
            let mut coefficients = vec![(Rational::zero(), Rational::zero()); line.len()];
            for term in &factor {
                coefficients[term.exponents[0] as usize].0 =
                    Rational::from(term.coefficient.clone());
            }
            (trim(coefficients), multiplicity)
        })
        .collect()
}
