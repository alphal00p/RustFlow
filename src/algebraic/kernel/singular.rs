//! Singular points of the connection on one straight line.
//!
//! Whether a singular polynomial vanishes on the closed segment is decided
//! exactly: both ends by evaluation, the interior by Sturm's theorem applied to
//! the square-free part of the greatest common divisor of the real and
//! imaginary parts of the restricted polynomial, all over the rationals. The
//! zeros themselves are needed only to choose steps. They are computed from
//! the square-free part over the Gaussian rationals in multiprecision and kept
//! at `ZERO_BITS` next to their binary64 images: a distance from a chart
//! center that binary64 cannot resolve, for a zero next to an end of the
//! segment or next to the real line, is recomputed from the exact center and
//! the multiprecision zero.
use super::*;

/// A Gaussian rational `re + i im`.
pub(super) type Gaussian = (Rational, Rational);

/// Bits at which the zeros are kept for distances below the binary64
/// resolution.
const ZERO_BITS: u32 = 256;

/// Distances below this fraction of `max(1, |zero|)` are recomputed in
/// multiprecision; above it the binary64 distance is accurate to `1e-6`.
const BINARY64_RESOLUTION: f64 = 1.0 / (1u64 << 30) as f64;

/// Singular parameters of one line, for step selection.
pub(super) struct Singularities {
    /// Binary64 images `(re, im)` of the zeros.
    pub(super) points: Vec<(f64, f64)>,
    /// The same zeros at `ZERO_BITS`.
    pub(super) precise: Vec<C>,
}

/// Minimum of two distances that keeps a NaN instead of dropping it.
fn nan_min(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else {
        a.min(b)
    }
}

impl Singularities {
    /// Distance from the exact chart center `center` to the nearest singular
    /// point; NaN if any account is NaN.
    pub(super) fn radius(&self, center: &Rational) -> f64 {
        let rounded = center.to_f64();
        let p = Precision { bits: ZERO_BITS };
        let mut precise_center = None;
        let mut nearest = f64::INFINITY;
        for (&(re, im), zero) in self.points.iter().zip(&self.precise) {
            let mut distance = (re - rounded).hypot(im);
            // Also when the binary64 distance is NaN.
            if !(distance > BINARY64_RESOLUTION * re.abs().max(rounded.abs()).max(1.0)) {
                let center = precise_center
                    .get_or_insert_with(|| Ring::rational(p, center, &Rational::zero()));
                distance = p.norm(&p.sub(zero, center)).to_f64();
            }
            nearest = nan_min(nearest, distance);
        }
        nearest
    }

    fn push(&mut self, zero: C) -> Result<()> {
        let (re, im) = (zero.re.to_f64(), zero.im.to_f64());
        if re.is_nan() || im.is_nan() {
            return Err(Error::Numerical(
                "singular point of the path is not a number".into(),
            ));
        }
        self.points.push((re, im));
        self.precise.push(zero);
        Ok(())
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

/// Quotient and remainder of `a` by `b`, whose leading coefficient is nonzero.
fn divide(a: &[Gaussian], b: &[Gaussian]) -> (Vec<Gaussian>, Vec<Gaussian>) {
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

/// Zeros of a restriction of degree three or more, or with complex
/// coefficients, from the checked numerical root finder. A line tangent to a
/// singular surface has repeated zeros, which the root finder may refuse; the
/// exact square-free part is then used instead. Zeros within `2^-20` of the
/// segment, whose distance to a chart center may need more than binary64, are
/// polished at `ZERO_BITS` or more.
fn numerical_zeros(line: &[Gaussian], variable: Symbol) -> Result<Vec<C>> {
    let attempt = |polynomial: &[Gaussian]| {
        let mut last = None;
        for bits in [128, 256, 512] {
            let q = Precision { bits };
            match crate::ode::polynomial_roots(q, &to_complex(q, polynomial), variable) {
                Ok(zeros) => return Ok((q, zeros)),
                Err(error) => last = Some(error),
            }
        }
        Err(last.unwrap_or_else(|| {
            Error::Numerical("singular points of the path are unresolved".into())
        }))
    };
    let (polynomial, (q, found)) = match attempt(line) {
        Ok(found) => (line.to_vec(), found),
        Err(error) => {
            let simple = square_free(line);
            if simple.len() == line.len() {
                return Err(error);
            }
            let found = attempt(&simple)?;
            (simple, found)
        }
    };
    let p = Precision {
        bits: q.bits.max(ZERO_BITS),
    };
    let near = 2.0_f64.powi(-20);
    let mut numeric = None;
    Ok(found
        .into_iter()
        .map(|zero| {
            let (re, im) = (zero.re.to_f64(), zero.im.to_f64());
            if im.abs() <= near && re >= -near && re <= 1.0 + near {
                let numeric = numeric.get_or_insert_with(|| to_complex(p, &polynomial));
                polished(p, numeric, p.round(&zero))
            } else {
                zero
            }
        })
        .collect())
}

/// Relative accuracy of the distance of a zero from the segment that
/// [`approximate_zeros`] must reach.
const DISTANCE_ACCURACY: f64 = 1e-7;

/// Zeros of a restriction of degree three or more in binary64 arithmetic,
/// where their distances from the segment `[0, 1]` need no more: `None` unless
/// every zero lies within [`DISTANCE_ACCURACY`] of its distance from the segment
/// of one of the returned numbers.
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
pub(super) fn approximate_zeros(line: &[Gaussian]) -> Option<Vec<C>> {
    if let Some(zeros) = binary64_zeros(line) {
        return Some(zeros);
    }
    let simple = square_free(line);
    if simple.len() == line.len() {
        return None;
    }
    if simple.len() == 2 {
        let zero = quotient_of(&simple[0], &simple[1]);
        let p = Precision { bits: ZERO_BITS };
        return Some(vec![Ring::rational(p, &-zero.0, &-zero.1)]);
    }
    binary64_zeros(&simple)
}

/// See [`approximate_zeros`].
fn binary64_zeros(line: &[Gaussian]) -> Option<Vec<C>> {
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
        let radius = degree as f64 * bound / separation * unit;
        let zero = C::new(
            Float::with_val(ZERO_BITS, zeros[i].0 * unit) + &origin.re,
            Float::with_val(ZERO_BITS, zeros[i].1 * unit),
        );
        let zero = p.round(&zero);
        let (re, im) = (zero.re.to_f64(), zero.im.to_f64());
        let distance = (re - re.clamp(0.0, 1.0)).hypot(im);
        // Also when any of them is not a number.
        if !(radius <= DISTANCE_ACCURACY * distance) {
            return None;
        }
        result.push(zero);
    }
    Some(result)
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
            precise: Vec::new(),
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
            let p = Precision { bits: ZERO_BITS };
            match (real, line.len()) {
                (true, 2) => {
                    // Exact rational zero: decide the segment test exactly.
                    let zero = -(&line[0].0 / &line[1].0);
                    if !zero.is_negative() && zero <= Rational::one() {
                        return Err(on_path());
                    }
                    zeros.push(Ring::rational(p, &zero, &Rational::zero()))?;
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
                    }
                    for zero in quadratic_zeros(p, &line, &discriminant)? {
                        zeros.push(zero)?;
                    }
                }
                _ => {
                    if vanishes_inside(&line) {
                        return Err(on_path());
                    }
                    let found = match approximate.then(|| approximate_zeros(&line)).flatten() {
                        Some(found) => found,
                        None => numerical_zeros(&line, variable)?,
                    };
                    for zero in found {
                        zeros.push(zero)?;
                    }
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
