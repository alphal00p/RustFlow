//! Singular points of the connection on one straight line.
//!
//! Whether a singular polynomial vanishes on the closed segment is decided
//! exactly: both ends by evaluation, the interior by Sturm's theorem applied to
//! the square-free part of the greatest common divisor of the real and
//! imaginary parts of the restricted polynomial, all over the rationals. The
//! zeros themselves choose the steps, and the distance of the nearest one
//! bounds the tails of the letters that are polynomials along the segment
//! (`PartTail::bound`, with a margin for its relative accuracy `1e-6`). They
//! are computed from the square-free part over the Gaussian rationals in
//! multiprecision and kept
//! at `ZERO_BITS` next to their binary64 images: a distance from a chart
//! center that binary64 cannot resolve, for a zero next to an end of the
//! segment or next to the real line, is recomputed from the exact center and
//! the multiprecision zero.
use super::*;

/// A Gaussian rational `re + i im`.
type Gaussian = (Rational, Rational);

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
        let variable = symbol!("symbolica_amflow::canonical_kernel_parameter");
        let on_path = || {
            Error::Unsupported(
                "straight path meets a singular point of the canonical connection; use explicit prescribed physical transport".into(),
            )
        };
        let mut zeros = Singularities {
            points: Vec::new(),
            precise: Vec::new(),
        };
        for polynomial in &self.singular {
            context.cancellation.check()?;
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
            let line = trim(exact_line_polynomial(
                coefficients.iter().map(|(c, e)| (c, *e)),
                &powers,
            ));
            if line.len() == 1 && Exact.is_zero(&line[0]) {
                return Err(Error::InvalidInput(
                    "straight path lies identically on a singular surface of the canonical connection".into(),
                ));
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
                    for zero in numerical_zeros(&line, variable)? {
                        zeros.push(zero)?;
                    }
                }
            }
        }
        Ok(zeros)
    }
}
