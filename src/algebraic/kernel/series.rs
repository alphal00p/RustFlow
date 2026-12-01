//! Numerical tables of the exact data, series on a line and exact
//! restrictions of root-free polynomials to one segment.
use super::*;

// ---------------------------------------------------------------------------
// Numerical images of the exact data
// ---------------------------------------------------------------------------

pub(super) struct NumericTerm<N> {
    pub(super) coefficient: N,
    pub(super) magnitude: f64,
    pub(super) exponents: Vec<u16>,
}
pub(super) struct NumericGroup<N> {
    pub(super) pattern: usize,
    pub(super) terms: Vec<NumericTerm<N>>,
}
pub(super) struct NumericPolynomial<N> {
    pub(super) groups: Vec<NumericGroup<N>>,
}
pub(super) struct NumericFraction<N> {
    pub(super) numerator: NumericPolynomial<N>,
    pub(super) denominator: Option<NumericPolynomial<N>>,
}

/// Exact constants rounded once to one arithmetic. Radicands and root-free
/// letter parts are not needed here: they are restricted exactly to each
/// segment.
pub(super) struct Tables<A: Arithmetic> {
    pub(super) letters: Vec<NumericFraction<A::Number>>,
    /// For every entry: its letters with their rounded constants and moduli,
    /// the latter with a wide exponent: an MPFR constant may lie beyond the
    /// binary64 range while its products with the letters do not.
    pub(super) constants: Vec<Vec<(usize, A::Number, Wide)>>,
    /// For every letter: the smallest modulus of a constant it enters with.
    pub(super) smallest_constants: Vec<f64>,
    /// For every letter: the largest modulus of a constant it enters with.
    pub(super) largest_constants: Vec<f64>,
}

// The cached double-double tables hold plain `f64` pairs.
impl std::fmt::Debug for Tables<DoubleDouble> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Tables")
            .field("letters", &self.letters.len())
            .finish()
    }
}

/// Modulus of an exact constant for the error accounts, at least
/// `f64::MIN_POSITIVE` when the constant is nonzero.
pub(super) fn modulus(re: &Rational, im: &Rational) -> f64 {
    let modulus = re.to_f64().hypot(im.to_f64());
    if modulus < f64::MIN_POSITIVE && !(re.is_zero() && im.is_zero()) {
        f64::MIN_POSITIVE
    } else {
        modulus
    }
}

/// [`modulus`] with a wide exponent: beyond the binary64 normal range from a
/// 64-bit MPFR modulus, otherwise the same number.
pub(super) fn wide_modulus(re: &Rational, im: &Rational) -> Wide {
    let modulus = modulus(re, im);
    if modulus == 0.0 || (modulus.is_finite() && modulus > f64::MIN_POSITIVE) {
        return Wide::from(modulus);
    }
    let p = Precision { bits: 64 };
    Arithmetic::wide_magnitude(p, &Ring::rational(p, re, im))
}

impl<A: Arithmetic> Tables<A> {
    pub(super) fn polynomial(ar: A, source: &Polynomial) -> NumericPolynomial<A::Number> {
        NumericPolynomial {
            groups: source
                .groups
                .iter()
                .map(|group| NumericGroup {
                    pattern: group.pattern,
                    terms: group
                        .terms
                        .iter()
                        .map(|term| NumericTerm {
                            coefficient: ar.rational(&term.re, &term.im),
                            magnitude: modulus(&term.re, &term.im),
                            exponents: term.exponents.clone(),
                        })
                        .collect(),
                })
                .collect(),
        }
    }
    pub(super) fn fraction(ar: A, source: &Fraction) -> NumericFraction<A::Number> {
        NumericFraction {
            numerator: Self::polynomial(ar, &source.numerator),
            denominator: source
                .denominator
                .as_ref()
                .map(|denominator| Self::polynomial(ar, denominator)),
        }
    }
    pub(super) fn new(ar: A, kernel: &CanonicalKernel) -> Self {
        let mut smallest_constants = vec![f64::INFINITY; kernel.letters.len()];
        let mut largest_constants = vec![0.0_f64; kernel.letters.len()];
        for (letter, re, im) in kernel.entries.iter().flat_map(|entry| &entry.letters) {
            let modulus = modulus(re, im);
            smallest_constants[*letter] = smallest_constants[*letter].min(modulus);
            largest_constants[*letter] = largest_constants[*letter].max(modulus);
        }
        Self {
            letters: kernel
                .letters
                .iter()
                .map(|f| Self::fraction(ar, f))
                .collect(),
            constants: kernel
                .entries
                .iter()
                .map(|entry| {
                    entry
                        .letters
                        .iter()
                        .map(|(letter, re, im)| {
                            (*letter, ar.rational(re, im), wide_modulus(re, im))
                        })
                        .collect()
                })
                .collect(),
            smallest_constants,
            largest_constants,
        }
    }
}

// ---------------------------------------------------------------------------
// Series on a line
// ---------------------------------------------------------------------------

/// Coefficients of `(center_j + l direction_j)^e` for every variable and every
/// power that occurs, truncated after `order`.
pub(super) fn linear_powers<R: Ring>(
    ring: R,
    center: &[R::Number],
    direction: &[R::Number],
    max_exponents: &[u16],
    order: usize,
) -> Vec<Vec<Vec<R::Number>>> {
    center
        .iter()
        .zip(direction)
        .zip(max_exponents)
        .map(|((c, d), &max)| {
            let stationary = ring.is_zero(d);
            let mut powers = vec![vec![ring.one()]];
            for e in 1..=usize::from(max) {
                let previous = &powers[e - 1];
                let length = if stationary {
                    1
                } else {
                    (e + 1).min(order + 1)
                };
                let mut next = Vec::with_capacity(length);
                for k in 0..length {
                    let mut value = if k < previous.len() {
                        ring.mul(&previous[k], c)
                    } else {
                        ring.zero()
                    };
                    if k > 0 && k - 1 < previous.len() && !stationary {
                        value = ring.add(&value, &ring.mul(&previous[k - 1], d));
                    }
                    next.push(value);
                }
                powers.push(next);
            }
            powers
        })
        .collect()
}

/// `sum_terms coefficient * prod_j (center_j + l direction_j)^exponent_j`,
/// truncated after `order`. The result has at least one coefficient.
///
/// Each partial product of a term is passed to `accept`; the evaluation stops
/// with `None` when it returns `false` (in double-double arithmetic, at a
/// partial product outside the domain, see [`in_domain`]). A partial product
/// whose leading zeros, the sum of those of its factors, reach beyond
/// `order` is zero by truncation and not tested.
pub(super) fn line_polynomial<'a, R: Ring>(
    ring: R,
    terms: impl Iterator<Item = (&'a R::Number, &'a [u16])>,
    powers: &[Vec<Vec<R::Number>>],
    order: usize,
    mut accept: impl FnMut(&[R::Number]) -> bool,
) -> Option<Vec<R::Number>>
where
    R::Number: 'a,
{
    let mut result = vec![ring.zero()];
    let mut product: Vec<R::Number> = Vec::new();
    let mut scratch: Vec<R::Number> = Vec::new();
    for (coefficient, exponents) in terms {
        product.clear();
        product.push(coefficient.clone());
        let mut leading_zeros = 0_usize;
        for (variable, &exponent) in exponents.iter().enumerate() {
            if exponent == 0 {
                continue;
            }
            let factor = &powers[variable][usize::from(exponent)];
            leading_zeros = leading_zeros.saturating_add(
                factor
                    .iter()
                    .position(|value| !ring.is_zero(value))
                    .unwrap_or(order + 1),
            );
            if factor.len() == 1 {
                for value in &mut product {
                    *value = ring.mul(value, &factor[0]);
                }
            } else {
                let length = (product.len() + factor.len() - 1).min(order + 1);
                scratch.clear();
                scratch.resize(length, ring.zero());
                for (i, a) in product.iter().enumerate() {
                    for (j, b) in factor.iter().enumerate() {
                        if i + j >= length {
                            break;
                        }
                        scratch[i + j] = ring.add(&scratch[i + j], &ring.mul(a, b));
                    }
                }
                std::mem::swap(&mut product, &mut scratch);
            }
            if leading_zeros <= order && !accept(&product) {
                return None;
            }
        }
        if result.len() < product.len() {
            result.resize(product.len(), ring.zero());
        }
        for (total, value) in result.iter_mut().zip(&product) {
            *total = ring.add(total, value);
        }
    }
    Some(result)
}

/// Product of two series, truncated to `length` coefficients.
pub(super) fn series_product<A: Arithmetic>(
    ar: A,
    a: &[A::Number],
    b: &[A::Number],
    length: usize,
) -> Vec<A::Number> {
    let mut result = vec![ar.zero(); length];
    for (i, x) in a.iter().enumerate().take(length) {
        if ar.is_zero(x) {
            continue;
        }
        for (j, y) in b.iter().enumerate().take(length - i) {
            result[i + j] = ar.add(&result[i + j], &ar.mul(x, y));
        }
    }
    result
}

/// `numerator / denominator` to `length` coefficients; `denominator[0] != 0`.
pub(super) fn series_quotient<A: Arithmetic>(
    ar: A,
    numerator: &[A::Number],
    denominator: &[A::Number],
    length: usize,
) -> Vec<A::Number> {
    let mut result = Vec::with_capacity(length);
    for n in 0..length {
        let mut value = numerator.get(n).cloned().unwrap_or_else(|| ar.zero());
        for j in 1..=n.min(denominator.len() - 1) {
            value = ar.sub(&value, &ar.mul(&denominator[j], &result[n - j]));
        }
        result.push(ar.div(&value, &denominator[0]));
    }
    result
}

/// The series `r` with `r^2 = radicand` and the given leading coefficient.
pub(super) fn series_sqrt<A: Arithmetic>(
    ar: A,
    radicand: &[A::Number],
    leading: &A::Number,
    length: usize,
) -> Vec<A::Number> {
    let mut result = Vec::with_capacity(length);
    result.push(leading.clone());
    let twice = ar.times_integer(leading, 2);
    for k in 1..length {
        let mut value = radicand.get(k).cloned().unwrap_or_else(|| ar.zero());
        for j in 1..k {
            value = ar.sub(&value, &ar.mul(&result[j], &result[k - j]));
        }
        result.push(ar.div(&value, &twice));
    }
    result
}

/// Logarithmic derivative `f'/f` to `length` coefficients from `length + 1`
/// coefficients of `f`.
pub(super) fn logarithmic_derivative<A: Arithmetic>(
    ar: A,
    f: &[A::Number],
    length: usize,
) -> Vec<A::Number> {
    let mut result: Vec<A::Number> = Vec::with_capacity(length);
    for k in 0..length {
        let mut value = match f.get(k + 1) {
            Some(next) => ar.times_integer(next, k + 1),
            None => ar.zero(),
        };
        for j in 1..=k.min(f.len() - 1) {
            value = ar.sub(&value, &ar.mul(&f[j], &result[k - j]));
        }
        result.push(ar.div(&value, &f[0]));
    }
    result
}

// ---------------------------------------------------------------------------
// Exact restrictions to one segment
// ---------------------------------------------------------------------------

/// Exact restriction of a polynomial in the variables alone to the segment
/// `x(l) = start + l direction`: its coefficients of `l^k`, `k = 0..=degree`.
#[derive(Clone, Debug)]
pub(super) struct LinePolynomial(pub(super) Vec<(Rational, Rational)>);

impl LinePolynomial {
    /// Coefficients of `p(center + unit m)` in `m`, the first `length` of them,
    /// in exact arithmetic. Both `center` and `unit` are exact rationals, so the
    /// value and every derivative at the chart center are exact before they are
    /// rounded once; differences such as `b - s - t` at a point close to the
    /// surface where they vanish lose nothing to cancellation.
    pub(super) fn shifted(
        &self,
        center: &Rational,
        unit: &Rational,
        length: usize,
    ) -> Vec<(Rational, Rational)> {
        // Taylor shift by repeated synthetic division: afterwards
        // b_k = sum_{j >= k} binomial(j, k) a_j center^(j - k).
        let mut b = self.0.clone();
        let degree = b.len() - 1;
        if !center.is_zero() {
            for i in 0..degree {
                for j in (i..degree).rev() {
                    let (re, im) = (&b[j + 1].0 * center, &b[j + 1].1 * center);
                    b[j].0 = &b[j].0 + &re;
                    b[j].1 = &b[j].1 + &im;
                }
            }
        }
        b.truncate(length);
        let mut power = Rational::one();
        for coefficient in b.iter_mut().skip(1) {
            power = &power * unit;
            coefficient.0 = &coefficient.0 * &power;
            coefficient.1 = &coefficient.1 * &power;
        }
        b
    }

    /// The exact value at the segment parameter `parameter`.
    pub(super) fn value(&self, parameter: &Rational) -> (Rational, Rational) {
        self.0
            .iter()
            .rev()
            .fold((Rational::zero(), Rational::zero()), |(re, im), (a, b)| {
                (&(&re * parameter) + a, &(&im * parameter) + b)
            })
    }

    /// Exact product.
    pub(super) fn product(&self, other: &Self) -> Self {
        let zero = || (Rational::zero(), Rational::zero());
        let mut result = vec![zero(); self.0.len() + other.0.len() - 1];
        for (i, (a_re, a_im)) in self.0.iter().enumerate() {
            for (j, (b_re, b_im)) in other.0.iter().enumerate() {
                let target = &mut result[i + j];
                target.0 = &target.0 + &(&(a_re * b_re) - &(a_im * b_im));
                target.1 = &target.1 + &(&(a_re * b_im) + &(a_im * b_re));
            }
        }
        Self(result).trimmed()
    }

    /// Exact difference.
    pub(super) fn difference(&self, other: &Self) -> Self {
        let zero = (Rational::zero(), Rational::zero());
        Self(
            (0..self.0.len().max(other.0.len()))
                .map(|k| {
                    let a = self.0.get(k).unwrap_or(&zero);
                    let b = other.0.get(k).unwrap_or(&zero);
                    (&a.0 - &b.0, &a.1 - &b.1)
                })
                .collect(),
        )
        .trimmed()
    }

    /// Exact sum.
    pub(super) fn sum(&self, other: &Self) -> Self {
        let zero = (Rational::zero(), Rational::zero());
        Self(
            (0..self.0.len().max(other.0.len()))
                .map(|k| {
                    let a = self.0.get(k).unwrap_or(&zero);
                    let b = other.0.get(k).unwrap_or(&zero);
                    (&a.0 + &b.0, &a.1 + &b.1)
                })
                .collect(),
        )
        .trimmed()
    }

    /// `self^exponent` exactly, by repeated squaring.
    pub(super) fn power(&self, exponent: usize) -> Self {
        let mut result = Self(vec![(Rational::one(), Rational::zero())]);
        let mut base = self.clone();
        let mut exponent = exponent;
        while exponent > 0 {
            if exponent & 1 == 1 {
                result = result.product(&base);
            }
            exponent >>= 1;
            if exponent > 0 {
                base = base.product(&base);
            }
        }
        result
    }

    /// Without vanishing coefficients beyond the degree.
    pub(super) fn trimmed(mut self) -> Self {
        while self.0.len() > 1 && Exact.is_zero(self.0.last().unwrap()) {
            self.0.pop();
        }
        self
    }
}

/// The exact coefficients of a series at one chart center, rounded once to
/// the working arithmetic and padded with zeros to `length`.
///
/// In double-double arithmetic each component of the value that is not
/// exactly zero (see [`rounded_in_domain`]), and the largest derivative
/// coefficient, unless they are all exactly zero, lie in the domain (see
/// [`in_domain`]), or the run ends with `InsufficientPrecision`, to be
/// repeated in MPFR arithmetic: the letter rounding estimates are relative to
/// the value and to the largest derivative coefficient, and a root follows the
/// signs of its radicand's components. A higher coefficient below the domain
/// is kept; its absolute error of at most `2^-1075` is at most `2^-570`
/// rounding units of the largest one.
pub(super) fn rounded_series<A: Arithmetic>(
    ar: A,
    exact: &[(Rational, Rational)],
    length: usize,
    what: &str,
) -> Result<Vec<A::Number>> {
    let mut series = exact
        .iter()
        .map(|(re, im)| ar.rational(re, im))
        .collect::<Vec<_>>();
    if ar.bounded() {
        let zero = |(re, im): &(Rational, Rational)| re.is_zero() && im.is_zero();
        if let (Some(value), Some(exact_value)) = (series.first(), exact.first())
            && !rounded_in_domain(ar, value, exact_value)
        {
            return Err(outside_double_double(&format!("the value of {what}")));
        }
        if series.len() > 1 && !scale_in_domain(ar, &series[1..], exact[1..].iter().all(zero)) {
            return Err(outside_double_double(&format!(
                "the derivative coefficients of {what}"
            )));
        }
    }
    series.resize(length, ar.zero());
    Ok(series)
}

/// Exact restriction of `sum_terms coefficient * monomial` to a segment.
pub(super) fn restrict_terms<'a>(
    terms: impl Iterator<Item = &'a Term>,
    powers: &[Vec<Vec<(Rational, Rational)>>],
) -> LinePolynomial {
    let terms = terms
        .map(|term| {
            (
                (term.re.clone(), term.im.clone()),
                term.exponents.as_slice(),
            )
        })
        .collect::<Vec<_>>();
    LinePolynomial(exact_line_polynomial(
        terms.iter().map(|(c, e)| (c, *e)),
        powers,
    ))
    .trimmed()
}

/// [`line_polynomial`] in exact arithmetic, untruncated: every product is
/// accepted.
pub(super) fn exact_line_polynomial<'a>(
    terms: impl Iterator<Item = (&'a (Rational, Rational), &'a [u16])>,
    powers: &[Vec<Vec<(Rational, Rational)>>],
) -> Vec<(Rational, Rational)> {
    line_polynomial(Exact, terms, powers, usize::MAX - 1, |_| true)
        .expect("exact arithmetic accepts every product")
}

/// Exact restrictions of the parts of a conjugate-shaped letter part.
#[derive(Debug)]
pub(super) struct ConjugateLines {
    pub(super) p: LinePolynomial,
    pub(super) q: LinePolynomial,
    /// `P^2 - Q^2 m^2`.
    pub(super) norm: LinePolynomial,
}

/// How a letter part with registered roots behaves along one segment, from
/// the degrees of its factors there (see [`ExactLine::new`]): what its series
/// must hold for the tail of its logarithmic derivative beyond the series
/// order to be bounded (see `PartTail`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum PartShape {
    /// A polynomial along the segment of at most this degree: every root of
    /// the part is constant there, or enters with even powers only and has a
    /// polynomial radicand there.
    Polynomial(usize),
    /// Any other part: an upper bound `K` of the order of vanishing of the
    /// part minus its value at any point of the segment, unless the part is
    /// constant there. At every chart center a coefficient of its logarithmic
    /// derivative among the first `K` is then nonzero, unless the part is
    /// constant.
    Algebraic(usize),
}

impl PartShape {
    /// The number of coefficients of the logarithmic derivative that the
    /// tail of the part is formed from at least: all coefficients of a
    /// polynomial; for any other part six beyond the bound `K`, so that the
    /// decay of the last six terms (see `observed_tail`) is observed after
    /// the first nonzero one.
    pub(super) fn length(self) -> usize {
        match self {
            Self::Polynomial(degree) => degree,
            Self::Algebraic(bound) => bound.saturating_add(6),
        }
    }

    /// The number of coefficients to which the part is expanded for its
    /// tail where that exceeds the series order: its [`length`](Self::length)
    /// up to [`MAX_TAIL_LENGTH`], and none for a polynomial of a higher
    /// degree, whose tail is bounded from its degree and the distance of its
    /// zeros alone (see `PartTail::Zeros`).
    pub(super) fn expansion(self) -> usize {
        match self {
            Self::Polynomial(degree) if degree > MAX_TAIL_LENGTH => 0,
            _ => self.length().min(MAX_TAIL_LENGTH),
        }
    }
}

/// The largest [`PartShape::length`] of a letter part with registered roots
/// that is taken from the degrees of its moving variables (see
/// [`ExactLine::new`]); beyond it the polynomial factors of its groups are
/// restricted exactly, which leaves out those that vanish along the segment.
pub(super) const ESTIMATED_SHAPE_LENGTH: usize = 64;

/// The largest number of coefficients to which a letter part with registered
/// roots is expanded for its tail: beyond it the expansion would cost more
/// than the transport. The tail of a polynomial of a higher degree is then
/// bounded from its zeros alone, and that of an algebraic part with a larger
/// [`PartShape::length`] stays an estimate (see `PartTail`).
pub(super) const MAX_TAIL_LENGTH: usize = 1024;

/// One numerator or denominator of a letter on one segment.
#[derive(Debug)]
pub(super) enum LinePart<'a> {
    /// Without registered roots, or with each root entering with even powers
    /// only and having a radicand that is a polynomial along the segment
    /// (constant ones included), once the groups whose polynomial factors
    /// vanish there are left out: its exact restriction, with `r^(2k)`
    /// replaced by the `k`-th power of the restricted radicand.
    Exact(LinePolynomial),
    /// `P + Q m` with `P` and `Q` free of roots and `m` a product of distinct
    /// registered roots whose radicands are polynomials, so that the norm
    /// `N = (P + Q m)(P - Q m) = P^2 - Q^2 m^2` is free of roots. Evaluated
    /// numerically unless `P` and `Q m` cancel; then from the exact
    /// restrictions of `P`, `Q` and `N`, built on first use.
    Conjugate {
        p: &'a [Term],
        q: &'a [Term],
        /// Index of `m` in the kernel's root monomials.
        pattern: usize,
        lines: std::cell::OnceCell<ConjugateLines>,
        shape: PartShape,
    },
    /// Any other polynomial with registered roots: evaluated numerically.
    Numerical(PartShape),
}

/// Exact restrictions to one segment of every polynomial without root
/// generators: all radicands, the numerators and denominators of the
/// letters that are free of roots there or whose roots enter with even
/// powers only and have polynomial radicands there (see [`LinePart::Exact`]),
/// and, on first use, the parts of conjugate-shaped letter parts; and the
/// shape of every other letter part along the segment (see [`PartShape`]).
#[derive(Debug)]
pub(super) struct ExactLine<'a> {
    pub(super) powers: Vec<Vec<Vec<(Rational, Rational)>>>,
    pub(super) radicands: Vec<(LinePolynomial, Option<LinePolynomial>)>,
    pub(super) letters: Vec<(LinePart<'a>, Option<LinePart<'a>>)>,
    /// Whether some letter part is evaluated from the rounded point and
    /// direction (a part with registered roots).
    pub(super) numerical: bool,
    /// The largest [`PartShape::expansion`] of a part evaluated numerically:
    /// the order to which the series of the roots are expanded when the
    /// tails of the letters are bounded.
    pub(super) tail_length: usize,
}

impl<'a> ExactLine<'a> {
    /// The exact restrictions to the segment whose powers of the
    /// coordinates are `powers`, and the shape of every letter part with
    /// registered roots there: from the degrees of the moving variables, and
    /// where that shape is longer than [`ESTIMATED_SHAPE_LENGTH`] or the part
    /// is a polynomial along the segment, from the exact restrictions of the
    /// polynomial factors of its groups, without the groups whose factor
    /// vanishes there (a part left without roots is restricted exactly). A
    /// radicand is a polynomial along the segment where its restricted
    /// denominator divides its restricted numerator exactly.
    ///
    /// The bound `K` of an algebraic part `f` (see [`PartShape::Algebraic`])
    /// comes from its norm. Write each root as `r = s / q` with `s^2 = p q`
    /// for its restricted radicand `p / q`, multiply `f` by the powers of the
    /// denominators `q` that clear them, and subtract the value `f(0)` times
    /// those powers: `h` is a polynomial in the segment parameter and the
    /// roots `s` of the set `V` of varying roots with an odd power, zero
    /// exactly where `f - f(0)` is, of weighted degree at most `D` when each
    /// `s` counts half the degree of `p q` (constant roots are numbers). A
    /// sign change of the roots in `V` changes the sign of each root monomial
    /// of `h` by the parity of its powers: the distinct conjugates `h_chi`
    /// are `2^rank` for the rank over GF(2) of those parities, and a sign
    /// change permutes them. The product of `Y - h_chi` over them is therefore
    /// even in each root, so its coefficients are polynomials in the segment
    /// parameter of degree at most `2^rank D`. The minimal polynomial of `h`,
    /// with polynomial coefficients without a common factor, divides it, so
    /// its coefficients have at most that degree too; its constant
    /// coefficient, not zero unless `h` is, vanishes at least to the order of
    /// `h`, since every other term carries a factor `h`. Dependent roots, such
    /// as `sqrt(a b)` next to `sqrt(a)` and `sqrt(b)`, change nothing.
    /// `K = 2^rank D` then bounds the order of vanishing of `f - f(0)` at
    /// every point of the segment, and `f'` has a nonzero coefficient among
    /// its first `K` there unless `f` is constant: `2 D` for `P + Q m`.
    pub(super) fn new(
        kernel: &'a CanonicalKernel,
        powers: Vec<Vec<Vec<(Rational, Rational)>>>,
    ) -> Self {
        let restrict = |terms: &[Term]| restrict_terms(terms.iter(), &powers);
        let restrict_polynomial = |polynomial: &Polynomial| {
            restrict_terms(
                polynomial.groups.iter().flat_map(|group| &group.terms),
                &powers,
            )
        };
        let radicands: Vec<(LinePolynomial, Option<LinePolynomial>)> = kernel
            .radicands
            .iter()
            .map(|radicand| {
                (
                    restrict_polynomial(&radicand.numerator),
                    radicand.denominator.as_ref().map(restrict_polynomial),
                )
            })
            .collect();
        // The restricted radicand of each root where it is a polynomial along
        // the segment: without a denominator, or with a denominator that
        // divides the numerator exactly there.
        let squares = radicands
            .iter()
            .map(|(numerator, denominator)| match denominator {
                None => Some(numerator.clone()),
                Some(denominator) => {
                    if denominator.0.iter().all(|c| Exact.is_zero(c)) {
                        return None;
                    }
                    let (quotient, remainder) = divide(&numerator.0, &denominator.0);
                    remainder
                        .iter()
                        .all(|c| Exact.is_zero(c))
                        .then(|| LinePolynomial(quotient).trimmed())
                }
            })
            .collect::<Vec<_>>();
        // A root is constant along the segment where its radicand is: its
        // restriction is a constant, or the quotient of its numerator by its
        // denominator there.
        let constant_roots = squares
            .iter()
            .map(|square| square.as_ref().is_some_and(|square| square.0.len() == 1))
            .collect::<Vec<_>>();
        // The degrees along the segment of `p` and `q` for each root
        // `r = s / q` with `s^2 = p q`: of the quotient and zero where the
        // radicand is a polynomial there, otherwise of its restricted
        // numerator and denominator.
        let degrees = radicands
            .iter()
            .zip(&squares)
            .map(|((numerator, denominator), square)| match square {
                Some(square) => (square.0.len() - 1, 0),
                None => (
                    numerator.0.len() - 1,
                    denominator.as_ref().map_or(0, |d| d.0.len() - 1),
                ),
            })
            .collect::<Vec<_>>();
        let roots = |group: &Group| kernel.patterns[group.pattern].iter().copied();
        // A variable that does not move along the segment adds nothing to a
        // degree there: its powers are constants.
        let moving = powers
            .iter()
            .map(|variable| variable.get(1).is_some_and(|power| power.len() > 1))
            .collect::<Vec<_>>();
        // An upper bound of the degree along the segment of the polynomial
        // factor of a group, from the powers of its moving variables.
        let estimated = |terms: &[Term]| {
            terms
                .iter()
                .map(|term| {
                    term.exponents
                        .iter()
                        .zip(&moving)
                        .filter(|&(_, &moves)| moves)
                        .map(|(&e, _)| usize::from(e))
                        .sum::<usize>()
                })
                .max()
                .unwrap_or(0)
        };
        // The shape of a part from its groups, each with a degree of its
        // polynomial factor along the segment; `None` where every root that
        // varies there enters with even powers only and has a polynomial
        // radicand there, and every constant root with even powers: the part
        // is then a polynomial along the segment, restricted exactly.
        let classify = |groups: &[(&Group, usize)]| -> Option<PartShape> {
            // The varying roots with an odd power and with even powers only,
            // and whether a constant root enters with an odd power.
            let mut odd = BTreeSet::new();
            let mut even = BTreeSet::new();
            let mut constant_odd = false;
            for (root, power) in groups.iter().flat_map(|&(group, _)| roots(group)) {
                if constant_roots[root] {
                    constant_odd |= power % 2 == 1;
                } else if power % 2 == 1 {
                    odd.insert(root);
                } else {
                    even.insert(root);
                }
            }
            even.retain(|root| !odd.contains(root));
            let polynomial_squares = even.iter().all(|&root| squares[root].is_some());
            if odd.is_empty() && polynomial_squares && !constant_odd {
                return None;
            }
            Some(if odd.is_empty() && polynomial_squares {
                // Constant roots with odd powers: a polynomial with
                // algebraic coefficients, evaluated numerically.
                PartShape::Polynomial(
                    groups
                        .iter()
                        .map(|&(group, degree)| {
                            degree
                                + roots(group)
                                    .filter(|&(root, _)| !constant_roots[root])
                                    .map(|(root, power)| usize::from(power / 2) * degrees[root].0)
                                    .sum::<usize>()
                        })
                        .max()
                        .unwrap_or(0),
                )
            } else {
                // Twice the weighted degree `D` of `h` (see above). With `C`
                // the largest `ceil(power / 2)` of a varying root `r = s / q`
                // in the part, `q^C r^power` is
                // `s^(power mod 2) p^floor(power / 2) q^(C - ceil(power / 2))`
                // in a group, and `f(0)` multiplies `q^C`.
                let varying = groups
                    .iter()
                    .flat_map(|&(group, _)| roots(group))
                    .map(|(root, _)| root)
                    .filter(|&root| !constant_roots[root])
                    .collect::<BTreeSet<_>>();
                let power_in = |group: &Group, root: usize| {
                    roots(group)
                        .find(|&(other, _)| other == root)
                        .map_or(0, |(_, power)| usize::from(power))
                };
                let ceiling = |root: usize| {
                    groups
                        .iter()
                        .map(|&(group, _)| power_in(group, root).div_ceil(2))
                        .max()
                        .unwrap_or(0)
                };
                let cleared = varying
                    .iter()
                    .map(|&root| 2 * ceiling(root) * degrees[root].1)
                    .sum::<usize>();
                let twice = groups
                    .iter()
                    .map(|&(group, degree)| {
                        2 * degree
                            + varying
                                .iter()
                                .map(|&root| {
                                    let power = power_in(group, root);
                                    let (p, q) = degrees[root];
                                    (power % 2) * (p + q)
                                        + 2 * (power / 2) * p
                                        + 2 * (ceiling(root) - power.div_ceil(2)) * q
                                })
                                .sum::<usize>()
                    })
                    .max()
                    .unwrap_or(0)
                    .max(cleared);
                // The conjugates of `h` under the sign changes of the roots in
                // `V` are as many as the patterns of signs of its root
                // monomials: `2^rank` for the rank over GF(2) of the parities
                // of the powers of those roots in each group, one for `P + Q m`
                // whatever the number of roots in `m`. `2^rank D`; with `V`
                // empty, `D` is an integer.
                let position = odd
                    .iter()
                    .enumerate()
                    .map(|(k, &root)| (root, k))
                    .collect::<BTreeMap<_, _>>();
                let rank = if odd.len() > 128 {
                    odd.len()
                } else {
                    // Reduced masks with distinct leading bits, largest first.
                    let mut basis: Vec<u128> = Vec::new();
                    for &(group, _) in groups {
                        let mut mask = roots(group)
                            .filter(|&(_, power)| power % 2 == 1)
                            .filter_map(|(root, _)| position.get(&root))
                            .fold(0_u128, |mask, &k| mask | (1 << k));
                        for &b in &basis {
                            if mask & (1 << (127 - b.leading_zeros())) != 0 {
                                mask ^= b;
                            }
                        }
                        if mask != 0 {
                            basis.push(mask);
                            basis.sort_unstable_by(|a, b| b.cmp(a));
                        }
                    }
                    basis.len()
                };
                let shift = u32::try_from(rank)
                    .unwrap_or(u32::MAX)
                    .min(48)
                    .min(usize::BITS - 2);
                PartShape::Algebraic(twice.saturating_mul(1 << shift) / 2)
            })
        };
        let part = |polynomial: &'a Polynomial| -> LinePart<'a> {
            if polynomial.groups.iter().all(|group| group.pattern == 0) {
                return LinePart::Exact(restrict_polynomial(polynomial));
            }
            // The shape from the degrees of the moving variables; where it
            // makes the part long to expand, or the part is a polynomial along
            // the segment, from the exact restrictions of the groups' factors
            // instead, without the groups whose factor vanishes there: they
            // contribute nothing (`z x^512 r` along `z = 0`).
            let estimated_groups = polynomial
                .groups
                .iter()
                .map(|group| (group, estimated(&group.terms)))
                .collect::<Vec<_>>();
            let shape = match classify(&estimated_groups) {
                Some(shape) if shape.length() <= ESTIMATED_SHAPE_LENGTH => shape,
                _ => {
                    let factors = polynomial
                        .groups
                        .iter()
                        .map(|group| restrict(&group.terms))
                        .collect::<Vec<_>>();
                    let groups = polynomial
                        .groups
                        .iter()
                        .zip(&factors)
                        .filter(|(_, factor)| !factor.0.iter().all(|c| Exact.is_zero(c)))
                        .collect::<Vec<_>>();
                    let exact_groups = groups
                        .iter()
                        .map(|&(group, factor)| (group, factor.0.len() - 1))
                        .collect::<Vec<_>>();
                    match classify(&exact_groups) {
                        Some(shape) => shape,
                        None => {
                            // `r^(2k) = p^k` for every root: a polynomial
                            // along the segment, restricted exactly; free of
                            // roots there where only the groups without
                            // roots remain.
                            let mut line =
                                LinePolynomial(vec![(Rational::zero(), Rational::zero())]);
                            for (group, factor) in &groups {
                                let mut factor = (*factor).clone();
                                for (root, power) in roots(group) {
                                    let square =
                                        squares[root].as_ref().expect("a polynomial radicand");
                                    factor = factor.product(&square.power(usize::from(power / 2)));
                                }
                                line = line.sum(&factor);
                            }
                            return LinePart::Exact(line.trimmed());
                        }
                    }
                }
            };
            if let [p, q] = &polynomial.groups[..]
                && p.pattern == 0
                && kernel.patterns[q.pattern].iter().all(|&(root, power)| {
                    power == 1 && kernel.radicands[root].denominator.is_none()
                })
            {
                return LinePart::Conjugate {
                    p: &p.terms,
                    q: &q.terms,
                    pattern: q.pattern,
                    lines: std::cell::OnceCell::new(),
                    shape,
                };
            }
            LinePart::Numerical(shape)
        };
        let letters = kernel
            .letters
            .iter()
            .map(|letter| {
                (
                    part(&letter.numerator),
                    letter.denominator.as_ref().map(part),
                )
            })
            .collect::<Vec<_>>();
        let shapes = letters
            .iter()
            .flat_map(|(numerator, denominator)| std::iter::once(numerator).chain(denominator))
            .filter_map(|part| match part {
                LinePart::Exact(_) => None,
                LinePart::Conjugate { shape, .. } | LinePart::Numerical(shape) => Some(*shape),
            })
            .collect::<Vec<_>>();
        let numerical = !shapes.is_empty();
        let tail_length = shapes
            .iter()
            .map(|shape| shape.expansion())
            .max()
            .unwrap_or(0);
        Self {
            powers,
            radicands,
            letters,
            numerical,
            tail_length,
        }
    }

    /// The exact restrictions of `P`, `Q` and `P^2 - Q^2 m^2` of a
    /// conjugate-shaped part.
    pub(super) fn conjugate<'s>(
        &'s self,
        kernel: &CanonicalKernel,
        p: &[Term],
        q: &[Term],
        pattern: usize,
        lines: &'s std::cell::OnceCell<ConjugateLines>,
    ) -> &'s ConjugateLines {
        lines.get_or_init(|| {
            let p = restrict_terms(p.iter(), &self.powers);
            let q = restrict_terms(q.iter(), &self.powers);
            let mut square = q.product(&q);
            for &(root, _) in &kernel.patterns[pattern] {
                square = square.product(&self.radicands[root].0);
            }
            let norm = p.product(&p).difference(&square);
            ConjugateLines { p, q, norm }
        })
    }
}
