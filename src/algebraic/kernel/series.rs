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
    /// For every entry: its letters with their rounded constants and moduli.
    pub(super) constants: Vec<Vec<(usize, A::Number, f64)>>,
    /// For every letter: the smallest modulus of a constant it enters with.
    pub(super) smallest_constants: Vec<f64>,
    /// For every letter: the largest modulus of a constant it enters with.
    pub(super) largest_constants: Vec<f64>,
    /// The Taylor order to which a letter part with registered roots is
    /// expanded at least when the tails of the letters are bounded: the
    /// number of coefficients of its polynomial factors, which are at most
    /// their total degrees plus one, and the degrees of the radicands of its
    /// roots, the largest over all such parts. A combination of roots whose
    /// value agrees with a constant to a higher order than its expansion
    /// shows is then excluded (see [`PartTail`]).
    pub(super) root_order: usize,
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
        // Total degrees in the variables: upper bounds of the degrees along
        // any segment.
        let degree = |terms: &[Term]| {
            terms
                .iter()
                .map(|term| {
                    term.exponents
                        .iter()
                        .map(|&e| usize::from(e))
                        .sum::<usize>()
                })
                .max()
                .unwrap_or(0)
        };
        let polynomial_degree = |polynomial: &Polynomial| {
            polynomial
                .groups
                .iter()
                .map(|group| degree(&group.terms))
                .max()
                .unwrap_or(0)
        };
        let root_order = kernel
            .letters
            .iter()
            .flat_map(|letter| std::iter::once(&letter.numerator).chain(&letter.denominator))
            .filter(|polynomial| polynomial.groups.iter().any(|group| group.pattern != 0))
            .map(|polynomial| {
                let factors = polynomial
                    .groups
                    .iter()
                    .map(|group| degree(&group.terms) + 1)
                    .sum::<usize>();
                let roots = polynomial
                    .groups
                    .iter()
                    .flat_map(|group| &kernel.patterns[group.pattern])
                    .map(|&(root, _)| root)
                    .collect::<BTreeSet<_>>();
                factors
                    + roots
                        .into_iter()
                        .map(|root| {
                            let radicand = &kernel.radicands[root];
                            polynomial_degree(&radicand.numerator)
                                + radicand.denominator.as_ref().map_or(0, polynomial_degree)
                        })
                        .sum::<usize>()
            })
            .max()
            .unwrap_or(0);
        Self {
            root_order,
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
                        .map(|(letter, re, im)| (*letter, ar.rational(re, im), modulus(re, im)))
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

/// One numerator or denominator of a letter on one segment.
#[derive(Debug)]
pub(super) enum LinePart<'a> {
    /// Without registered roots: its exact restriction.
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
    },
    /// Any other polynomial with registered roots: evaluated numerically.
    Numerical,
}

/// Exact restrictions to one segment of every polynomial without root
/// generators: all radicands, and the numerators and denominators of the
/// root-free letters; and, on first use, of the parts of conjugate-shaped
/// letter parts.
#[derive(Debug)]
pub(super) struct ExactLine<'a> {
    pub(super) powers: Vec<Vec<Vec<(Rational, Rational)>>>,
    pub(super) radicands: Vec<(LinePolynomial, Option<LinePolynomial>)>,
    pub(super) letters: Vec<(LinePart<'a>, Option<LinePart<'a>>)>,
    /// Whether some letter part is evaluated from the rounded point and
    /// direction (a part with registered roots).
    pub(super) numerical: bool,
    /// Whether the radicand of each registered root is constant along the
    /// segment, so that the root is.
    pub(super) constant_roots: Vec<bool>,
}

impl<'a> ExactLine<'a> {
    pub(super) fn new(
        kernel: &'a CanonicalKernel,
        powers: Vec<Vec<Vec<(Rational, Rational)>>>,
    ) -> Self {
        let restrict = |polynomial: &Polynomial| {
            restrict_terms(
                polynomial.groups.iter().flat_map(|group| &group.terms),
                &powers,
            )
        };
        let part = |polynomial: &'a Polynomial| -> LinePart<'a> {
            if polynomial.groups.iter().all(|group| group.pattern == 0) {
                return LinePart::Exact(restrict(polynomial));
            }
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
                };
            }
            LinePart::Numerical
        };
        let radicands: Vec<(LinePolynomial, Option<LinePolynomial>)> = kernel
            .radicands
            .iter()
            .map(|radicand| {
                (
                    restrict(&radicand.numerator),
                    radicand.denominator.as_ref().map(restrict),
                )
            })
            .collect();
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
        let numerical = letters
            .iter()
            .flat_map(|(numerator, denominator)| std::iter::once(numerator).chain(denominator))
            .any(|part| !matches!(part, LinePart::Exact(_)));
        let constant_roots = radicands
            .iter()
            .map(|(numerator, denominator)| {
                numerator.0.len() == 1 && denominator.as_ref().is_none_or(|d| d.0.len() == 1)
            })
            .collect();
        Self {
            powers,
            radicands,
            letters,
            numerical,
            constant_roots,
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
