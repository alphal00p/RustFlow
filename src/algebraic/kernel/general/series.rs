//! Numbers of one segment in one arithmetic: the connection at a point and its
//! Taylor series at a chart center.
use super::real::*;
use super::*;

/// `numerator / 2^bits`.
#[derive(Clone, Debug)]
pub(super) struct Dyadic {
    pub(super) numerator: Integer,
    pub(super) bits: usize,
}

impl Dyadic {
    pub(super) fn new(value: &Rational) -> Result<Self> {
        let denominator = value.denominator_ref();
        let bits = (denominator.significant_bits() as usize).saturating_sub(1);
        if *denominator != (&Integer::one() << bits) {
            return Err(Error::Numerical(
                "a chart parameter of the algebraic kernel is not dyadic".into(),
            ));
        }
        Ok(Self {
            numerator: value.numerator_ref().clone(),
            bits,
        })
    }

    /// The numerator over the larger denominator `2^bits`.
    fn over(&self, bits: usize) -> Integer {
        &self.numerator << (bits - self.bits)
    }
}

/// `2^(bits degree) p(at)` of an integer polynomial, exactly.
fn line_value(coefficients: &[Integer], at: &Dyadic) -> Integer {
    let Some(degree) = coefficients.len().checked_sub(1) else {
        return Integer::zero();
    };
    let mut value = coefficients[degree].clone();
    for power in (0..degree).rev() {
        value = &value * &at.numerator;
        value = &value + &(&coefficients[power] << (at.bits * (degree - power)));
    }
    value
}

/// Sheet of one registered root along the segment.
#[derive(Clone, Debug)]
pub(super) enum RootState<N> {
    /// A root of a real radicand, which has no zero on the segment: its sheet
    /// relative to the principal root does not change.
    Real { opposite: bool },
    /// A root of a complex radicand, followed by its value.
    Complex { real: N, imaginary: N },
}

/// Value of one registered root at a point.
enum RootValue<N> {
    /// `i^imaginary * modulus`, with the sign of the sheet in the modulus.
    Real {
        imaginary: bool,
        modulus: Scaled<N>,
    },
    Complex {
        real: N,
        imaginary: N,
    },
}

/// `i^phase * modulus * complex` of a product of registered roots. The exponent of the
/// modulus also holds that of the complex number, whose larger part is
/// [near one](balanced): a product of many roots can leave the range of the arithmetic
/// that its last factors bring it back to.
struct MonomialValue<N> {
    phase: u8,
    modulus: Scaled<N>,
    complex: Option<(N, N)>,
}

/// The factors, roots and root products at one point.
pub(super) struct Point<N> {
    /// `1 / F^n` of every factor, `n = 1, 2, ...` up to its largest power.
    inverse_powers: Vec<Vec<Scaled<N>>>,
    roots: Vec<RootValue<N>>,
    monomials: Vec<MonomialValue<N>>,
}

impl<N: Clone> Point<N> {
    pub(super) fn states(&self, previous: &[RootState<N>]) -> Vec<RootState<N>> {
        self.roots
            .iter()
            .zip(previous)
            .map(|(root, state)| match root {
                RootValue::Real { .. } => state.clone(),
                RootValue::Complex { real, imaginary } => RootState::Complex {
                    real: real.clone(),
                    imaginary: imaginary.clone(),
                },
            })
            .collect()
    }
}

/// The first coefficients of the power series of an exact function, and bounds of
/// what they leave of it.
///
/// The functions here are analytic on the unit disk of the chart variable `m` and have
/// absolutely convergent series there. The sum of the moduli of the coefficients, the
/// norm, bounds a function on the disk, and the norm of a product is at most the product
/// of the norms. The exact function is the polynomial of the computed coefficients plus
/// two deviations: one that comes from rounding, and one that comes from the truncation
/// of series at the Taylor order `N`. The latter has no coefficient below `N`, so its
/// modulus is at most `|m|^N` times its norm. Both norms are bounded through every
/// operation by identities that hold for the computed polynomials: the quotient `q` of
/// the polynomials `p` and `F`, for one, satisfies `F q = p + m^N e` up to its rounding,
/// where `e` consists of products of known coefficients, and deviates by `m^N e / F` from
/// `p / F`. Nothing is extrapolated from the size or from the decay of coefficients.
#[derive(Clone)]
struct Tracked<N> {
    series: Vec<N>,
    /// Norm of the computed polynomial.
    size: f64,
    /// Bound of the norm of the deviation that comes from rounding.
    error: f64,
    /// Bound of the norm of the deviation that comes from truncation.
    rest: f64,
}

/// A polynomial in the chart variable with all its coefficients.
struct Polynomial<N> {
    /// Without a rest.
    all: Tracked<N>,
    /// The coefficients in binary64.
    double: Vec<f64>,
}

/// `F(m) / F(0)` of one factor at a chart center.
struct FactorSeries<N> {
    /// Coefficients from 1 for `m^0`.
    normalized: Polynomial<N>,
    /// Bound of the norm of its inverse.
    inverse: f64,
}

/// A complex root, or a product of them, over its value at the chart center.
#[derive(Clone)]
struct RootSeries<N> {
    real: Tracked<N>,
    imaginary: Tracked<N>,
}

/// The product of registered roots over its value at the center, as a series.
enum MonomialSeries<N> {
    One,
    Real(usize),
    Complex {
        real: Vec<N>,
        imaginary: Vec<N>,
        size: f64,
        error: f64,
        rest: f64,
    },
}

/// The connection as series in the chart variable.
pub(super) struct ChartSeries<N> {
    /// Ordered by row and epsilon order.
    pub(super) couplings: Vec<Coupling>,
    pub(super) rows: Vec<Range<usize>>,
    /// `order` coefficients of every coupling.
    pub(super) matrix: Vec<N>,
    /// Bound of the rounding error of every coupling anywhere in the unit
    /// disk of the chart variable `m`.
    pub(super) errors: Vec<f64>,
    /// Bound of what the series of every coupling leaves out there, over `|m|` to the
    /// power that is the Taylor order.
    pub(super) rests: Vec<f64>,
    /// Whether numerators or radicands have terms beyond the Taylor order.
    pub(super) beyond: bool,
    /// Whether what the series leave out has a bound in this unit, to this order.
    pub(super) bounded: bool,
    /// Series of every complex root over its value at the center.
    complex_roots: Vec<Option<RootSeries<N>>>,
}

/// A segment in one arithmetic.
pub(super) struct Numbers<'a, A: RealArithmetic> {
    pub(super) ar: A,
    pub(super) kernel: &'a AlgebraicKernel,
    pub(super) segment: &'a Segment<'a>,
    /// `constant * q^power` of every term that does not vanish.
    constants: Vec<Option<Scaled<A::Number>>>,
    /// The constant of every radicand with its powers of `q`.
    radicands: Vec<Scaled<A::Number>>,
}

/// Factor that covers the binary64 rounding of a sum or a product of bounds, of up to a
/// few thousand terms.
const UP: f64 = 1.0 + 1e-12;

/// The modulus of a number in binary64, with its sign.
fn signed<A: RealArithmetic>(ar: A, value: &A::Number) -> f64 {
    let modulus = ar.magnitude(value);
    if ar.is_negative(value) {
        -modulus
    } else {
        modulus
    }
}

/// The coefficients of a polynomial in binary64.
fn signed_moduli<A: RealArithmetic>(ar: A, series: &[A::Number]) -> Vec<f64> {
    series.iter().map(|value| signed(ar, value)).collect()
}

/// Norm of a polynomial.
fn norm<A: RealArithmetic>(ar: A, series: &[A::Number]) -> f64 {
    series.iter().map(|value| ar.magnitude(value)).sum()
}

/// Bound of the norm of `1 / p` with `p(0) = 1`, infinite where the first coefficients of
/// the inverse do not tell; `imaginary` is empty for a real polynomial.
///
/// Those coefficients `c` satisfy `p c = 1 + r + m^k e` with the rounding `r` of `c` and
/// of binary64, and with `e` of products of known coefficients. The inverse is
/// `c / (1 + r + m^k e)`, and its norm at most `norm(c) / (1 - norm(r) - norm(e))`.
fn inverse_norm(real: &[f64], imaginary: &[f64]) -> f64 {
    let part = |series: &[f64], j: usize| series.get(j).copied().unwrap_or(0.0);
    let polynomial = (0..real.len().max(imaginary.len()))
        .map(|j| (part(real, j), part(imaginary, j)))
        .collect::<Vec<_>>();
    let moduli = polynomial
        .iter()
        .map(|(x, y)| f64::hypot(*x, *y))
        .collect::<Vec<_>>();
    let rounding = (2 * polynomial.len() + 8) as f64 * f64::EPSILON * moduli.iter().sum::<f64>();
    let mut inverse = vec![(1.0_f64, 0.0_f64)];
    let mut sizes = vec![1.0_f64];
    let mut sum = 1.0_f64;
    while sizes.len() <= 400 {
        let k = sizes.len();
        // The products of degree `k` and higher, by the coefficients of `p`.
        let mut last = 0.0_f64;
        let mut beyond = 0.0_f64;
        for (j, modulus) in moduli.iter().enumerate().skip(1) {
            if j <= k {
                last += sizes[k - j];
            }
            beyond += modulus * last;
        }
        let deviation = beyond + rounding * sum;
        if beyond <= 0.01 && deviation <= 0.5 {
            return UP * sum / (1.0 - deviation);
        }
        if !(rounding * sum <= 0.5) {
            break;
        }
        let (mut x, mut y) = (0.0, 0.0);
        for (j, (a, b)) in polynomial.iter().enumerate().skip(1).take(k) {
            let (u, v) = inverse[k - j];
            x -= a * u - b * v;
            y -= a * v + b * u;
        }
        let size = f64::hypot(x, y);
        sum += size;
        inverse.push((x, y));
        sizes.push(size);
    }
    f64::INFINITY
}

/// Bound of the norm of the solution `t` of `t (2 s + t) = g` with `t(0) = 0`, from bounds
/// of the norms of `1 / s` and of `g`. On a disk of any radius up to one, the norm `x` of
/// `t` satisfies `x <= inverse (g + x^2) / 2`; it grows continuously from zero with the
/// radius, so it stays below the smaller root of the equation, if there are two.
fn square_root_deviation(inverse: f64, g: f64) -> f64 {
    let discriminant = 1.0 - UP * inverse * inverse * g;
    if discriminant > 1e-6 {
        UP * inverse * g / (1.0 + discriminant.sqrt())
    } else {
        f64::INFINITY
    }
}

/// Deviations of a computed square root `s` from the exact one that come from rounding and
/// from truncation, from bounds of the norm of `1 / s` and of the norms of the two parts
/// of the difference of the exact radicand and the square of `s`.
fn square_root_deviations(inverse: f64, rounding: f64, truncation: f64) -> (f64, f64) {
    let error = square_root_deviation(inverse, rounding);
    // The inverse of the root without the truncation.
    let distance = 1.0 - inverse * error;
    let rest = if distance > 1e-6 {
        square_root_deviation(UP * inverse / distance, truncation)
    } else {
        f64::INFINITY
    };
    (error, rest)
}

/// What binary64 loses of sums of `terms` products of two lists, at most as many as they
/// have terms, whose norms are `p` and `q`: factors and products below the normal range.
fn lost_products(terms: usize, p: f64, q: f64) -> f64 {
    if p > 0.0 && q > 0.0 {
        terms as f64 * f64::MIN_POSITIVE * (1.0 + p + q)
    } else {
        0.0
    }
}

/// Norm of the polynomial `e` in `p q = (terms of degree below N) + m^N e` for a polynomial
/// `p` and the polynomial `q` of `N` coefficients. The products of every degree are added
/// with their signs; what binary64 rounds and loses of them is included.
fn products_beyond(p: &[f64], q: &[f64]) -> f64 {
    let degree = p.len().saturating_sub(1);
    let last = &q[q.len() - degree.min(q.len())..];
    let rounding = (last.len() + 4) as f64 * f64::EPSILON;
    let mut sum = 0.0_f64;
    for k in 1..=degree {
        let (mut value, mut moduli) = (0.0_f64, 0.0_f64);
        for (p, q) in p[k..].iter().zip(last.iter().rev()) {
            let product = p * q;
            value += product;
            moduli += product.abs();
        }
        sum += value.abs() + rounding * moduli;
    }
    let size = |values: &[f64]| values.iter().map(|value| value.abs()).sum::<f64>();
    let first = degree.min(1);
    UP * (sum + lost_products(degree * last.len(), size(&p[first..]), size(last)))
}

/// The same norm for the square of a polynomial with `N` real and imaginary parts.
fn square_beyond(real: &[f64], imaginary: &[f64]) -> f64 {
    let length = real.len();
    let rounding = (2 * length + 4) as f64 * f64::EPSILON;
    let mut sum = 0.0_f64;
    for k in 1..length {
        let (mut x, mut y, mut moduli) = (0.0_f64, 0.0_f64, 0.0_f64);
        for (i, j) in (k..length).zip((k..length).rev()) {
            let (a, b) = (real[i] * real[j], imaginary[i] * imaginary[j]);
            let c = 2.0 * real[i] * imaginary[j];
            x += a - b;
            y += c;
            moduli += a.abs() + b.abs() + c.abs();
        }
        sum += f64::hypot(x, y) + rounding * moduli;
    }
    let size = |values: &[f64]| values.iter().skip(1).map(|value| value.abs()).sum::<f64>();
    let size = size(real) + size(imaginary);
    UP * (sum + lost_products(4 * length * length, size, size))
}

impl<N: Clone> Polynomial<N> {
    /// A polynomial with a bound of the norm of the errors of its coefficients.
    fn new<A: RealArithmetic<Number = N>>(ar: A, series: Vec<N>, error: f64) -> Self {
        Self {
            double: signed_moduli(ar, &series),
            all: Tracked {
                size: norm(ar, &series),
                error,
                rest: 0.0,
                series,
            },
        }
    }

    /// Its terms below a degree.
    fn truncated<A: RealArithmetic<Number = N>>(&self, ar: A, order: usize) -> Tracked<N> {
        let mut series = self.all.series.clone();
        series.resize(order, ar.zero());
        let complete = self.double.len() <= order;
        Tracked {
            size: if complete {
                self.all.size
            } else {
                norm(ar, &series)
            },
            error: self.all.error,
            rest: UP * self.double.iter().skip(order).map(|x| x.abs()).sum::<f64>(),
            series,
        }
    }

    /// Its product with a series, to the length of the latter.
    fn times<A: RealArithmetic<Number = N>>(&self, ar: A, series: &Tracked<N>) -> Tracked<N> {
        let product = ar.polynomial_product(&self.all.series, &series.series);
        Tracked {
            size: norm(ar, &product),
            error: product_error_bound(ar, &self.all, series),
            rest: UP
                * (products_beyond(&self.double, &signed_moduli(ar, &series.series))
                    + size_product(self.all.size + self.all.error, series.rest)),
            series: product,
        }
    }
}

impl<N: Clone> Tracked<N> {
    /// The product with another series of the same length.
    fn times<A: RealArithmetic<Number = N>>(&self, ar: A, other: &Self) -> Self {
        let product = ar.polynomial_product(&self.series, &other.series);
        let beyond = products_beyond(
            &signed_moduli(ar, &self.series),
            &signed_moduli(ar, &other.series),
        );
        Self {
            size: norm(ar, &product),
            error: product_error_bound(ar, self, other),
            rest: UP
                * (beyond
                    + size_product(self.rest, other.size + other.error + other.rest)
                    + size_product(self.size + self.error, other.rest)),
            series: product,
        }
    }

    /// Divide by a power of a factor.
    fn divide<A: RealArithmetic<Number = N>>(
        &mut self,
        ar: A,
        factor: &FactorSeries<N>,
        power: u32,
    ) {
        let divisor = &factor.normalized;
        if divisor.double.len() <= 1 {
            return;
        }
        for _ in 0..power {
            let before = self.size;
            ar.divide(&mut self.series, &divisor.all.series);
            self.size = norm(ar, &self.series);
            self.error = factor.inverse
                * (self.error
                    + divisor.all.error * self.size
                    + ar.rounding(before + divisor.all.size * self.size));
            let last = self.series.len().saturating_sub(divisor.double.len() - 1);
            let last = signed_moduli(ar, &self.series[last..]);
            let beyond = products_beyond(&divisor.double, &last);
            self.rest = UP * size_product(factor.inverse, self.rest + beyond);
        }
    }
}

impl<N: Clone> FactorSeries<N> {
    /// `F / F(center)` of an exact polynomial in the chart variable.
    fn new<A: RealArithmetic<Number = N>>(ar: A, exact: &[Integer]) -> Self {
        let exponent = ar.scale_of(&exact[0]);
        let leading = ar.integer(&exact[0], -exponent);
        let series = exact
            .iter()
            .enumerate()
            .map(|(power, coefficient)| {
                if power == 0 {
                    ar.one()
                } else {
                    ar.div(&ar.integer(coefficient, -exponent), &leading)
                }
            })
            .collect::<Vec<_>>();
        let size = norm(ar, &series);
        // Two conversions and one division.
        let error = ar.operation(3.0 * (size - 1.0).max(0.0));
        let normalized = Polynomial::new(ar, series, error);
        Self {
            inverse: inverse_norm(&normalized.double, &[]),
            normalized,
        }
    }

    /// The square root with leading coefficient one, to a length.
    fn square_root<A: RealArithmetic<Number = N>>(&self, ar: A, order: usize) -> Tracked<N> {
        let source = self.normalized.truncated(ar, order);
        let two = ar.small(2);
        let mut series = Vec::with_capacity(order);
        series.push(ar.one());
        for k in 1..order {
            let mut value = source.series[k].clone();
            for j in 1..k {
                value = ar.sub(&value, &ar.mul(&series[j], &series[k - j]));
            }
            series.push(ar.div(&value, &two));
        }
        let size = norm(ar, &series);
        let double = signed_moduli(ar, &series);
        let (error, rest) = square_root_deviations(
            inverse_norm(&double, &[]),
            source.error + 2.0 * ar.rounding(size * size),
            source.rest + square_beyond(&double, &vec![0.0; order]),
        );
        Tracked {
            series,
            size,
            error,
            rest,
        }
    }
}

impl<N: Clone> RootSeries<N> {
    /// The square root with leading coefficient one of `a + i b`, of series with leading
    /// coefficients one and zero.
    fn new<A: RealArithmetic<Number = N>>(ar: A, a: &Tracked<N>, b: &Tracked<N>) -> Self {
        let two = ar.small(2);
        let mut real = vec![ar.one()];
        let mut imaginary = vec![ar.zero()];
        for k in 1..a.series.len() {
            let mut u = a.series[k].clone();
            let mut v = b.series[k].clone();
            for j in 1..k {
                let (p, q) = complex_product(
                    ar,
                    (&real[j], &imaginary[j]),
                    (&real[k - j], &imaginary[k - j]),
                );
                u = ar.sub(&u, &p);
                v = ar.sub(&v, &q);
            }
            real.push(ar.div(&u, &two));
            imaginary.push(ar.div(&v, &two));
        }
        let (x, y) = (signed_moduli(ar, &real), signed_moduli(ar, &imaginary));
        let (real_size, imaginary_size) = (norm(ar, &real), norm(ar, &imaginary));
        let size = real_size + imaginary_size;
        // The deviations of both parts are at most those of the root.
        let (error, rest) = square_root_deviations(
            inverse_norm(&x, &y),
            a.error + b.error + 4.0 * ar.rounding(size * size),
            a.rest + b.rest + square_beyond(&x, &y),
        );
        let tracked = |series, size| Tracked {
            series,
            size,
            error,
            rest,
        };
        Self {
            real: tracked(real, real_size),
            imaginary: tracked(imaginary, imaginary_size),
        }
    }

    /// The product with another one.
    fn times<A: RealArithmetic<Number = N>>(&self, ar: A, other: &Self) -> Self {
        let combined = |p: Tracked<N>, q: Tracked<N>, subtract: bool| {
            let series = p
                .series
                .iter()
                .zip(&q.series)
                .map(|(x, y)| if subtract { ar.sub(x, y) } else { ar.add(x, y) })
                .collect::<Vec<_>>();
            Tracked {
                error: p.error + q.error + ar.operation(p.size + q.size),
                size: norm(ar, &series),
                rest: p.rest + q.rest,
                series,
            }
        };
        let (a, b, c, d) = (&self.real, &self.imaginary, &other.real, &other.imaginary);
        Self {
            real: combined(a.times(ar, c), b.times(ar, d), true),
            imaginary: combined(a.times(ar, d), b.times(ar, c), false),
        }
    }

    /// The product with a real series.
    fn times_real<A: RealArithmetic<Number = N>>(&self, ar: A, factor: &Tracked<N>) -> Self {
        Self {
            real: self.real.times(ar, factor),
            imaginary: self.imaginary.times(ar, factor),
        }
    }
}

impl<'a, A: RealArithmetic> Numbers<'a, A> {
    pub(super) fn new(ar: A, kernel: &'a AlgebraicKernel, segment: &'a Segment<'a>) -> Self {
        let connection = segment.connection;
        // `prod_v q_v^(e_v)` over the segment's bases. With one base this is
        // `q^e` or `1 / q^|e|`, each rounded once.
        let mut powers = BTreeMap::<Vec<i64>, Scaled<A::Number>>::new();
        let mut power = |exponents: &[i64]| {
            powers
                .entry(exponents.to_vec())
                .or_insert_with(|| {
                    let (numerator, denominator) = segment.scale_parts(exponents);
                    let one = Scaled {
                        value: ar.one(),
                        exponent: 0,
                    };
                    match (numerator.is_one(), denominator.is_one()) {
                        (_, true) => ar.scaled(&numerator),
                        (true, false) => ar.scaled_div(&one, &ar.scaled(&denominator)),
                        (false, false) => {
                            ar.scaled_div(&ar.scaled(&numerator), &ar.scaled(&denominator))
                        }
                    }
                })
                .clone()
        };
        let constants = connection
            .terms
            .iter()
            .zip(&segment.numerators)
            .map(|(term, line)| {
                (!line.coefficients.is_empty() || !line.imaginary.is_empty()).then(|| {
                    ar.scaled_mul(
                        &ar.scaled_rational(&term.constant),
                        &power(line.power.as_slice()),
                    )
                })
            })
            .collect();
        let radicands = connection
            .roots
            .iter()
            .zip(&segment.radicands)
            .enumerate()
            .map(|(index, (root, line))| {
                let degree = |factor: usize| connection.factors[factor].degree as i64;
                let constant = match &root.radicand {
                    Radicand::Real { constant, .. } | Radicand::Complex { constant, .. } => {
                        constant
                    }
                };
                if let Some(complex) = &segment.complex {
                    let exponent = complex.roots[index].exponent.as_slice();
                    return ar.scaled_mul(&ar.scaled_rational(constant), &power(exponent));
                }
                let (constant, exponent) = match (&root.radicand, line) {
                    (Radicand::Real { constant, factors }, _) => (
                        constant,
                        -factors
                            .iter()
                            .map(|&(factor, power)| degree(factor) * i64::from(power))
                            .sum::<i64>(),
                    ),
                    (
                        Radicand::Complex {
                            constant,
                            denominator,
                            ..
                        },
                        line,
                    ) => (
                        constant,
                        denominator
                            .iter()
                            .map(|&(factor, power)| degree(factor) * i64::from(power))
                            .sum::<i64>()
                            - line.as_ref().map_or(0, |line| line.2 as i64),
                    ),
                };
                ar.scaled_mul(&ar.scaled_rational(constant), &power(&[exponent][..]))
            })
            .collect();
        Self {
            ar,
            kernel,
            segment,
            constants,
            radicands,
        }
    }

    /// A scaled number as a plain one. In double-double arithmetic it lies in
    /// the domain, or the run restarts in MPFR arithmetic.
    fn plain(&self, value: &Scaled<A::Number>, what: &str) -> Result<A::Number> {
        let plain = self.ar.shifted(&value.value, value.exponent);
        if self.ar.bounded()
            && !self.ar.is_zero(&value.value)
            && !in_domain(self.ar.magnitude(&plain))
        {
            return Err(outside_double_double(what));
        }
        Ok(plain)
    }

    /// Principal square root of a complex number; `x + i 0` with `x < 0` has
    /// the root `+i sqrt(-x)`.
    fn complex_sqrt(&self, x: &A::Number, y: &A::Number) -> Result<(A::Number, A::Number)> {
        let ar = self.ar;
        if ar.is_zero(x) && ar.is_zero(y) {
            return Err(Error::Numerical("square-root branch point".into()));
        }
        if ar.is_zero(y) {
            return Ok(if ar.is_negative(x) {
                (ar.zero(), ar.sqrt(&ar.neg(x)))
            } else {
                (ar.sqrt(x), ar.zero())
            });
        }
        let two = ar.small(2);
        let modulus = ar.sqrt(&ar.add(&ar.mul(x, x), &ar.mul(y, y)));
        Ok(if ar.is_negative(x) {
            let v = ar.sqrt(&ar.div(&ar.sub(&modulus, x), &two));
            let v = if ar.is_negative(y) { ar.neg(&v) } else { v };
            (ar.div(y, &ar.mul(&two, &v)), v)
        } else {
            let u = ar.sqrt(&ar.div(&ar.add(&modulus, x), &two));
            let v = ar.div(y, &ar.mul(&two, &u));
            (u, v)
        })
    }

    /// The principal value of every root at a point with the number of
    /// half turns of its phase, or the complex principal value.
    fn principal_root(
        &self,
        index: usize,
        at: &Dyadic,
        factors: &[Scaled<A::Number>],
    ) -> Result<RootValue<A::Number>> {
        let ar = self.ar;
        let root = &self.segment.connection.roots[index];
        match (&root.radicand, self.root_line(index)) {
            (_, Some((real, imaginary, denominator))) => {
                let part = |coefficients: &[Integer]| {
                    let exact = line_value(coefficients, at);
                    let degree = coefficients.len().saturating_sub(1);
                    let mut value = ar.scaled(&exact);
                    value.exponent -= (at.bits * degree) as i64;
                    value = ar.scaled_mul(&value, &self.radicands[index]);
                    for &(factor, power) in denominator {
                        for _ in 0..power {
                            value = ar.scaled_div(&value, &factors[factor]);
                        }
                    }
                    self.plain(&value, "the value of a registered radicand")
                };
                let (x, y) = (part(real)?, part(imaginary)?);
                let (real, imaginary) = self.complex_sqrt(&x, &y)?;
                Ok(RootValue::Complex { real, imaginary })
            }
            (Radicand::Complex { .. }, None) => {
                Err(Error::Numerical("missing complex radicand".into()))
            }
            (
                Radicand::Real {
                    factors: powers, ..
                },
                None,
            ) => {
                let mut value = self.radicands[index].clone();
                for &(factor, power) in powers {
                    for _ in 0..power.unsigned_abs() {
                        value = if power > 0 {
                            ar.scaled_mul(&value, &factors[factor])
                        } else {
                            ar.scaled_div(&value, &factors[factor])
                        };
                    }
                }
                let imaginary = ar.is_negative(&value.value);
                if imaginary {
                    value.value = ar.neg(&value.value);
                }
                Ok(RootValue::Real {
                    imaginary,
                    modulus: ar.scaled_sqrt(&value),
                })
            }
        }
    }

    /// The radicand of a root that is followed by its value, `constant * q^exponent *
    /// (real + i imaginary) / prod factor^power` with the restricted factors: every root
    /// on a complex segment, and the roots of complex radicands on a real one.
    #[allow(clippy::type_complexity)]
    fn root_line(&self, index: usize) -> Option<(&[Integer], &[Integer], &[(usize, u32)])> {
        if let Some(complex) = &self.segment.complex {
            let root = &complex.roots[index];
            return Some((&root.real, &root.imaginary, &root.denominator));
        }
        match (
            &self.segment.connection.roots[index].radicand,
            &self.segment.radicands[index],
        ) {
            (Radicand::Complex { denominator, .. }, Some((real, imaginary, _))) => {
                Some((real, imaginary, denominator))
            }
            _ => None,
        }
    }

    /// How products of roots and denominators become series on this segment.
    fn plan(&self) -> &'a Plan {
        if self.segment.complex.is_some() {
            &self.kernel.complex_plan
        } else {
            &self.kernel.real_plan
        }
    }

    fn factor_values(&self, at: &Dyadic) -> Result<Vec<Scaled<A::Number>>> {
        self.segment
            .factors
            .iter()
            .map(|coefficients| {
                let exact = line_value(coefficients, at);
                if exact.is_zero() {
                    return Err(Error::Numerical(
                        "a chart point lies on a singular surface of the connection".into(),
                    ));
                }
                let mut value = self.ar.scaled(&exact);
                value.exponent -= (at.bits * (coefficients.len() - 1)) as i64;
                Ok(value)
            })
            .collect()
    }

    /// Initial sheets of the roots at the start of the segment.
    pub(super) fn initial_states(
        &self,
        germ: Option<&RootGerm>,
    ) -> Result<Vec<RootState<A::Number>>> {
        let at = Dyadic {
            numerator: Integer::zero(),
            bits: 0,
        };
        let factors = self.factor_values(&at)?;
        self.segment
            .connection
            .roots
            .iter()
            .enumerate()
            .map(|(index, root)| {
                let opposite = germ
                    .and_then(|germ| germ.sheets.get(&root.symbol))
                    .is_some_and(|sheet| *sheet == RootSheet::Opposite);
                Ok(match self.principal_root(index, &at, &factors)? {
                    RootValue::Real { .. } => RootState::Real { opposite },
                    RootValue::Complex { real, imaginary } if opposite => RootState::Complex {
                        real: self.ar.neg(&real),
                        imaginary: self.ar.neg(&imaginary),
                    },
                    RootValue::Complex { real, imaginary } => {
                        RootState::Complex { real, imaginary }
                    }
                })
            })
            .collect()
    }

    /// Sheets of the roots relative to the principal ones at a point.
    pub(super) fn sheets(
        &self,
        at: &Dyadic,
        states: &[RootState<A::Number>],
    ) -> Result<BTreeMap<Symbol, RootSheet>> {
        let ar = self.ar;
        let factors = self.factor_values(at)?;
        self.segment
            .connection
            .roots
            .iter()
            .zip(states)
            .enumerate()
            .map(|(index, (root, state))| {
                let sheet = match (state, self.principal_root(index, at, &factors)?) {
                    (RootState::Real { opposite: false }, _) => RootSheet::Principal,
                    (RootState::Real { opposite: true }, _) => RootSheet::Opposite,
                    (
                        RootState::Complex { real, imaginary },
                        RootValue::Complex {
                            real: x,
                            imaginary: y,
                        },
                    ) => {
                        let distance = |sign: bool| {
                            let difference = |a: &A::Number, b: &A::Number| {
                                ar.magnitude(&if sign { ar.sub(a, b) } else { ar.add(a, b) })
                            };
                            difference(real, &x).hypot(difference(imaginary, &y))
                        };
                        let scale = ar.magnitude(&x).hypot(ar.magnitude(&y));
                        if distance(true) * 4.0 < scale {
                            RootSheet::Principal
                        } else if distance(false) * 4.0 < scale {
                            RootSheet::Opposite
                        } else {
                            return Err(Error::Accuracy(
                                "transported root sheet is ambiguous".into(),
                            ));
                        }
                    }
                    (RootState::Complex { .. }, RootValue::Real { .. }) => {
                        return Err(Error::Numerical("root registry changed".into()));
                    }
                };
                Ok((root.symbol, sheet))
            })
            .collect()
    }

    /// Factors, roots and root products at an exact point of the segment.
    /// `states` selects the sheets: the sign of a real root, and for a complex
    /// one the value that its continuation predicts.
    pub(super) fn point(
        &self,
        at: &Dyadic,
        states: &[RootState<A::Number>],
    ) -> Result<Point<A::Number>> {
        let ar = self.ar;
        let connection = self.segment.connection;
        let factors = self.factor_values(at)?;
        let one = Scaled {
            value: ar.one(),
            exponent: 0,
        };
        let inverse_powers = factors
            .iter()
            .zip(&self.kernel.largest_powers)
            .map(|(value, &largest)| {
                let mut powers: Vec<Scaled<A::Number>> = Vec::with_capacity(largest as usize);
                for _ in 0..largest {
                    powers.push(ar.scaled_div(powers.last().unwrap_or(&one), value));
                }
                powers
            })
            .collect();
        let mut roots = Vec::with_capacity(states.len());
        for (index, state) in states.iter().enumerate() {
            let principal = self.principal_root(index, at, &factors)?;
            roots.push(match (principal, state) {
                (
                    RootValue::Real {
                        imaginary,
                        mut modulus,
                    },
                    RootState::Real { opposite },
                ) => {
                    if *opposite {
                        modulus.value = ar.neg(&modulus.value);
                    }
                    RootValue::Real { imaginary, modulus }
                }
                (
                    RootValue::Complex { real, imaginary },
                    RootState::Complex {
                        real: x,
                        imaginary: y,
                    },
                ) => {
                    let distance = |sign: bool| {
                        let difference = |a: &A::Number, b: &A::Number| {
                            ar.magnitude(&if sign { ar.sub(a, b) } else { ar.add(a, b) })
                        };
                        difference(&real, x).hypot(difference(&imaginary, y))
                    };
                    let (near, far) = (distance(true), distance(false));
                    if near * 4.0 < far {
                        RootValue::Complex { real, imaginary }
                    } else if far * 4.0 < near {
                        RootValue::Complex {
                            real: ar.neg(&real),
                            imaginary: ar.neg(&imaginary),
                        }
                    } else {
                        return Err(Error::Accuracy(
                            "continued square root does not select a sheet at this chart point"
                                .into(),
                        ));
                    }
                }
                _ => return Err(Error::Numerical("root registry changed".into())),
            });
        }
        let monomials = connection
            .monomials
            .iter()
            .map(|monomial| {
                let mut value = MonomialValue {
                    phase: 0,
                    modulus: one.clone(),
                    complex: None,
                };
                for &root in monomial {
                    match &roots[root] {
                        RootValue::Real { imaginary, modulus } => {
                            value.phase += u8::from(*imaginary);
                            value.modulus = ar.scaled_mul(&value.modulus, modulus);
                        }
                        RootValue::Complex { real, imaginary } => {
                            let product = match value.complex {
                                None => (real.clone(), imaginary.clone()),
                                Some((x, y)) => complex_product(ar, (&x, &y), (real, imaginary)),
                            };
                            let (product, exponent) = balanced(ar, product);
                            value.modulus.exponent += exponent;
                            value.complex = Some(product);
                        }
                    }
                }
                value.phase %= 4;
                value
            })
            .collect();
        Ok(Point {
            inverse_powers,
            roots,
            monomials,
        })
    }

    /// The constant of one term at a point: everything but its numerator, the
    /// phase and the complex roots.
    fn term_constant(&self, index: usize, point: &Point<A::Number>) -> Option<Scaled<A::Number>> {
        let ar = self.ar;
        let term = &self.segment.connection.terms[index];
        let mut value = ar.scaled_mul(
            self.constants[index].as_ref()?,
            &point.monomials[term.monomial].modulus,
        );
        for &(factor, power) in &term.denominator {
            value = ar.scaled_mul(&value, &point.inverse_powers[factor][power as usize - 1]);
        }
        Some(value)
    }

    /// Real and imaginary part of every position through `count` epsilon
    /// orders at an exact point, times `unit`, from the exact numerators there.
    pub(super) fn matrix_at(
        &self,
        at: &Dyadic,
        unit: &Scaled<A::Number>,
        count: usize,
        point: &Point<A::Number>,
    ) -> Result<Vec<(A::Number, A::Number)>> {
        let ar = self.ar;
        let connection = self.segment.connection;
        let mut result = Vec::with_capacity(connection.positions.len());
        for position in &connection.positions {
            let mut sums = (ar.zero(), ar.zero());
            if position.order < count {
                for index in position.terms.clone() {
                    let Some(constant) = self.term_constant(index, point) else {
                        continue;
                    };
                    let line = &self.segment.numerators[index];
                    let term = &connection.terms[index];
                    let monomial = &point.monomials[term.monomial];
                    let (x, y) = if line.imaginary.is_empty() {
                        let coefficients = &line.coefficients;
                        let mut numerator = ar.scaled(&line_value(coefficients, at));
                        numerator.exponent -= (at.bits * (coefficients.len() - 1)) as i64;
                        if ar.is_zero(&numerator.value) {
                            continue;
                        }
                        let value = ar.scaled_mul(&ar.scaled_mul(&constant, &numerator), unit);
                        let value = self.plain(&value, "an entry of the connection")?;
                        match &monomial.complex {
                            None => (value, ar.zero()),
                            Some((x, y)) => (ar.mul(&value, x), ar.mul(&value, y)),
                        }
                    } else {
                        // A complex numerator, on a complex segment.
                        let part = |coefficients: &[Integer]| -> Result<A::Number> {
                            if coefficients.is_empty() {
                                return Ok(ar.zero());
                            }
                            let mut numerator = ar.scaled(&line_value(coefficients, at));
                            numerator.exponent -= (at.bits * (coefficients.len() - 1)) as i64;
                            if ar.is_zero(&numerator.value) {
                                return Ok(ar.zero());
                            }
                            let value = ar.scaled_mul(&ar.scaled_mul(&constant, &numerator), unit);
                            self.plain(&value, "an entry of the connection")
                        };
                        let (u, v) = (part(&line.coefficients)?, part(&line.imaginary)?);
                        if ar.is_zero(&u) && ar.is_zero(&v) {
                            continue;
                        }
                        match &monomial.complex {
                            None => (u, v),
                            Some((x, y)) => complex_product(ar, (&u, &v), (x, y)),
                        }
                    };
                    let (x, y) = rotated(ar, monomial.phase + u8::from(term.imaginary), x, y);
                    sums = (ar.add(&sums.0, &x), ar.add(&sums.1, &y));
                }
            }
            result.push(sums);
        }
        Ok(result)
    }

    /// Series of every complex root over its value at the center.
    fn complex_roots(
        &self,
        factors: &[Option<FactorSeries<A::Number>>],
        center: &Integer,
        unit: &Integer,
        bits: usize,
        order: usize,
    ) -> Result<Vec<Option<RootSeries<A::Number>>>> {
        let ar = self.ar;
        (0..self.segment.connection.roots.len())
            .map(|index| {
                let Some((real, imaginary, denominator)) = self.root_line(index) else {
                    return Ok(None);
                };
                let degree = real.len().max(imaginary.len()) - 1;
                // Both parts over one power of two.
                let part = |coefficients: &[Integer]| {
                    let mut padded = coefficients.to_vec();
                    padded.resize(degree + 1, Integer::zero());
                    shifted(&padded, center, unit, bits)
                };
                let (x, y) = (part(real), part(imaginary));
                let exponent = ar.scale_of(&x[0]).max(ar.scale_of(&y[0]));
                let numbers = |exact: &[Integer]| {
                    exact
                        .iter()
                        .map(|c| ar.integer(c, -exponent))
                        .collect::<Vec<_>>()
                };
                let (x, y) = (numbers(&x), numbers(&y));
                let square = ar.add(&ar.mul(&x[0], &x[0]), &ar.mul(&y[0], &y[0]));
                let mut a = Vec::with_capacity(degree + 1);
                let mut b = Vec::with_capacity(degree + 1);
                for (u, v) in x.iter().zip(&y) {
                    // (u + i v) / (x0 + i y0)
                    let re = ar.add(&ar.mul(u, &x[0]), &ar.mul(v, &y[0]));
                    let im = ar.sub(&ar.mul(v, &x[0]), &ar.mul(u, &y[0]));
                    a.push(ar.div(&re, &square));
                    b.push(ar.div(&im, &square));
                }
                let error = ar.operation(8.0 * (norm(ar, &a) + norm(ar, &b)));
                let mut a = Polynomial::new(ar, a, error).truncated(ar, order);
                let mut b = Polynomial::new(ar, b, error).truncated(ar, order);
                for &(factor, power) in denominator {
                    let factor = factors[factor].as_ref().ok_or_else(|| {
                        Error::Numerical("missing factor of a complex radicand".into())
                    })?;
                    a.divide(ar, factor, power);
                    b.divide(ar, factor, power);
                }
                Ok(Some(RootSeries::new(ar, &a, &b)))
            })
            .collect()
    }

    /// The connection through `count` epsilon orders as series of `order`
    /// coefficients in `m`, with `l = center + unit m`.
    pub(super) fn chart_series(
        &self,
        center: &Dyadic,
        unit: &Dyadic,
        count: usize,
        order: usize,
        point: &Point<A::Number>,
        context: &RunContext,
    ) -> Result<ChartSeries<A::Number>> {
        let ar = self.ar;
        let connection = self.segment.connection;
        let bits = center.bits.max(unit.bits);
        let (center, unit) = (center.over(bits), unit.over(bits));
        let factors = self
            .segment
            .factors
            .iter()
            .zip(&self.plan().used_factors)
            .map(|(coefficients, &used)| {
                used.then(|| FactorSeries::new(ar, &shifted(coefficients, &center, &unit, bits)))
            })
            .collect::<Vec<_>>();
        let complex_roots = self.complex_roots(&factors, &center, &unit, bits, order)?;
        // Products of square roots of factors, each from a shorter product.
        let mut products: Vec<Tracked<A::Number>> =
            Vec::with_capacity(self.kernel.root_products.len());
        let mut square_roots = BTreeMap::<usize, Tracked<A::Number>>::new();
        // A complex segment has no products of square roots of factors: all its roots
        // are followed by their values.
        let root_products: &[(Option<usize>, usize)] = if self.segment.complex.is_some() {
            &[]
        } else {
            &self.kernel.root_products
        };
        for &(previous, factor) in root_products {
            let root = match square_roots.get(&factor) {
                Some(root) => root,
                None => {
                    let series = factors[factor]
                        .as_ref()
                        .ok_or_else(|| Error::Numerical("missing factor of a radicand".into()))?;
                    square_roots
                        .entry(factor)
                        .or_insert_with(|| series.square_root(ar, order))
                }
            };
            let product = match previous {
                None => root.clone(),
                Some(previous) => products[previous].times(ar, root),
            };
            products.push(product);
        }
        let monomials = self
            .plan()
            .monomials
            .iter()
            .map(|monomial| {
                let mut complex: Option<RootSeries<A::Number>> = None;
                for &root in &monomial.complex {
                    let root = complex_roots[root]
                        .as_ref()
                        .ok_or_else(|| Error::Numerical("missing complex root".into()))?;
                    complex = Some(match complex {
                        None => root.clone(),
                        Some(product) => product.times(ar, root),
                    });
                }
                Ok(match (complex, monomial.product) {
                    (None, None) => MonomialSeries::One,
                    (None, Some(product)) => MonomialSeries::Real(product),
                    (Some(root), product) => {
                        let root = match product {
                            None => root,
                            Some(product) => root.times_real(ar, &products[product]),
                        };
                        let (x, y) = (root.real, root.imaginary);
                        MonomialSeries::Complex {
                            size: x.size + y.size,
                            error: x.error + y.error,
                            rest: x.rest + y.rest,
                            real: x.series,
                            imaginary: y.series,
                        }
                    }
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let scaled_unit = {
            let mut value = ar.scaled(&unit);
            value.exponent -= bits as i64;
            value
        };
        let mut couplings = Vec::new();
        let mut matrix = Vec::new();
        let mut errors = Vec::new();
        let mut rests = Vec::new();
        let mut beyond = (0..connection.roots.len())
            .filter_map(|index| self.root_line(index))
            .any(|(real, imaginary, _)| real.len().max(imaginary.len()) > order);
        let mut bounded = complex_roots
            .iter()
            .flatten()
            .all(|root| root.real.rest.is_finite());
        let mut rows = Vec::with_capacity(connection.dimension);
        let mut positions = connection.positions.iter().enumerate().peekable();
        for row in 0..connection.dimension {
            context.cancellation.check()?;
            let start = couplings.len();
            while let Some((position_index, position)) =
                positions.next_if(|(_, position)| position.row == row)
            {
                if position.order >= count {
                    continue;
                }
                // Real and imaginary part of the entry.
                let mut sums: [Option<Vec<A::Number>>; 2] = [None, None];
                let mut sum_errors = [0.0_f64; 2];
                let mut sum_rests = [0.0_f64; 2];
                for index in position.terms.clone() {
                    let Some(constant) = self.term_constant(index, point) else {
                        continue;
                    };
                    let term = &connection.terms[index];
                    let line = &self.segment.numerators[index];
                    // Both parts of a complex numerator at one degree, over one power of
                    // two; a real one as it is.
                    let length = line.coefficients.len().max(line.imaginary.len());
                    let exact_parts = [&line.coefficients, &line.imaginary]
                        .into_iter()
                        .enumerate()
                        .filter(|(_, part)| !part.is_empty())
                        .map(|(turns, part)| {
                            let exact = if line.imaginary.is_empty() {
                                shifted(part, &center, &unit, bits)
                            } else {
                                let mut padded = part.clone();
                                padded.resize(length, Integer::zero());
                                shifted(&padded, &center, &unit, bits)
                            };
                            (turns as u8, exact)
                        })
                        .collect::<Vec<_>>();
                    let exponent = exact_parts
                        .iter()
                        .flat_map(|(_, exact)| exact.iter().map(|c| ar.scale_of(c)))
                        .max()
                        .unwrap_or(0);
                    let mut constant = ar.scaled_mul(&constant, &scaled_unit);
                    constant.exponent += exponent - (bits * (exact_parts[0].1.len() - 1)) as i64;
                    let constant = self.plain(&constant, "a constant of the connection")?;
                    let numerators = exact_parts
                        .iter()
                        .map(|(turns, exact)| {
                            let series = exact
                                .iter()
                                .map(|c| ar.integer(c, -exponent))
                                .collect::<Vec<_>>();
                            let error = ar.operation(norm(ar, &series));
                            (*turns, Polynomial::new(ar, series, error))
                        })
                        .collect::<Vec<_>>();
                    for (_, numerator) in &numerators {
                        beyond |= numerator.double.len() > order;
                    }
                    let base_phase =
                        point.monomials[term.monomial].phase + u8::from(term.imaginary);
                    // `weight` is the modulus of the whole constant, of which
                    // `factor` is the real or imaginary part.
                    let mut contribution = |part: usize,
                                            negative: bool,
                                            series: &Tracked<A::Number>,
                                            factor: &A::Number,
                                            weight: f64|
                     -> Result<()> {
                        // The constant's own roundings: conversions, powers
                        // and products of the factors and roots.
                        let size = mul_up(weight, series.size);
                        if ar.bounded()
                            && series.size > 0.0
                            && !(in_domain(weight) && in_domain(size))
                        {
                            return Err(outside_double_double("an entry of the connection"));
                        }
                        sum_errors[part] += mul_up(weight, series.error)
                            + ar.operation(self.plan().operations[index] * size);
                        let rest = mul_up(weight, series.rest);
                        bounded &= rest.is_finite() || !weight.is_finite();
                        sum_rests[part] += rest;
                        let sum = sums[part].get_or_insert_with(|| vec![ar.zero(); order]);
                        for (total, value) in sum.iter_mut().zip(&series.series) {
                            let value = ar.mul(factor, value);
                            *total = if negative {
                                ar.sub(total, &value)
                            } else {
                                ar.add(total, &value)
                            };
                        }
                        Ok(())
                    };
                    let reduce = |mut series: Tracked<A::Number>| {
                        for &(factor, power) in &self.plan().term_powers[index] {
                            let Some(factor) = &factors[factor] else {
                                continue;
                            };
                            if power > 0 {
                                series.divide(ar, factor, power as u32);
                            } else {
                                for _ in 0..power.unsigned_abs() {
                                    series = factor.normalized.times(ar, &series);
                                }
                            }
                        }
                        series
                    };
                    for (turns, numerator) in &numerators {
                        let phase = base_phase + turns;
                        match &monomials[term.monomial] {
                            MonomialSeries::One => {
                                let series = reduce(numerator.truncated(ar, order));
                                contribution(
                                    usize::from(phase % 2),
                                    phase % 4 >= 2,
                                    &series,
                                    &constant,
                                    ar.magnitude(&constant),
                                )?;
                            }
                            MonomialSeries::Real(product) => {
                                let series = reduce(numerator.times(ar, &products[*product]));
                                contribution(
                                    usize::from(phase % 2),
                                    phase % 4 >= 2,
                                    &series,
                                    &constant,
                                    ar.magnitude(&constant),
                                )?;
                            }
                            MonomialSeries::Complex {
                                real,
                                imaginary,
                                size,
                                error,
                                rest,
                            } => {
                                let (x, y) =
                                    point.monomials[term.monomial].complex.as_ref().ok_or_else(
                                        || Error::Numerical("missing complex root".into()),
                                    )?;
                                let part = |series: &[A::Number]| Tracked {
                                    series: series.to_vec(),
                                    size: *size,
                                    error: *error,
                                    rest: *rest,
                                };
                                let re = reduce(numerator.times(ar, &part(real)));
                                let im = reduce(numerator.times(ar, &part(imaginary)));
                                let (cx, cy) = (ar.mul(&constant, x), ar.mul(&constant, y));
                                let weight = ar.magnitude(&cx).hypot(ar.magnitude(&cy));
                                // i^phase (cx + i cy) (re + i im)
                                let quarter = phase % 4;
                                for (factor, series, turns) in [
                                    (&cx, &re, 0_u8),
                                    (&cy, &re, 1),
                                    (&cx, &im, 1),
                                    (&cy, &im, 2),
                                ] {
                                    if ar.is_zero(factor) {
                                        continue;
                                    }
                                    let turns = (quarter + turns) % 4;
                                    contribution(
                                        usize::from(turns % 2),
                                        turns >= 2,
                                        series,
                                        factor,
                                        weight,
                                    )?;
                                }
                            }
                        }
                    }
                }
                for (part, (sum, (error, rest))) in sums
                    .into_iter()
                    .zip(sum_errors.into_iter().zip(sum_rests))
                    .enumerate()
                {
                    let Some(sum) = sum else {
                        continue;
                    };
                    couplings.push(Coupling {
                        order: position.order,
                        column: position.column,
                        imaginary: part == 1,
                        position: position_index,
                    });
                    errors.push(error);
                    rests.push(UP * rest);
                    matrix.extend(sum);
                }
            }
            rows.push(start..couplings.len());
        }
        Ok(ChartSeries {
            couplings,
            rows,
            matrix,
            errors,
            rests,
            beyond,
            bounded,
            complex_roots,
        })
    }

    /// Predicted values of the roots at the chart variable `m`, from their
    /// values at the center and their series.
    pub(super) fn predicted(
        &self,
        chart: &ChartSeries<A::Number>,
        center: &Point<A::Number>,
        states: &[RootState<A::Number>],
        m: &A::Number,
    ) -> Vec<RootState<A::Number>> {
        let ar = self.ar;
        center
            .roots
            .iter()
            .zip(&chart.complex_roots)
            .zip(states)
            .map(|((value, series), state)| match (value, series) {
                (RootValue::Complex { real, imaginary }, Some(root)) => {
                    let sum = |series: &Tracked<A::Number>| {
                        series
                            .series
                            .iter()
                            .rev()
                            .fold(ar.zero(), |sum, c| ar.add(&ar.mul(&sum, m), c))
                    };
                    let (x, y) = complex_product(
                        ar,
                        (real, imaginary),
                        (&sum(&root.real), &sum(&root.imaginary)),
                    );
                    RootState::Complex {
                        real: x,
                        imaginary: y,
                    }
                }
                _ => state.clone(),
            })
            .collect()
    }

    /// Whether the series of the complex roots tell their sheets at a point of the chart:
    /// the deviation of every series there is small against the root. `power` is `|m|` to
    /// the power that is the Taylor order.
    pub(super) fn tell_sheets(
        &self,
        chart: &ChartSeries<A::Number>,
        center: &Point<A::Number>,
        point: &Point<A::Number>,
        power: f64,
    ) -> bool {
        let modulus = |root: &RootValue<A::Number>| match root {
            RootValue::Real { .. } => 0.0,
            RootValue::Complex { real, imaginary } => {
                f64::hypot(self.ar.magnitude(real), self.ar.magnitude(imaginary))
            }
        };
        center
            .roots
            .iter()
            .zip(&point.roots)
            .zip(&chart.complex_roots)
            .all(|((center, point), series)| {
                series.as_ref().is_none_or(|series| {
                    let deviation = mul_up(series.real.rest, power) + series.real.error;
                    4.0 * mul_up(deviation, modulus(center)) <= modulus(point)
                })
            })
    }
}

fn complex_product<A: RealArithmetic>(
    ar: A,
    (a, b): (&A::Number, &A::Number),
    (c, d): (&A::Number, &A::Number),
) -> (A::Number, A::Number) {
    (
        ar.sub(&ar.mul(a, c), &ar.mul(b, d)),
        ar.add(&ar.mul(a, d), &ar.mul(b, c)),
    )
}

/// A complex number over the power of two that brings its larger part near one, where the
/// range of the arithmetic is limited, and the exponent of that power.
fn balanced<A: RealArithmetic>(
    ar: A,
    (x, y): (A::Number, A::Number),
) -> ((A::Number, A::Number), i64) {
    let exponent = [&x, &y]
        .into_iter()
        .filter(|part| !ar.is_zero(part))
        .map(|part| {
            let part = Scaled {
                value: part.clone(),
                exponent: 0,
            };
            ar.normalized(part).exponent
        })
        .max()
        .unwrap_or(0);
    if exponent == 0 {
        return ((x, y), 0);
    }
    (
        (ar.shifted(&x, -exponent), ar.shifted(&y, -exponent)),
        exponent,
    )
}

/// `i^phase (x + i y)`.
fn rotated<A: RealArithmetic>(
    ar: A,
    phase: u8,
    x: A::Number,
    y: A::Number,
) -> (A::Number, A::Number) {
    match phase % 4 {
        0 => (x, y),
        1 => (ar.neg(&y), x),
        2 => (ar.neg(&x), ar.neg(&y)),
        _ => (y, ar.neg(&x)),
    }
}

/// Bound of the error of a product of two tracked series.
fn product_error_bound<A: RealArithmetic>(
    ar: A,
    a: &Tracked<A::Number>,
    b: &Tracked<A::Number>,
) -> f64 {
    a.error * (b.size + b.error) + a.size * b.error + ar.rounding(a.size * b.size)
}

/// The connection of a chart in row form: every row `i` as
/// `D_i(m) Y_i'(m) = sum_j P_ij(m) Y_j(m)` with polynomials `D_i`, the product of
/// the normalized factors of the row's denominators to their largest powers, and
/// `P_ij`. A chart of `nnz` series to Taylor order `K` costs `O(nnz K^2)`
/// products in the dense recurrence and `O(K sum (deg D_i + deg P_ij))` in this
/// one (see [`super::rows`]).
pub(super) struct RowForm<N> {
    /// `D_i` of every row from its constant one, to at most `order + 1` terms.
    pub(super) denominators: Vec<Vec<N>>,
    /// Of every row: the epsilon order and column of a coupling, whether it
    /// multiplies the imaginary unit, and `P_ij` to at most `order` terms.
    pub(super) numerators: Vec<Vec<RowCoupling<N>>>,
}

/// One polynomial `P_ij` of a [`RowForm`].
pub(super) struct RowCoupling<N> {
    pub(super) order: usize,
    pub(super) column: usize,
    pub(super) imaginary: bool,
    pub(super) polynomial: Vec<N>,
}

/// Product of two polynomials, truncated to `length` terms.
fn truncated_product<A: RealArithmetic>(
    ar: A,
    a: &[A::Number],
    b: &[A::Number],
    length: usize,
) -> Vec<A::Number> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let size = (a.len() + b.len() - 1).min(length);
    let mut result = vec![ar.zero(); size];
    for (i, x) in a.iter().enumerate().take(size) {
        if ar.is_zero(x) {
            continue;
        }
        for (j, y) in b.iter().enumerate().take(size - i) {
            result[i + j] = ar.add(&result[i + j], &ar.mul(x, y));
        }
    }
    result
}

impl<A: RealArithmetic> Numbers<'_, A> {
    /// The row form of the connection in the chart `l = center + unit m`
    /// through `count` epsilon orders, for Taylor order `order`; `None` for a
    /// connection with registered roots, whose entries are not rational on the
    /// segment.
    pub(super) fn row_form(
        &self,
        center: &Dyadic,
        unit: &Dyadic,
        count: usize,
        order: usize,
        point: &Point<A::Number>,
        context: &RunContext,
    ) -> Result<Option<RowForm<A::Number>>> {
        let ar = self.ar;
        let connection = self.segment.connection;
        if !connection.roots.is_empty() {
            return Ok(None);
        }
        let bits = center.bits.max(unit.bits);
        let (center, unit) = (center.over(bits), unit.over(bits));
        let plan = self.plan();
        let factors = self
            .segment
            .factors
            .iter()
            .zip(&plan.used_factors)
            .map(|(coefficients, &used)| {
                used.then(|| {
                    FactorSeries::new(ar, &shifted(coefficients, &center, &unit, bits))
                        .normalized
                        .all
                        .series
                })
            })
            .collect::<Vec<_>>();
        // `F^e` of every factor, truncated to `order + 1` terms.
        let mut powers: Vec<Vec<Vec<A::Number>>> =
            factors.iter().map(|_| vec![vec![ar.one()]]).collect();
        let mut power = |factor: usize, exponent: usize| -> Result<Vec<A::Number>> {
            let base = factors[factor]
                .as_ref()
                .ok_or_else(|| Error::Numerical("a factor of a row is not restricted".into()))?;
            while powers[factor].len() <= exponent {
                let next = truncated_product(ar, powers[factor].last().unwrap(), base, order + 1);
                powers[factor].push(next);
            }
            Ok(powers[factor][exponent].clone())
        };
        let scaled_unit = {
            let mut value = ar.scaled(&unit);
            value.exponent -= bits as i64;
            value
        };
        let mut denominators = Vec::with_capacity(connection.dimension);
        let mut numerators = Vec::with_capacity(connection.dimension);
        for row in 0..connection.dimension {
            context.cancellation.check()?;
            let positions = self.kernel.rows[row]
                .clone()
                .filter(|&index| connection.positions[index].order < count)
                .collect::<Vec<_>>();
            // The largest power of every factor in the denominators of the row.
            let mut largest = BTreeMap::<usize, i32>::new();
            for &index in &positions {
                for term in connection.positions[index].terms.clone() {
                    if self.constants[term].is_none() {
                        continue;
                    }
                    for &(factor, power) in &plan.term_powers[term] {
                        if power > 0 {
                            let entry = largest.entry(factor).or_insert(0);
                            *entry = (*entry).max(power);
                        }
                    }
                }
            }
            let mut denominator = vec![ar.one()];
            for (&factor, &exponent) in &largest {
                denominator = truncated_product(
                    ar,
                    &denominator,
                    &power(factor, exponent as usize)?,
                    order + 1,
                );
            }
            // Products of factor powers that bring a term to the row's denominator.
            let mut multipliers = BTreeMap::<Vec<(usize, usize)>, Vec<A::Number>>::new();
            let mut couplings = Vec::new();
            for &index in &positions {
                let position = &connection.positions[index];
                // Per part (real, imaginary) and multiplier: the sum of the
                // numerators times their constants.
                let mut sums = BTreeMap::<(usize, Vec<(usize, usize)>), Vec<A::Number>>::new();
                for term_index in position.terms.clone() {
                    let Some(constant) = self.term_constant(term_index, point) else {
                        continue;
                    };
                    let term = &connection.terms[term_index];
                    let line = &self.segment.numerators[term_index];
                    let length = line.coefficients.len().max(line.imaginary.len());
                    let exact_parts = [&line.coefficients, &line.imaginary]
                        .into_iter()
                        .enumerate()
                        .filter(|(_, part)| !part.is_empty())
                        .map(|(turns, part)| {
                            let mut padded = part.clone();
                            padded.resize(length, Integer::zero());
                            (turns as u8, shifted(&padded, &center, &unit, bits))
                        })
                        .collect::<Vec<_>>();
                    if exact_parts.is_empty() {
                        continue;
                    }
                    let exponent = exact_parts
                        .iter()
                        .flat_map(|(_, exact)| exact.iter().map(|c| ar.scale_of(c)))
                        .max()
                        .unwrap_or(0);
                    let mut constant = ar.scaled_mul(&constant, &scaled_unit);
                    constant.exponent += exponent - (bits * (length - 1)) as i64;
                    let constant = self.plain(&constant, "a constant of the connection")?;
                    // The factor powers that bring this term to the row's denominator.
                    let own = &plan.term_powers[term_index];
                    let mut key = Vec::new();
                    for (&factor, &exponent) in &largest {
                        let mine = own
                            .iter()
                            .find(|(f, _)| *f == factor)
                            .map_or(0, |(_, p)| *p);
                        if exponent > mine {
                            key.push((factor, (exponent - mine) as usize));
                        }
                    }
                    for &(factor, p) in own {
                        if p < 0 {
                            key.push((factor, p.unsigned_abs() as usize));
                        }
                    }
                    key.sort_unstable();
                    let base_phase =
                        point.monomials[term.monomial].phase + u8::from(term.imaginary);
                    for (turns, exact) in &exact_parts {
                        let phase = base_phase + turns;
                        let part = usize::from(phase % 2);
                        let negative = phase % 4 >= 2;
                        let sum = sums
                            .entry((part, key.clone()))
                            .or_insert_with(|| vec![ar.zero(); exact.len()]);
                        if sum.len() < exact.len() {
                            sum.resize(exact.len(), ar.zero());
                        }
                        for (total, c) in sum.iter_mut().zip(exact) {
                            let value = ar.mul(&constant, &ar.integer(c, -exponent));
                            *total = if negative {
                                ar.sub(total, &value)
                            } else {
                                ar.add(total, &value)
                            };
                        }
                    }
                }
                let mut parts: [Option<Vec<A::Number>>; 2] = [None, None];
                for ((part, key), sum) in sums {
                    let multiplier = match multipliers.get(&key) {
                        Some(multiplier) => multiplier.clone(),
                        None => {
                            let mut multiplier = vec![ar.one()];
                            for &(factor, exponent) in &key {
                                multiplier = truncated_product(
                                    ar,
                                    &multiplier,
                                    &power(factor, exponent)?,
                                    order,
                                );
                            }
                            multipliers.insert(key, multiplier.clone());
                            multiplier
                        }
                    };
                    let product = truncated_product(ar, &sum, &multiplier, order);
                    let total = parts[part].get_or_insert_with(Vec::new);
                    if total.len() < product.len() {
                        total.resize(product.len(), ar.zero());
                    }
                    for (target, value) in total.iter_mut().zip(&product) {
                        *target = ar.add(target, value);
                    }
                }
                for (part, polynomial) in parts.into_iter().enumerate() {
                    if let Some(polynomial) = polynomial {
                        couplings.push(RowCoupling {
                            order: position.order,
                            column: position.column,
                            imaginary: part == 1,
                            polynomial,
                        });
                    }
                }
            }
            denominators.push(denominator);
            numerators.push(couplings);
        }
        Ok(Some(RowForm {
            denominators,
            numerators,
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const Q: Precision = Precision { bits: 600 };

    /// Coefficients of `(1 - ratio m)^power` in binary64.
    fn clustered(power: u32, ratio: f64) -> Vec<f64> {
        let mut polynomial = vec![0.0; power as usize + 1];
        polynomial[0] = 1.0;
        for degree in 1..polynomial.len() {
            for k in (1..=degree).rev() {
                polynomial[k] -= ratio * polynomial[k - 1];
            }
        }
        polynomial
    }

    #[test]
    fn norms_of_inverses_cover_their_closed_forms() {
        // 1 / (1 - x / 4)^n and 1 / (1 - i x / 4)^n: (4/3)^n.
        for n in [0_u32, 1, 2, 5, 12] {
            let real = clustered(n, 0.25);
            let exact = (4.0_f64 / 3.0).powi(n as i32);
            let turned = |phase: usize| {
                real.iter()
                    .enumerate()
                    .map(|(k, x)| match (k + phase) % 4 {
                        0 => *x,
                        2 => -x,
                        _ => 0.0,
                    })
                    .collect::<Vec<_>>()
            };
            for norm in [
                inverse_norm(&real, &[]),
                inverse_norm(&turned(0), &turned(3)),
            ] {
                assert!(norm >= exact && norm < 1.02 * exact, "{n} {norm} {exact}");
            }
        }
        // A pole inside the unit disk has no norm, and neither has a polynomial whose
        // inverse binary64 does not resolve.
        assert!(inverse_norm(&[1.0, -2.0], &[]).is_infinite());
        assert!(inverse_norm(&[1.0, -1.0], &[]).is_infinite());
        assert!(inverse_norm(&clustered(100, 0.25), &[]).is_infinite());
        assert!(inverse_norm(&[1.0, f64::NAN], &[]).is_infinite());
        assert!(inverse_norm(&[1.0, f64::INFINITY], &[]).is_infinite());
        let far = inverse_norm(&clustered(100, 0.125), &[]);
        let exact = (8.0_f64 / 7.0).powi(100);
        assert!(far >= exact * (1.0 - 1e-5) && far < 1.1 * exact, "{far}");
    }

    struct Random(u64);

    impl Random {
        fn next(&mut self, below: u64) -> i64 {
            self.0 ^= self.0 >> 12;
            self.0 ^= self.0 << 25;
            self.0 ^= self.0 >> 27;
            ((self.0.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 20) % below) as i64
        }
        /// A polynomial without zeros in the disk of radius four: powers of linear and
        /// of quadratic polynomials.
        fn factor(&mut self) -> Vec<Integer> {
            let base = if self.next(2) == 0 {
                let a = 1 + self.next(5);
                let sign = 2 * self.next(2) - 1;
                vec![4 * a + self.next(40 * a as u64), sign * a]
            } else {
                let (x, y) = loop {
                    let (x, y) = (self.next(13) - 6, 1 + self.next(6));
                    if x * x + y * y >= 16 {
                        break (x, y);
                    }
                };
                vec![x * x + y * y, -2 * x, 1]
            };
            let base = base.into_iter().map(Integer::from).collect::<Vec<_>>();
            let mut result = vec![Integer::one()];
            for _ in 0..1 + self.next(4) {
                let mut next = vec![Integer::zero(); result.len() + base.len() - 1];
                for (i, a) in result.iter().enumerate() {
                    for (j, b) in base.iter().enumerate() {
                        next[i + j] = &next[i + j] + &(a * b);
                    }
                }
                result = next;
            }
            result
        }
        fn polynomial(&mut self, length: usize) -> Vec<Integer> {
            let mut result = (0..length)
                .map(|_| Integer::from(self.next(2001) - 1000))
                .collect::<Vec<_>>();
            result[0] = Integer::from(1 + self.next(1000));
            result
        }
    }

    /// `series` in an arithmetic, as a polynomial.
    fn polynomial<A: RealArithmetic>(ar: A, coefficients: &[Integer]) -> Polynomial<A::Number> {
        let series = coefficients
            .iter()
            .map(|c| ar.integer(c, -10))
            .collect::<Vec<_>>();
        let error = ar.operation(norm(ar, &series));
        Polynomial::new(ar, series, error)
    }

    /// The norms of the first coefficients' errors and of the remaining coefficients of a
    /// series, against one that is longer and more accurate.
    fn deviations<A: RealArithmetic>(ar: A, series: &[A::Number], exact: &[Float]) -> (f64, f64) {
        let error = series
            .iter()
            .zip(exact)
            .map(|(value, exact)| {
                let value = Float::with_val(Q.bits, ar.export(value, Q.bits).as_raw());
                RealArithmetic::magnitude(Q, &RealArithmetic::sub(Q, &value, exact))
            })
            .sum();
        (error, norm(Q, &exact[series.len()..]))
    }

    /// The bounds of a tracked series cover what it leaves of `exact`, and the one of the
    /// truncation is at most `factor` times as large as that, unless the series is a
    /// polynomial up to its rounding. Returns that ratio.
    fn covers<A: RealArithmetic>(
        ar: A,
        tracked: &Tracked<A::Number>,
        exact: &[Float],
        factor: f64,
        what: &str,
    ) -> f64 {
        let (error, rest) = deviations(ar, &tracked.series, exact);
        assert!(
            error <= tracked.error,
            "{what}: {error:e} {:e}",
            tracked.error
        );
        let floor = 1e-28 * tracked.size;
        assert!(
            rest <= tracked.rest + 1e-150 * tracked.size && tracked.rest <= factor * rest + floor,
            "{what}: {rest:e} {:e}",
            tracked.rest
        );
        if tracked.rest > floor {
            tracked.rest / rest
        } else {
            1.0
        }
    }

    fn products_and_quotients<A: RealArithmetic>(ar: A, name: &str) {
        const LONG: usize = 300;
        let mut random = Random(0x9E37_79B9_7F4A_7C15);
        let mut largest = [0.0_f64; 2];
        for case in 0..40 {
            let order = [8, 17, 43, 76][case % 4];
            let numerator = {
                let length = 1 + random.next(30) as usize;
                random.polynomial(length)
            };
            // sqrt(F1 F2) F3 / (F4^n F5): the product and the order of the operations
            // are those of the entries of a connection.
            let exact = (0..5).map(|_| random.factor()).collect::<Vec<_>>();
            let power = 1 + random.next(9) as u32;
            let what = format!("{name}, case {case}, order {order}");
            let factors = exact
                .iter()
                .map(|f| FactorSeries::new(ar, f))
                .collect::<Vec<_>>();
            let long = exact
                .iter()
                .map(|f| FactorSeries::new(Q, f))
                .collect::<Vec<_>>();
            let root = factors[0]
                .square_root(ar, order)
                .times(ar, &factors[1].square_root(ar, order));
            let long_root = long[0]
                .square_root(Q, LONG)
                .times(Q, &long[1].square_root(Q, LONG));
            let ratio = covers(ar, &root, &long_root.series, 1e3, &format!("{what}, root"));
            largest[0] = largest[0].max(ratio);
            for with_root in [false, true] {
                let mut series = polynomial(ar, &numerator);
                let mut long_series = polynomial(Q, &numerator);
                let (mut entry, mut long_entry) = if with_root {
                    (series.times(ar, &root), long_series.times(Q, &long_root))
                } else {
                    (series.truncated(ar, order), long_series.truncated(Q, LONG))
                };
                for (k, power) in [(3, power), (4, 1)] {
                    entry.divide(ar, &factors[k], power);
                    long_entry.divide(Q, &long[k], power);
                }
                entry = factors[2].normalized.times(ar, &entry);
                long_entry = long[2].normalized.times(Q, &long_entry);
                let ratio = covers(
                    ar,
                    &entry,
                    &long_entry.series,
                    1e6,
                    &format!("{what}, {with_root}"),
                );
                largest[1] = largest[1].max(ratio);
                // Nothing is left out of a polynomial.
                series = polynomial(ar, &numerator);
                long_series = polynomial(Q, &numerator);
                let product = long[2].normalized.times(Q, &long_series.truncated(Q, LONG));
                assert_eq!(product.rest, 0.0);
                let product = factors[2].normalized.times(ar, &series.truncated(ar, 80));
                assert_eq!(product.rest, 0.0);
            }
        }
        println!("{name}: largest ratios of the bounds to the remainders {largest:?}");
    }

    #[test]
    fn remainders_cover_what_series_leave_out() {
        products_and_quotients(DoubleDouble, "double-double");
        products_and_quotients(LimbArithmetic::<4>, "fixed size");
        products_and_quotients(Precision { bits: 300 }, "multiprecision");
    }

    /// The terms of `1 / (1 - m / 4)^p` grow up to the order `p / 3`: nothing in its first
    /// coefficients tells how large the others are.
    #[test]
    fn remainders_of_poles_of_high_order_are_exact() {
        let four = [Integer::from(4), Integer::from(-1)];
        for (power, order) in [(1, 8), (20, 43), (160, 17), (300, 43), (500, 43), (800, 76)] {
            let mut entry =
                polynomial(DoubleDouble, &[Integer::from(1024)]).truncated(DoubleDouble, order);
            entry.divide(DoubleDouble, &FactorSeries::new(DoubleDouble, &four), power);
            let mut long = polynomial(Q, &[Integer::from(1024)]).truncated(Q, 2000);
            long.divide(Q, &FactorSeries::new(Q, &four), power);
            covers(
                DoubleDouble,
                &entry,
                &long.series,
                1.0 + 1e-8,
                &format!("{power}, {order}"),
            );
        }
    }

    #[test]
    fn remainders_of_square_roots_are_sharp() {
        for (coefficients, order, factor) in [
            (vec![4, -1], 8, 1.4),
            (vec![4, -1], 43, 1.4),
            (vec![25, -8, 1], 17, 4.0),
            // A radicand with terms beyond the order.
            (vec![1 << 24, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1], 8, 1.1),
            (vec![1 << 24, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1], 12, 1.1),
        ] {
            let exact = coefficients
                .iter()
                .map(|&c| Integer::from(c))
                .collect::<Vec<_>>();
            let root = FactorSeries::new(DoubleDouble, &exact).square_root(DoubleDouble, order);
            let long = FactorSeries::new(Q, &exact).square_root(Q, 400);
            let what = format!("{coefficients:?}, {order}");
            covers(DoubleDouble, &root, &long.series, factor, &what);
        }
        // sqrt(1 + i m / 4), against the binomial series.
        let quarter = Rational::from((1, 4));
        let mut binomial = Rational::one();
        let mut exact = vec![(Rational::one(), Rational::zero())];
        for k in 1..400_i64 {
            let next = &(&Rational::from((3 - 2 * k, 2 * k)) * &quarter) * &binomial;
            binomial = next;
            exact.push(match k % 4 {
                0 => (binomial.clone(), Rational::zero()),
                1 => (Rational::zero(), binomial.clone()),
                2 => (-binomial.clone(), Rational::zero()),
                _ => (Rational::zero(), -binomial.clone()),
            });
        }
        for order in [8, 43] {
            let a = polynomial(DoubleDouble, &[Integer::from(1024)]).truncated(DoubleDouble, order);
            let b = polynomial(DoubleDouble, &[Integer::zero(), Integer::from(256)])
                .truncated(DoubleDouble, order);
            let root = RootSeries::new(DoubleDouble, &a, &b);
            let of = |part: fn(&(Rational, Rational)) -> &Rational| {
                exact
                    .iter()
                    .map(|c| part(c).to_multi_prec_float(Q.bits))
                    .collect::<Vec<Float>>()
            };
            for (part, exact) in [(&root.real, of(|c| &c.0)), (&root.imaginary, of(|c| &c.1))] {
                let (error, rest) = deviations(DoubleDouble, &part.series, &exact);
                assert!(error <= part.error, "{order}: {error:e} {:e}", part.error);
                // The bound is one of both parts together.
                assert!(
                    rest <= part.rest && part.rest <= 6.0 * rest,
                    "{order}: {rest:e} {:e}",
                    part.rest
                );
            }
        }
    }

    #[test]
    fn products_beyond_the_order_match_their_sums() {
        let mut random = Random(0x1357_9BDF_2468_ACE1);
        for _ in 0..50 {
            let (n, m) = (1 + random.next(12) as usize, 1 + random.next(20) as usize);
            let mut numbers = |length: usize| {
                (0..length)
                    .map(|_| (random.next(2001) - 1000) as f64 / 8.0)
                    .collect::<Vec<_>>()
            };
            // Degree by degree: the products `p q`, and `(q + i r)^2`.
            let (p, q, r) = (numbers(m), numbers(n), numbers(n));
            let mut product = vec![0.0_f64; n + m];
            let mut square = vec![(0.0_f64, 0.0_f64); 2 * n];
            let mut moduli = 0.0;
            for (j, b) in q.iter().enumerate() {
                for (i, a) in p.iter().enumerate() {
                    product[i + j] += a * b;
                    moduli += (a * b).abs();
                }
                for i in 0..n {
                    square[i + j].0 += q[i] * b - r[i] * r[j];
                    square[i + j].1 += q[i] * r[j] + r[i] * b;
                    moduli += 4.0 * (q[i] * b).abs() + 4.0 * (r[i] * r[j]).abs();
                }
            }
            let product = product[n..].iter().map(|x| x.abs()).sum::<f64>();
            let square = square[n..].iter().map(|x| x.0.hypot(x.1)).sum::<f64>();
            for (exact, bound) in [
                (product, products_beyond(&p, &q)),
                (square, square_beyond(&q, &r)),
            ] {
                assert!(exact <= bound, "{exact} {bound}");
                assert!(bound <= exact + 1e-11 * moduli, "{exact} {bound}");
            }
        }
        // Products below the binary64 range are not lost, and zeros are exact.
        assert!(products_beyond(&[1.0, 1e-200], &[1e-200]) >= f64::MIN_POSITIVE);
        assert!(square_beyond(&[1.0, 1e-200], &[0.0; 2]) >= f64::MIN_POSITIVE);
        assert_eq!(products_beyond(&[1.0, 0.0], &[1e-200]), 0.0);
        assert_eq!(products_beyond(&[1.0], &[1e-200]), 0.0);
        assert_eq!(square_beyond(&[1.0, 0.0], &[0.0; 2]), 0.0);
        assert_eq!(square_beyond(&[1.0], &[0.0]), 0.0);
        // The deviation of a square root satisfies its quadratic equation.
        for (inverse, g) in [(1.0, 1e-3), (3.0, 0.1), (1.5, 1e-30)] {
            let x = square_root_deviation(inverse, g);
            let image = inverse * (g + x * x) / 2.0;
            assert!(x >= image && x <= image * (1.0 + 1e-11), "{x} {image}");
        }
        assert!(square_root_deviation(3.0, 0.2).is_infinite());
        assert!(square_root_deviation(f64::INFINITY, 0.0).is_infinite());
        assert!(square_root_deviation(1.0, f64::NAN).is_infinite());
    }

    #[test]
    fn values_of_line_polynomials_are_exact() {
        // 3 - 5 x + 7 x^2 at 11 / 2^4
        let polynomial = [3_i64, -5, 7].map(Integer::from);
        let at = Dyadic::new(&Rational::from((11, 16))).unwrap();
        assert_eq!((at.numerator.clone(), at.bits), (Integer::from(11), 4));
        assert_eq!(
            line_value(&polynomial, &at),
            Integer::from(3 * 256 - 5 * 11 * 16 + 7 * 121)
        );
        assert!(line_value(&[], &at).is_zero());
        assert!(Dyadic::new(&Rational::from((1, 3))).is_err());
    }
}
