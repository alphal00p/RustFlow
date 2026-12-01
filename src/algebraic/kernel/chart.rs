//! One chart of an integration: Taylor recurrence, step selection and
//! the local error estimate.
use super::*;

pub(super) struct Accepted<A: Arithmetic> {
    pub(super) values: Vec<A::Number>,
    /// Largest modulus of a Taylor coefficient of every component.
    pub(super) scales: Vec<f64>,
    pub(super) roots: Vec<A::Number>,
    pub(super) truncation: f64,
    pub(super) rounding: f64,
    /// Upper bound of the integral over the step of the weighted operator
    /// norm `max_{e,i} sum_j |A_ij| w_{e-1,j} / w_{e,i}` of the connection.
    pub(super) integrated_norm: f64,
    /// Rounding of the final polynomial evaluation, per component.
    pub(super) evaluation: Vec<f64>,
    /// Local error estimate of this step, per component.
    pub(super) local: Vec<f64>,
    /// Upper bound of the integral over the step of the modulus of every
    /// connection entry.
    pub(super) entry_integrals: Vec<f64>,
}

/// Sub-intervals of a step over which the supremum of every connection entry
/// is bounded separately for the weighted norm. More sub-intervals bring the
/// bound closer to the integral of the norm; each costs one pass over the
/// moduli of the connection series.
pub(super) const NORM_INTERVALS: usize = 4;

/// Estimate of `sum_{l >= n} t_l` for the moduli `t_0, ..., t_{n-1}` of the
/// terms of a series evaluated at a point whose ratio to the radius of
/// convergence is `ratio`. The largest of the last six terms is carried to the
/// last index as if the terms fell like `ratio^l`, continued geometrically and
/// doubled. Taking the largest of six terms keeps the estimate when single
/// terms vanish, as every other term of an even or odd series does. The
/// geometric decay assumes that the singularities on the circle of
/// convergence are poles, logarithms or algebraic branch points, whose
/// coefficients carry at most slowly varying factors on top of
/// `radius^-l`; the factor two covers those factors, not arbitrary growth.
///
/// The products are plain binary64 products, all with factors at most one
/// after the first; callers add an [`underflow_slack`].
pub(super) fn geometric_tail(terms: &[f64], ratio: f64) -> f64 {
    2.0 * carried_term(terms, ratio) * ratio / (1.0 - ratio)
}

/// The largest of the last six terms, each carried to the last index as if
/// the terms fell like `ratio^l`. Where a power of the ratio leaves the
/// binary64 normal range, the term is carried one factor at a time instead:
/// the power alone loses its precision or vanishes, its product with a large
/// term need not.
fn carried_term(terms: &[f64], ratio: f64) -> f64 {
    let mut carried = 0.0_f64;
    let mut power = 1.0;
    for (steps, &term) in terms.iter().rev().take(6).enumerate() {
        let term = if power >= f64::MIN_POSITIVE {
            term * power
        } else {
            (0..steps).fold(term, |term, _| term * ratio)
        };
        carried = nan_max(carried, term);
        power *= ratio;
    }
    carried
}

/// The largest observed decay of the last terms of a letter's series (see
/// [`observed_tail`]) that a geometric continuation is trusted with. Terms
/// that fall more slowly, or grow, have not reached the decay of the nearest
/// singular point, which the step keeps below `STEP_FRACTION`: the step is
/// shortened instead, which scales the decay by the same factor.
const OBSERVED_DECAY_LIMIT: f64 = 0.5;

/// Estimate of `sum_{l >= n} t_l` for the moduli `t_0, ..., t_{n-1}` of the
/// terms of a series that only its terms describe: the larger of the
/// geometric tail of the last six terms (see [`geometric_tail`]), carried by
/// their observed decay where that is slower than `ratio`, and twice the
/// smallest geometric series of `ratio` above all terms. The latter keeps a
/// lacunary series, whose terms vanish for a while and return, from looking
/// finished. `None` where the last terms decay more slowly than
/// [`OBSERVED_DECAY_LIMIT`]. Callers add an [`underflow_slack`].
///
/// Private to this module: the general kernel has an estimate of its own of
/// the same name.
fn observed_tail(terms: &[f64], ratio: f64) -> Option<f64> {
    let next = terms
        .iter()
        .fold(0.0, |reach, &term| nan_max(reach, term) * ratio);
    Some(nan_max(
        2.0 * next / (1.0 - ratio),
        last_tail(terms, ratio)?,
    ))
}

/// Terms below this fraction of the largest of the last three terms of a
/// series are insignificant for its observed decay (see [`last_tail`]).
const INSIGNIFICANT: f64 = 1.0 / (1u64 << 40) as f64;

/// The geometric tail of a series from its last six terms, carried by their
/// observed decay where that is slower than `ratio`. That is the decay of the
/// block of three whose largest term is the last nonzero one of the last six
/// (the last three, or the three before where those vanish): where the last
/// three are no larger than the three before, the cube root of the ratio of
/// their largest terms; otherwise the smallest decay to the block's largest
/// term from a significant earlier term (not below [`INSIGNIFICANT`] of it),
/// at their separation. That is the decay from the previous burst of a
/// lacunary series, and of a slower mode whose burst rises above the trough
/// of a faster one (`(2 + x) r` with `r^2 = 1 + x^4`). `None` where that decay
/// exceeds [`OBSERVED_DECAY_LIMIT`] or no earlier term is significant, where
/// the last significant term of the last six rises above every significant
/// earlier term carried to it by that limit per term, and where the last
/// three significant terms of the last six are consecutive, end the block and
/// each exceeds that limit times the one before, unless an earlier
/// significant term of the last six carried by that limit reaches the last
/// (growth after a decay or a gap, not three modes falling at different rates
/// on consecutive terms). NaN where a term is.
fn last_tail(terms: &[f64], ratio: f64) -> Option<f64> {
    let n = terms.len();
    let mut decay = ratio;
    if n >= 7 && !terms.iter().any(|term| term.is_nan()) {
        let largest = |range: Range<usize>| terms[range].iter().copied().fold(0.0, f64::max);
        let (last, before) = (largest(n - 3..n), largest(n - 6..n - 3));
        let (end, top) = if last > 0.0 {
            (n - 3, last)
        } else {
            (n - 6, before)
        };
        if top > 0.0 {
            let significant = |term: f64| term > 0.0 && term >= top * INSIGNIFICANT;
            let observed = if end == n - 3 && before >= last {
                (last / before).cbrt()
            } else {
                let position = (end..end + 3)
                    .max_by(|&i, &j| terms[i].total_cmp(&terms[j]))
                    .unwrap_or(end + 2);
                terms[..end]
                    .iter()
                    .enumerate()
                    .filter(|&(_, &term)| significant(term))
                    .map(|(index, &earlier)| (top / earlier).powf(1.0 / (position - index) as f64))
                    .reduce(f64::min)?
            };
            let recent = (n - 6..n)
                .filter(|&j| significant(terms[j]))
                .collect::<Vec<_>>();
            if let Some(&latest) = recent.last() {
                let envelope = (0..latest)
                    .filter(|&i| significant(terms[i]))
                    .map(|i| terms[i] * OBSERVED_DECAY_LIMIT.powi((latest - i) as i32))
                    .reduce(f64::max);
                if envelope.is_some_and(|envelope| terms[latest] > envelope) {
                    return None;
                }
                if let [.., a, b, c] = recent[..]
                    && c == end + 2
                    && b == a + 1
                    && c == b + 1
                    && terms[b] > OBSERVED_DECAY_LIMIT * terms[a]
                    && terms[c] > OBSERVED_DECAY_LIMIT * terms[b]
                    && !(n - 6..a).any(|i| {
                        significant(terms[i])
                            && terms[c] <= terms[i] * OBSERVED_DECAY_LIMIT.powi((c - i) as i32)
                    })
                {
                    return None;
                }
            }
            if observed.is_nan() || observed > OBSERVED_DECAY_LIMIT {
                return None;
            }
            decay = decay.max(observed);
        }
    }
    Some(geometric_tail(terms, decay))
}

/// What bounds, over a step, the tail beyond the series order `N` of the
/// logarithmic derivative of one letter part (a numerator or denominator, or
/// the norm or the conjugate of a part evaluated through its norm). The
/// connection entries are sums of constants times these series, so their
/// tails are bounded by the sums of the moduli of the constants times these
/// bounds.
pub(super) enum PartTail {
    /// A part that is a polynomial `L` along the segment: root-free, or with
    /// each root constant there or entering with even powers only and with a
    /// polynomial radicand there (see `PartShape::Polynomial`). With `S` its
    /// logarithmic derivative to `N` coefficients, `R = L' - L S` is a
    /// polynomial whose terms have the degrees `N` to `N + degree - 1`, and
    /// the tail is `R / L` exactly (see [`polynomial_tail`]).
    Polynomial {
        /// `|L_k / L_0|`, `k = 1..=degree`; empty for a constant part.
        normalized: Vec<f64>,
        /// Upper bounds of `|R_{N+t} / L_0|`, `t = 0..degree`, in units of
        /// `scale`.
        remainder: Vec<f64>,
        /// One, or a power of two far below the binary64 range for the
        /// quotients of a nearly constant part (see `polynomial_tail`).
        scale: Wide,
    },
    /// Any other part: the moduli of the coefficients of its logarithmic
    /// derivative, as `scale` times binary64 numbers of at most one, to the
    /// length of its shape where that exceeds `N` (see `PartShape::length`):
    /// beyond the bound of its order of vanishing, so that a part that is not
    /// constant shows a nonzero coefficient among them, and six more.
    /// `complete` unless that length exceeded `MAX_TAIL_LENGTH`.
    Observed {
        scale: Wide,
        normalized: Vec<f64>,
        complete: bool,
    },
    /// A part that is a polynomial along the segment of a degree beyond
    /// `MAX_TAIL_LENGTH`, expanded to the order only: its tail from this
    /// degree and the distance of its zeros (see [`zeros_bound`]).
    Zeros(usize),
}

/// Upper bound of the tail beyond the order `N` of the logarithmic
/// derivative of a polynomial of degree `degree` on the disk `|m| <= span`,
/// whose zeros `z_j` are singular points, at least `R = span / ratio` away:
/// the tail is `-sum_j (m / z_j)^N / (z_j - m)`, so it is at most
/// `degree ratio^(N+1) / (span (1 - ratio))`; tight where the zeros cluster.
/// The distance of the nearest singular point is a lower bound up to the
/// relative accuracy `1e-6` of its binary64 evaluation (see
/// `Singularities::radius`), which the margin covers. The power has a wide
/// exponent: a far singular point gives a tail far below the binary64 range,
/// which a large coefficient of the solution may multiply.
fn zeros_bound(degree: usize, order: usize, span: f64, ratio: f64) -> Wide {
    let ratio = ratio * (1.0 + 1e-5);
    if ratio.is_nan() || ratio >= 1.0 {
        return Wide::from(if ratio.is_nan() {
            f64::NAN
        } else {
            f64::INFINITY
        });
    }
    (0..=order)
        .fold(Wide::from(degree as f64), |power, _| power.times(ratio))
        .over(span * (1.0 - ratio))
        .times(1.0 + 1e-12)
}

impl PartTail {
    /// The degree along the segment of a part that is a polynomial there;
    /// zero otherwise.
    pub(super) fn polynomial_degree(&self) -> usize {
        match self {
            Self::Polynomial { normalized, .. } => normalized.len(),
            Self::Zeros(degree) => *degree,
            Self::Observed { .. } => 0,
        }
    }

    /// Upper bound of the modulus of the tail on the disk `|m| <= span` of
    /// the chart variable, `span <= 1`, where `ratio` bounds `span` over the
    /// distance of the nearest singular point and `powers` are the powers of
    /// `span` to `order`, with a wide exponent.
    ///
    /// For a polynomial of degree `d`, the smaller of two bounds: that of its
    /// zeros (see [`zeros_bound`]), and `sup |R| / inf |L|` with
    /// `|L(m) / L_0| >= (1 - ratio)^d` and
    /// `|L(m) / L_0| >= 1 - sum_k |L_k / L_0| span^k`; tight where the zeros'
    /// contributions cancel, as for a nearly constant letter of high degree.
    /// Beyond `MAX_TAIL_LENGTH`, that of its zeros alone.
    /// Otherwise the terms of the series beyond `N` and the estimate of the
    /// rest from all its terms ([`observed_tail`]): an estimate, not a bound,
    /// for letters with roots that vary along the segment. `None` asks for a
    /// shorter step: where the last terms still grow or decay slowly, and
    /// where an expansion that stopped short of the bound of the part's order
    /// of vanishing shows no term beyond `N`, which a constant part and one
    /// that is not constant there both do.
    pub(super) fn bound(
        &self,
        order: usize,
        span: f64,
        powers: &[f64],
        ratio: f64,
    ) -> Option<Wide> {
        match self {
            Self::Polynomial {
                normalized,
                remainder,
                scale,
            } => {
                if remainder.is_empty() {
                    return Some(Wide::ZERO);
                }
                let zeros = zeros_bound(normalized.len(), order, span, ratio);
                // With the margin of `zeros_bound` for the accuracy of the
                // distance of the nearest singular point.
                let ratio = ratio * (1.0 + 1e-5);
                if ratio.is_nan() || ratio >= 1.0 {
                    return Some(zeros);
                }
                let degree = normalized.len() as f64;
                let sum = remainder.iter().rev().fold(0.0, |sum, &r| sum * span + r);
                let numerator = mul_up(powers[order], sum);
                let below = nan_max(
                    (degree * (-ratio).ln_1p()).exp(),
                    1.0 - normalized
                        .iter()
                        .rev()
                        .fold(0.0, |sum, &l| (sum + l) * span),
                ) * (1.0 - 1e-12);
                let quotient = if below > 0.0 || numerator.is_nan() || below.is_nan() {
                    Wide::from(numerator).product(*scale).over(below)
                } else {
                    Wide::from(f64::INFINITY)
                };
                Some(quotient.smaller(zeros))
            }
            Self::Zeros(degree) => Some(zeros_bound(*degree, order, span, ratio)),
            Self::Observed {
                scale,
                normalized,
                complete,
            } => {
                if !complete
                    && !normalized
                        .iter()
                        .skip(order)
                        .any(|&m| m > 0.0 || m.is_nan())
                {
                    return None;
                }
                let length = normalized.len();
                let slack = underflow_slack(length, normalized.iter().any(|&m| m > 0.0));
                if (length.max(1) - 1) as f64 * span.log2() > -1000.0 {
                    // Every power of the span lies in the binary64 normal
                    // range.
                    let mut terms = Vec::with_capacity(length);
                    let mut power = 1.0;
                    for &modulus in normalized {
                        terms.push(modulus * power);
                        power = mul_up(power, span);
                    }
                    let beyond = terms.iter().skip(order).sum::<f64>();
                    return Some(scale.times(beyond + observed_tail(&terms, ratio)? + slack));
                }
                // On a step short enough for a power of the span to leave
                // the binary64 range, the terms relative to the largest one,
                // formed with wide exponents: a power raised to the floor of
                // that range would stop decaying with the step, and with it
                // the decay that a shorter step brings.
                let mut power = Wide::from(1.0);
                let wide = normalized
                    .iter()
                    .map(|&modulus| {
                        let term = power.times(modulus);
                        power = power.times(span);
                        term
                    })
                    .collect::<Vec<_>>();
                let top = wide.iter().fold(Wide::ZERO, |top, &term| top.larger(term));
                if top.exponent().is_none() {
                    // Zero, or NaN.
                    return Some(scale.product(top));
                }
                let terms = wide.iter().map(|term| term.ratio(top)).collect::<Vec<_>>();
                let beyond = terms.iter().skip(order).sum::<f64>();
                Some(
                    scale
                        .product(top)
                        .times(beyond + observed_tail(&terms, ratio)? + slack),
                )
            }
        }
    }
}

/// Upper bounds over one step of length `span` (in the chart variable) for a
/// connection given by the moduli of its series coefficients.
///
/// `entry_integrals[index]` bounds `int_0^span |A_index(m)| dm` from
/// `|A(m)| <= sum_l |a_l| m^l`; it feeds the componentwise propagation.
///
/// The returned norm bounds `int_0^span ||A(m)||_W dm` for the weighted
/// operator norm `||A||_W = max_{e,i} sum_j |A_ij| w_{e-1,j} / w_{e,i}` of the
/// epsilon-graded connection, which the Dyson series needs. A maximum of
/// integrals would not do: rows that peak in different parts of the step make
/// the integral of the maximum larger. On each of `NORM_INTERVALS` equal
/// sub-intervals every entry is bounded by its supremum
/// `sum_l |a_l| b^l` at the sub-interval's right end `b`, so the maximum over
/// rows of those suprema, times the sub-interval length, bounds the integral
/// of the norm there.
///
/// `matrix_errors` are the rounding estimates of the entries: both bounds
/// include them, so that errors are also propagated by the part of an entry
/// that its computed series lacks, as where its letters cancel to zero in the
/// working arithmetic. `powers` are the powers of `span` from
/// [`span_powers`], at least as many as the series have coefficients.
#[allow(clippy::too_many_arguments)]
pub(super) fn connection_bounds(
    kernel: &CanonicalKernel,
    count: usize,
    weights: &[f64],
    matrix_moduli: &[Vec<f64>],
    matrix_errors: &EntryRounding,
    span: f64,
    powers: &[f64],
    ratio: f64,
) -> (Vec<f64>, f64) {
    let n = kernel.dimension;
    // Per entry: the integral bound, and its suprema at the right ends of the
    // sub-intervals. With `t_l = |a_l| span^l`, the supremum at the fraction
    // `f` of the step is `sum_l t_l f^l` plus the tail of those terms, whose
    // largest carried term `max_l t_l f^l (ratio f)^(n-1-l)` over the last six
    // is `f^(n-1)` times the one at `f = 1`. All series have the same length.
    let length = matrix_moduli.first().map_or(0, Vec::len);
    let last = length.saturating_sub(1) as i32;
    let interval_length = span / NORM_INTERVALS as f64;
    let integral_factors = (0..length)
        .map(|l| span / (l + 1) as f64)
        .collect::<Vec<_>>();
    let mut fractions = [0.0_f64; NORM_INTERVALS];
    let mut tail_factors = [0.0_f64; NORM_INTERVALS];
    for (k, (fraction, factor)) in fractions.iter_mut().zip(&mut tail_factors).enumerate() {
        *fraction = (k + 1) as f64 / NORM_INTERVALS as f64;
        let scaled = ratio * *fraction;
        // A power below the binary64 range is raised to its normal floor,
        // and so is its product with the ratio: the factor multiplies a
        // carried term that may be large.
        let power = fraction.powi(last).max(f64::MIN_POSITIVE);
        *factor = mul_up(2.0 * power, scaled) / (1.0 - scaled);
    }
    let mut integrals = Vec::with_capacity(matrix_moduli.len());
    let mut suprema = vec![[0.0_f64; NORM_INTERVALS]; matrix_moduli.len()];
    let mut terms = Vec::with_capacity(length);
    let mut integral_terms = Vec::with_capacity(length);
    for (index, (moduli, supremum)) in matrix_moduli.iter().zip(&mut suprema).enumerate() {
        let error = matrix_errors.value(index);
        terms.clear();
        integral_terms.clear();
        // Every factor below is at most one (the tail factors at most
        // 8/3), so plain products lose at most half a subnormal unit each
        // below the binary64 range; the slack covers that for a series with
        // a nonzero coefficient, whose modulus is at least f64::MIN_POSITIVE.
        let slack = underflow_slack(moduli.len(), moduli.iter().any(|&modulus| modulus > 0.0));
        for ((modulus, factor), power) in moduli.iter().zip(&integral_factors).zip(powers) {
            let term = modulus * power;
            terms.push(term);
            integral_terms.push(term * factor);
        }
        integrals.push(
            integral_terms.iter().sum::<f64>()
                + geometric_tail(&integral_terms, ratio)
                + slack
                + mul_up(error, span),
        );
        let carried = carried_term(&terms, ratio);
        // The Horner sums at the four fractions, as independent chains in one
        // pass.
        let mut sums = [0.0_f64; NORM_INTERVALS];
        for &term in terms.iter().rev() {
            for (sum, &fraction) in sums.iter_mut().zip(&fractions) {
                *sum = *sum * fraction + term;
            }
        }
        for ((value, sum), &factor) in supremum.iter_mut().zip(sums).zip(&tail_factors) {
            *value = sum + carried * factor + slack + error;
        }
    }
    let mut integrated_norm = 0.0_f64;
    for interval in 0..NORM_INTERVALS {
        let mut norm = 0.0_f64;
        for e in 1..count {
            for row in 0..n {
                let mut sum = 0.0;
                for index in kernel.rows[row].clone() {
                    sum += suprema[index][interval]
                        * weights[(e - 1) * n + kernel.entries[index].column];
                }
                norm = nan_max(norm, div_up(sum, weights[e * n + row]));
            }
        }
        integrated_norm += mul_up(norm, interval_length);
    }
    (integrals, integrated_norm)
}

/// The moduli of the connection series and of the solution series as wide
/// accounts.
#[allow(clippy::type_complexity)]
fn wide_series<A: Arithmetic>(
    ar: A,
    matrix: &[Vec<A::Number>],
    solution: &[Vec<A::Number>],
) -> (Vec<Vec<Wide>>, Vec<Vec<Wide>>) {
    let wide = |series: &[Vec<A::Number>]| {
        series
            .iter()
            .map(|series| series.iter().map(|a| ar.wide_magnitude(a)).collect())
            .collect()
    };
    (wide(matrix), wide(solution))
}

pub(super) struct Run<'a, A: Arithmetic> {
    pub(super) kernel: &'a CanonicalKernel,
    pub(super) ar: A,
    pub(super) tables: &'a Tables<A>,
    pub(super) exact: &'a ExactLine<'a>,
    pub(super) count: usize,
    pub(super) start: &'a [Rational],
    pub(super) direction: &'a [Rational],
    pub(super) weights: &'a [f64],
    pub(super) singularities: &'a Singularities,
    /// Local error budget on the scale `max(1, |value|)`.
    pub(super) budget: f64,
    pub(super) max_order: usize,
    /// Largest local rounding estimate, relative to the budget's scale, of a
    /// chart that rounding alone kept from its budget.
    pub(super) rounding_floor: &'a std::cell::Cell<f64>,
}

/// A step below the binary64 normal range: no chart can be built from it.
fn step_underflow() -> Error {
    Error::Numerical("canonical kernel step underflowed below the binary64 normal range".into())
}

/// Rounding estimates of the connection entries.
pub(super) enum EntryRounding {
    /// In binary64, where every letter estimate and every product with a
    /// constant's modulus is a normal number: the plain sums of earlier
    /// versions.
    Plain(Vec<f64>),
    /// With the wide exponent of the letter estimates, above 1075 bits or for
    /// constants below the binary64 range, so that a coefficient of 10^300
    /// does not multiply an estimate raised to the binary64 floor.
    Wide(Vec<Wide>),
}

impl EntryRounding {
    /// The estimate of one entry in binary64.
    pub(super) fn value(&self, index: usize) -> f64 {
        match self {
            Self::Plain(errors) => errors[index],
            Self::Wide(errors) => errors[index].value(),
        }
    }
}

/// `sum modulus * letter estimate` for every entry.
pub(super) fn entry_rounding<N>(
    constants: &[Vec<(usize, N, Wide)>],
    letters: &[Wide],
) -> EntryRounding {
    if let Some(normal) = letters
        .iter()
        .map(|error| error.normal())
        .collect::<Option<Vec<_>>>()
    {
        let mut plain = Vec::with_capacity(constants.len());
        // A constant beyond the binary64 range, or a product below it.
        let mut outside = false;
        for entry in constants {
            let mut error = 0.0;
            for (letter, _, modulus) in entry {
                let Some(modulus) = modulus.normal() else {
                    outside = true;
                    break;
                };
                let product = modulus * normal[*letter];
                outside |=
                    (product < f64::MIN_POSITIVE) & (modulus > 0.0) & (normal[*letter] > 0.0);
                error += product;
            }
            plain.push(error);
        }
        if !outside {
            return EntryRounding::Plain(plain);
        }
    }
    EntryRounding::Wide(
        constants
            .iter()
            .map(|entry| {
                entry.iter().fold(Wide::ZERO, |sum, (letter, _, modulus)| {
                    sum.plus(letters[*letter].product(*modulus))
                })
            })
            .collect(),
    )
}

/// Maximum of two error accounts that keeps a NaN instead of dropping it.
pub(super) fn nan_max(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else {
        a.max(b)
    }
}

impl<A: Arithmetic> Run<'_, A> {
    /// An exact coordinate rounded once. The letter parts with registered
    /// roots are evaluated from these numbers, so in double-double arithmetic
    /// a coordinate that is not exactly zero must lie in the domain (see
    /// [`in_domain`]), or the run ends with `InsufficientPrecision`.
    fn coordinate(&self, value: &Rational, what: &str) -> Result<A::Number> {
        let rounded = self.ar.rational(value, &Rational::zero());
        if self.exact.numerical {
            check_value(self.ar, &rounded, value.is_zero(), what)?;
        }
        Ok(rounded)
    }

    pub(super) fn point(&self, parameter: &Rational) -> Result<Vec<A::Number>> {
        self.start
            .iter()
            .zip(self.direction)
            .map(|(x, d)| self.coordinate(&(x + &(parameter * d)), "a coordinate of a chart point"))
            .collect()
    }

    /// The segment direction times the chart unit, rounded once.
    pub(super) fn scaled_direction(&self, unit: &Rational) -> Result<Vec<A::Number>> {
        self.direction
            .iter()
            .map(|d| self.coordinate(&(d * unit), "a component of the chart direction"))
            .collect()
    }

    /// In double-double arithmetic, every product of a constant with the size
    /// of a letter's logarithmic derivative that is not zero must lie in the
    /// domain: the connection entries are formed from these products, and
    /// the solution's series from products with them. The smallest and the
    /// largest constant of each letter decide.
    fn check_products(&self, connection: &Connection<A>) -> Result<()> {
        if self.ar.bounded() {
            for ((&size, &smallest), &largest) in connection
                .letter_sizes
                .iter()
                .zip(&self.tables.smallest_constants)
                .zip(&self.tables.largest_constants)
            {
                if size != 0.0 && !(in_domain(mul_up(smallest, size)) && in_domain(largest * size))
                {
                    return Err(outside_double_double(
                        "a constant times the logarithmic derivative of a letter",
                    ));
                }
            }
        }
        Ok(())
    }

    /// Connection matrix entries at one exact point, from the exact letters,
    /// in the chart variable of `unit`.
    pub(super) fn matrix_at(
        &self,
        parameter: &Rational,
        unit: &Rational,
        direction: &[A::Number],
        signs: &[A::Number],
    ) -> Result<Vec<A::Number>> {
        let ar = self.ar;
        let connection = self.kernel.connection(
            ar,
            self.tables,
            self.exact,
            parameter,
            unit,
            &self.point(parameter)?,
            direction,
            signs,
            1,
            self.budget * CONJUGATE_SHARE,
            false,
        )?;
        self.check_products(&connection)?;
        Ok(self
            .tables
            .constants
            .iter()
            .map(|letters| {
                letters.iter().fold(ar.zero(), |sum, (letter, c, _)| {
                    ar.add(&sum, &ar.mul(c, &connection.letters[*letter][0]))
                })
            })
            .collect())
    }

    /// One chart from `center` and the largest accepted step inside it.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn step(
        &self,
        center: &Rational,
        values: &[A::Number],
        signs: &[A::Number],
        diagnostics: &mut KernelDiagnostics,
        context: &RunContext,
    ) -> Result<(Rational, Accepted<A>)> {
        let one = Rational::one();
        let remaining_exact = &one - center;
        let remaining = remaining_exact.to_f64();
        let radius = self.singularities.radius(center);
        if !(radius > 0.0) {
            return Err(Error::Numerical(
                "chart center reached a singular point of the canonical connection".into(),
            ));
        }
        // Steps, ratios and tails are binary64 quantities: a distance below
        // its normal range has lost its relative accuracy, and every step
        // drawn from it would underflow.
        if radius < f64::MIN_POSITIVE {
            return Err(Error::Numerical(format!(
                "a singular point of the canonical connection lies {radius:e} from the chart center, below the binary64 range of the step control"
            )));
        }
        // Choose the step first and the order from it: a short step inside a
        // large disk needs few orders.
        let digits = -self.budget.log10();
        let floor = 10.0_f64.powf(-(digits + 1.5) / (self.max_order.max(8) as f64 - 2.0));
        let limit = radius * STEP_FRACTION.min(floor);
        let (step_exact, step) = if remaining <= limit {
            (remaining_exact.clone(), remaining)
        } else {
            let rounded = round_step(limit);
            (exact_f64(rounded)?, rounded)
        };
        // The step becomes the chart unit, which every series of the chart
        // is divided by, so it must not round to zero; a subnormal step has
        // lost its relative accuracy.
        if !(step >= f64::MIN_POSITIVE) {
            return Err(step_underflow());
        }
        let ratio = div_up(step, radius);
        let order =
            (((digits + 1.5) / -ratio.log10()).ceil() as usize + 2).clamp(8, self.max_order.max(8));
        diagnostics.largest_step_ratio = diagnostics.largest_step_ratio.max(ratio);
        self.expand(
            center,
            values,
            signs,
            diagnostics,
            context,
            radius,
            (step_exact, step),
            order,
            true,
        )
    }

    /// One chart from `center` at the Taylor order `order`, with the first
    /// proposed step `first` (exact and rounded), and the largest accepted
    /// step inside it. With `may_raise`, a chart whose first proposed step
    /// misses its budget while a letter part that is a polynomial along the
    /// segment has a higher degree than `order` is expanded once more, to that
    /// degree: the remainder of that part's tail then holds only products of
    /// its coefficients with those of its logarithmic derivative (see
    /// `PartTail`), which a nearly constant letter of high degree keeps small
    /// where shorter steps would not.
    #[allow(clippy::too_many_arguments)]
    fn expand(
        &self,
        center: &Rational,
        values: &[A::Number],
        signs: &[A::Number],
        diagnostics: &mut KernelDiagnostics,
        context: &RunContext,
        radius: f64,
        first: (Rational, f64),
        order: usize,
        may_raise: bool,
    ) -> Result<(Rational, Accepted<A>)> {
        diagnostics.series_order = diagnostics.series_order.max(order);
        let ar = self.ar;
        let n = self.kernel.dimension;
        let size = n * self.count;
        let (mut step_exact, mut step) = first.clone();
        // Every series of this chart is expanded in m = (l - center) / unit,
        // with the first proposed step as unit. Its coefficients then fall
        // like (step / radius)^k instead of growing like radius^-k, so no
        // account overflows however close the nearest singular point is.
        let unit = step_exact.clone();
        let direction = self.scaled_direction(&unit)?;

        let kernel_stage = stage(Stage::KernelSeries);
        let connection = self.kernel.connection(
            ar,
            self.tables,
            self.exact,
            center,
            &unit,
            &self.point(center)?,
            &direction,
            signs,
            order,
            self.budget * CONJUGATE_SHARE,
            true,
        )?;
        self.check_products(&connection)?;
        // Connection series position by position, with binary64 moduli for
        // the error bounds.
        let mut matrix = Vec::with_capacity(self.kernel.entries.len());
        let mut matrix_shapes = Vec::with_capacity(self.kernel.entries.len());
        let mut matrix_moduli = Vec::with_capacity(self.kernel.entries.len());
        for letters in &self.tables.constants {
            let mut series = vec![ar.zero(); order];
            for (letter, constant, _) in letters {
                for (total, value) in series.iter_mut().zip(&connection.letters[*letter]) {
                    *total = ar.add(total, &ar.mul(constant, value));
                }
            }
            matrix_moduli.push(series.iter().map(|a| ar.magnitude(a)).collect::<Vec<_>>());
            matrix_shapes.push(ar.shape(&series));
            matrix.push(series);
        }
        let matrix_errors = entry_rounding(&self.tables.constants, &connection.letter_errors);
        drop(kernel_stage);

        let recurrence_stage = stage(Stage::Recurrence);
        // Component-major solution series: the convolutions then read
        // contiguous memory.
        let mut solution = values
            .iter()
            .map(|value| {
                let mut series = Vec::with_capacity(order + 1);
                series.push(value.clone());
                series
            })
            .collect::<Vec<_>>();
        for k in 0..order {
            context.cancellation.check()?;
            for series in solution.iter_mut().take(n) {
                series.push(ar.zero());
            }
            for e in 1..self.count {
                // The leading epsilon order is constant along the path, so
                // only its zeroth Taylor coefficient feeds the next order.
                let first = if e == 1 { k } else { 0 };
                for row in 0..n {
                    let sum = ar.row_convolution(
                        self.kernel.rows[row].clone(),
                        &self.kernel.columns,
                        (e - 1) * n,
                        &matrix,
                        &matrix_shapes,
                        &solution,
                        k,
                        first,
                    );
                    let next = ar.over_integer(&sum, k + 1);
                    solution[e * n + row].push(next);
                }
            }
        }
        let solution_moduli = solution
            .iter()
            .map(|series| series.iter().map(|a| ar.magnitude(a)).collect::<Vec<_>>())
            .collect::<Vec<_>>();
        // The moduli of the connection and of the solution with wide
        // exponents, where one of them lies below the binary64 range (for the
        // whole-step bound).
        let mut wide_moduli = matrix_moduli
            .iter()
            .chain(&solution_moduli)
            .flatten()
            .any(|&modulus| modulus == f64::MIN_POSITIVE)
            .then(|| wide_series(ar, &matrix, &solution));
        // The smallest nonzero modulus of a coefficient of the connection or
        // of the solution. Where its product with the power of the step at the
        // order leaves the binary64 normal range, a plain product of a modulus
        // and a power below may have lost its relative precision or vanished,
        // and a large factor of the other series would multiply that loss (on
        // a halved step, connection coefficients of `10^-302` against
        // solution sums of `10^300`): the whole-step bound is then formed with
        // wide exponents too.
        let smallest_modulus = matrix_moduli
            .iter()
            .chain(&solution_moduli)
            .flatten()
            .copied()
            .filter(|&modulus| modulus > 0.0)
            .fold(f64::INFINITY, f64::min);
        // With `may_raise`, the degree to which the chart is expanded once
        // more when its first proposed step is rejected, for whatever reason:
        // that of a letter part that is a polynomial along the segment, where
        // it exceeds the order (see `PartTail`).
        let raised = connection
            .tails
            .iter()
            .flatten()
            .map(PartTail::polynomial_degree)
            .max()
            .filter(|&degree| may_raise && degree > order && degree <= self.max_order.max(8));
        // The largest modulus of every component's series, NaN if one is. In
        // double-double arithmetic none lies above the domain (an overflow
        // is infinite) or is NaN.
        let solution_scales = solution_moduli
            .iter()
            .map(|moduli| moduli.iter().copied().fold(0.0, nan_max))
            .collect::<Vec<_>>();
        if ar.bounded() && solution_scales.iter().any(|&scale| !(scale <= DOMAIN_HIGH)) {
            return Err(outside_double_double(
                "the solution's series at a chart center",
            ));
        }
        drop(recurrence_stage);

        let _checks = stage(Stage::AcceptanceChecks);
        let zero = Rational::zero();
        for attempt in 0..=MAX_HALVINGS {
            context.cancellation.check()?;
            if attempt > 0 {
                diagnostics.rejected_steps += 1;
                if let (1, Some(degree)) = (attempt, raised) {
                    return self.expand(
                        center,
                        values,
                        signs,
                        diagnostics,
                        context,
                        radius,
                        first,
                        degree,
                        false,
                    );
                }
                step = round_step(step / 2.0);
                if !(step >= f64::MIN_POSITIVE) {
                    return Err(step_underflow());
                }
                step_exact = exact_f64(step)?;
            }
            let ratio = div_up(step, radius);
            // The step in the chart variable: 1, then at most 1/2, 1/4, ...
            // (a halved step is rounded down to 24 significant bits).
            let span_exact = &step_exact / &unit;
            let span = span_exact.to_f64();
            // Values, derivatives, Taylor tails and evaluation rounding at
            // the end of the step.
            let h = ar.rational(&span_exact, &zero);
            let half_exact = &step_exact / &Rational::from(2);
            let half = ar.rational(&(&span_exact / &Rational::from(2)), &zero);
            let mut end = Vec::with_capacity(size);
            let mut end_derivative = Vec::with_capacity(size);
            let mut middle = Vec::with_capacity(size);
            let mut middle_derivative = Vec::with_capacity(size);
            let mut tails = Vec::with_capacity(size);
            let mut sums = Vec::with_capacity(size);
            let mut terms = Vec::with_capacity(order + 1);
            // `sum_{k >= order - t} |y_k| span^k`, `t < order`, of every
            // component, for the products that the recurrence leaves out.
            let mut suffixes = Vec::with_capacity(size * order);
            let powers = span_powers(span, order + 1);
            for (series, moduli) in solution.iter().zip(&solution_moduli) {
                let (value, derivative) = horner(ar, series, &h);
                end.push(value);
                end_derivative.push(derivative);
                let (value, derivative) = horner(ar, series, &half);
                middle.push(value);
                middle_derivative.push(derivative);
                terms.clear();
                terms.extend(
                    moduli
                        .iter()
                        .zip(&powers)
                        .map(|(&modulus, &power)| modulus * power),
                );
                // The solution is analytic in the disk up to the nearest
                // singular point, where the canonical form makes it a
                // combination of logarithms and algebraic functions; the
                // neglected terms are estimated by a geometric series in the
                // step ratio (see `geometric_tail`).
                // Plain products with factors at most one: the slack covers
                // their underflow (see `underflow_slack`).
                let slack =
                    underflow_slack(moduli.len(), moduli.iter().any(|&modulus| modulus > 0.0));
                tails.push(geometric_tail(&terms, ratio) + slack);
                sums.push(terms.iter().sum::<f64>() + slack);
                let mut suffix = 0.0;
                for term in terms[1..].iter().rev() {
                    suffix += term;
                    suffixes.push(suffix);
                }
            }
            // Roots at the end and the middle, continued by their series.
            let roots_at = |h: &A::Number| -> Vec<A::Number> {
                connection
                    .roots
                    .iter()
                    .map(|series| horner(ar, series, h).0)
                    .collect()
            };
            let end_parameter = center + &step_exact;
            let end_roots = roots_at(&h);
            let end_matrix = match self.matrix_at(&end_parameter, &unit, &direction, &end_roots) {
                Ok(matrix) => matrix,
                Err(Error::Accuracy(_)) => continue,
                Err(error) => return Err(error),
            };
            let middle_matrix = match self.matrix_at(
                &(center + &half_exact),
                &unit,
                &direction,
                &roots_at(&half),
            ) {
                Ok(matrix) => matrix,
                Err(Error::Accuracy(_)) => continue,
                Err(error) => return Err(error),
            };
            // Differential defect of the Taylor polynomial against the
            // connection recomputed at the exact end and middle points.
            let defect = |matrix: &[A::Number],
                          values: &[A::Number],
                          derivatives: &[A::Number]|
             -> (Vec<f64>, Vec<f64>) {
                let mut defects = vec![0.0; size];
                let mut scales = vec![0.0; size];
                for e in 0..self.count {
                    for row in 0..n {
                        let mut rhs = ar.zero();
                        let mut scale = ar.magnitude(&derivatives[e * n + row]);
                        if e > 0 {
                            for index in self.kernel.rows[row].clone() {
                                let source =
                                    &values[(e - 1) * n + self.kernel.entries[index].column];
                                let product = ar.mul(&matrix[index], source);
                                scale += ar.magnitude(&product);
                                rhs = ar.add(&rhs, &product);
                            }
                        }
                        defects[e * n + row] =
                            ar.magnitude(&ar.sub(&derivatives[e * n + row], &rhs));
                        scales[e * n + row] = scale;
                    }
                }
                (defects, scales)
            };
            let (end_defect, end_scale) = defect(&end_matrix, &end, &end_derivative);
            let (middle_defect, middle_scale) = defect(&middle_matrix, &middle, &middle_derivative);
            // The tail of every letter's series beyond the order over the
            // step, and of every entry: the moduli of its constants times
            // those of its letters (see `PartTail`). A letter whose tail
            // cannot be estimated over this step, and a bound beyond the
            // binary64 range, ask for a shorter step.
            let Some(letter_tails) = connection
                .tails
                .iter()
                .map(|parts| {
                    parts.iter().try_fold(Wide::ZERO, |sum, part| {
                        Some(sum.plus(part.bound(order, span, &powers, ratio)?))
                    })
                })
                .collect::<Option<Vec<_>>>()
            else {
                continue;
            };
            let entry_tails = self
                .tables
                .constants
                .iter()
                .map(|letters| {
                    letters
                        .iter()
                        .fold(Wide::ZERO, |sum, (letter, _, modulus)| {
                            sum.plus(letter_tails[*letter].product(*modulus))
                        })
                })
                .collect::<Vec<_>>();
            if entry_tails.iter().any(|tail| tail.value().is_nan()) {
                return Err(nonfinite_account());
            }
            // Beyond the binary64 range the value is infinite.
            if entry_tails.iter().any(|tail| tail.value() > 1e300) {
                continue;
            }
            // Bounds of the integrated connection over the step, entry by
            // entry and in the weighted operator norm. The entries' tails,
            // like their rounding, are parts of them that their series lack.
            let uncertain = match &matrix_errors {
                EntryRounding::Plain(errors) => EntryRounding::Plain(
                    errors
                        .iter()
                        .zip(&entry_tails)
                        .map(|(error, tail)| error + tail.value())
                        .collect(),
                ),
                EntryRounding::Wide(errors) => EntryRounding::Wide(
                    errors
                        .iter()
                        .zip(&entry_tails)
                        .map(|(error, &tail)| error.plus(tail))
                        .collect(),
                ),
            };
            let (entry_integrals, integrated_norm) = connection_bounds(
                self.kernel,
                self.count,
                self.weights,
                &matrix_moduli,
                &uncertain,
                span,
                &powers,
                ratio,
            );
            // The truncation over the whole step. The defect of the Taylor
            // polynomials, `D_e = P_e' - A P_{e-1}`, consists of the products
            // `A_l y_k`, `l < order <= l + k`, that the recurrence leaves
            // out, and of the entries' tails times `P_{e-1}`; both are bounded
            // on the step by moduli. Every term of `D` has a degree of at
            // least `order` in the chart variable, so its integral over the
            // step is at most `span / (order + 1)` times that bound.
            let mut entry_terms = Vec::with_capacity(matrix_moduli.len() * order);
            for moduli in &matrix_moduli {
                entry_terms.extend(
                    moduli
                        .iter()
                        .zip(&powers)
                        .map(|(modulus, power)| modulus * power),
                );
            }
            let integral = span / (order + 1) as f64;
            let mut whole = vec![0.0_f64; size];
            // A modulus or a power of the step below the binary64 range is
            // raised to its floor, which a coefficient of the other factor
            // may multiply far beyond the true product (a constant of
            // `10^-150` against solution coefficients of `10^148`). The
            // products are then formed with wide exponents.
            if wide_moduli.is_some()
                || powers[order] <= f64::MIN_POSITIVE
                || smallest_modulus * powers[order] <= f64::MIN_POSITIVE
            {
                let (matrix_wide, solution_wide) =
                    wide_moduli.get_or_insert_with(|| wide_series(ar, &matrix, &solution));
                let mut power = Wide::from(1.0);
                let wide_powers = (0..=order)
                    .map(|_| {
                        let current = power;
                        power = power.times(span);
                        current
                    })
                    .collect::<Vec<_>>();
                // Every component's terms summed from the end: `[k]` holds
                // `sum_{j >= k} |y_j| span^j`.
                let suffixes = solution_wide
                    .iter()
                    .map(|moduli| {
                        let mut sums = vec![Wide::ZERO; order + 2];
                        for k in (0..moduli.len().min(order + 1)).rev() {
                            sums[k] = sums[k + 1].plus(moduli[k].product(wide_powers[k]));
                        }
                        sums
                    })
                    .collect::<Vec<_>>();
                for e in 1..self.count {
                    for row in 0..n {
                        let mut bound = Wide::ZERO;
                        for index in self.kernel.rows[row].clone() {
                            let source = (e - 1) * n + self.kernel.entries[index].column;
                            bound = bound.plus(entry_tails[index].product(suffixes[source][0]));
                            if e > 1 {
                                for (l, modulus) in matrix_wide[index].iter().enumerate() {
                                    bound = bound.plus(
                                        modulus
                                            .product(wide_powers[l])
                                            .product(suffixes[source][order - l]),
                                    );
                                }
                            }
                        }
                        whole[e * n + row] = bound.times(integral).value();
                    }
                }
            } else {
                for e in 1..self.count {
                    for row in 0..n {
                        // By moduli: `sum_l |a_l| span^l sum_{k >= order - l} |y_k| span^k`.
                        let mut moduli = 0.0;
                        let mut tail = Wide::ZERO;
                        for index in self.kernel.rows[row].clone() {
                            let source = (e - 1) * n + self.kernel.entries[index].column;
                            tail = tail.plus(entry_tails[index].times(sums[source]));
                            // The leading epsilon order is constant along the
                            // path: it leaves no products out.
                            if e > 1 {
                                let a = &entry_terms[index * order..(index + 1) * order];
                                let y = &suffixes[source * order..(source + 1) * order];
                                moduli += a.iter().zip(y).map(|(a, y)| a * y).sum::<f64>()
                                    + underflow_slack(
                                        order,
                                        matrix_moduli[index].iter().any(|&m| m > 0.0)
                                            && solution_moduli[source][1..]
                                                .iter()
                                                .any(|&m| m > 0.0),
                                    );
                            }
                        }
                        let products = mul_up(moduli, integral);
                        whole[e * n + row] =
                            tail.times(integral).plus(Wide::from(products)).value();
                    }
                }
            }
            // The letter rounding carried by the solution, see
            // `entry_rounding`.
            let mut kernel_rounding = vec![0.0_f64; size];
            for e in 1..self.count {
                for row in 0..n {
                    let entries = self.kernel.rows[row].clone();
                    let column = |index: usize| (e - 1) * n + self.kernel.entries[index].column;
                    kernel_rounding[e * n + row] = match &matrix_errors {
                        EntryRounding::Plain(errors) => entries.fold(0.0, |rounding, index| {
                            rounding + mul_up(mul_up(errors[index], span), sums[column(index)])
                        }),
                        EntryRounding::Wide(errors) => entries
                            .fold(Wide::ZERO, |rounding, index| {
                                rounding.plus(errors[index].times(span).times(sums[column(index)]))
                            })
                            .value(),
                    };
                }
            }
            // Integrals beyond the binary64 range ask for the raised order or
            // a shorter step, like a truncation bound beyond it, where the
            // entries' tails bring them; a coefficient of the connection or of
            // the solution beyond that range (a constant of `10^310`, a value
            // of `10^400`) has no binary64 account at any step.
            if !integrated_norm.is_finite() || entry_integrals.iter().any(|x| !x.is_finite()) {
                if integrated_norm.is_nan()
                    || entry_integrals.iter().any(|x| x.is_nan())
                    || matrix_moduli.iter().flatten().any(|m| m.is_infinite())
                    || solution_scales.iter().any(|scale| !scale.is_finite())
                {
                    return Err(nonfinite_account());
                }
                continue;
            }
            let mut truncation = 0.0_f64;
            let mut rounding = 0.0_f64;
            let mut evaluation = Vec::with_capacity(size);
            let mut local = Vec::with_capacity(size);
            let mut accepted = true;
            let mut precision_limited = false;
            let mut rounding_floor = 0.0_f64;
            for i in 0..size {
                // Test before taking the maximum with one, which would hide
                // a NaN.
                let magnitude = ar.magnitude(&end[i]);
                if !magnitude.is_finite() {
                    return Err(if ar.bounded() {
                        outside_double_double("a coefficient at the end of a chart")
                    } else {
                        Error::Numerical("nonfinite value in canonical kernel transport".into())
                    });
                }
                let scale = magnitude.max(1.0);
                // The whole-step bound, and as further safeguards the defect
                // at the end and the middle and the solution's Taylor tail.
                let local_truncation = nan_max(
                    nan_max(
                        mul_up(span, nan_max(end_defect[i], middle_defect[i])),
                        tails[i],
                    ),
                    whole[i],
                );
                // Rounding of the recurrence and of the defect evaluation
                // itself, of the letters, and of the final evaluation, each
                // a magnitude times the rounding unit (see
                // `Arithmetic::rounding`).
                let noise = 4.0 * ar.rounding(mul_up(span, nan_max(end_scale[i], middle_scale[i])));
                let horner_rounding = 4.0 * ar.rounding(sums[i]);
                let local_rounding = noise + kernel_rounding[i] + horner_rounding;
                // A truncation bound beyond the binary64 range misses the
                // budget like any other: the order is raised or the step
                // halved. NaN, or rounding beyond that range, ends the run.
                if local_truncation.is_nan() || !local_rounding.is_finite() {
                    return Err(nonfinite_account());
                }
                if local_truncation + local_rounding > self.budget * scale {
                    accepted = false;
                    // A step cannot shrink what rounding alone exceeds.
                    if local_rounding > self.budget * scale {
                        precision_limited = true;
                        rounding_floor = rounding_floor.max(div_up(local_rounding, scale));
                    }
                }
                // Quotients by large weights are kept at the binary64 floor:
                // an underflow would let the weighted bound win the minimum
                // with an erased estimate.
                truncation = truncation.max(div_up(local_truncation, self.weights[i]));
                rounding = rounding.max(div_up(local_rounding, self.weights[i]));
                evaluation.push(horner_rounding);
                local.push(local_truncation + local_rounding);
            }
            if precision_limited {
                self.rounding_floor
                    .set(self.rounding_floor.get().max(rounding_floor));
            }
            if accepted {
                return Ok((
                    end_parameter,
                    Accepted {
                        values: end,
                        scales: solution_scales,
                        roots: end_roots,
                        truncation,
                        rounding,
                        integrated_norm,
                        evaluation,
                        local,
                        entry_integrals,
                    },
                ));
            }
            if precision_limited {
                return Err(Error::InsufficientPrecision {
                    minimum_bits: ar.bits().saturating_mul(2),
                    context: "rounding of the canonical kernel exceeds its local error budget"
                        .into(),
                });
            }
        }
        Err(Error::Accuracy(format!(
            "canonical kernel chart at parameter {} did not meet its local error budget after {MAX_HALVINGS} halvings",
            center.to_f64()
        )))
    }
}
