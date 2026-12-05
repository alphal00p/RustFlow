//! Directed convolution of shifted source intervals with exact Taylor dyadics.

use super::*;
use rug::{
    Assign, Float as Mpfr,
    float::Round,
    ops::{AddAssignRound, AssignRound},
};
use std::cmp::Ordering;

fn range_error(p: Precision) -> Error {
    Error::InsufficientPrecision {
        minimum_bits: p.bits.saturating_mul(2),
        context: "exact-source residual exceeds the native floating-point range".into(),
    }
}

struct ProductScratch {
    value: Mpfr,
    min_exp: i64,
    max_exp: i64,
}

impl ProductScratch {
    fn new(bits: u32, min_exp: i64, max_exp: i64) -> Self {
        // Bound the temporary even when a caller uses unusually high
        // precision. The derivative may add the bits of an integer factor.
        let precision = if (256..=4096).contains(&bits) {
            2 * bits + usize::BITS
        } else {
            2
        };
        Self {
            value: Mpfr::new(precision),
            min_exp,
            max_exp,
        }
    }

    #[inline]
    fn product(&mut self, source: &Mpfr, point: &Mpfr) -> Option<&Mpfr> {
        if source.prec_64() + point.prec_64() > self.value.prec_64() {
            return None;
        }
        // SAFETY: Rug owns the initialized MPFR operands. The caller
        // supplies finite, nonzero values. The product's exponent is their
        // exponent sum or one less. MPFR exponents leave room for this sum.
        let exponent = unsafe { ((*source.as_raw()).exp as i64) + ((*point.as_raw()).exp as i64) };
        if exponent <= self.min_exp || exponent > self.max_exp {
            return None;
        }
        let rounding = self.value.assign_round(source * point, Round::Nearest);
        (rounding == Ordering::Equal).then_some(&self.value)
    }
}

struct SourceInterval {
    bounds: Interval,
    point: bool,
}

struct Interval {
    lower: Mpfr,
    upper: Mpfr,
}

impl Interval {
    fn zero(bits: u32) -> Self {
        Self {
            lower: Mpfr::with_val(bits, 0),
            upper: Mpfr::with_val(bits, 0),
        }
    }

    fn reset(&mut self) {
        self.lower.assign(0);
        self.upper.assign(0);
    }

    fn add(&mut self, other: &Self) {
        self.lower.add_assign_round(&other.lower, Round::Down);
        self.upper.add_assign_round(&other.upper, Round::Up);
    }

    fn source(value: &RealBall, negate: bool, p: Precision) -> Result<Option<SourceInterval>> {
        if value.is_exact_zero() {
            return Ok(None);
        }
        let lower = value.lower_bound().into_raw();
        let upper = value.upper_bound().into_raw();
        if !lower.is_finite() || !upper.is_finite() || lower > upper {
            return Err(range_error(p));
        }
        let point = lower.is_normal() && lower == upper;
        let bounds = if negate {
            Self {
                lower: -upper,
                upper: -lower,
            }
        } else {
            Self { lower, upper }
        };
        Ok(Some(SourceInterval { bounds, point }))
    }

    #[inline]
    fn add_product(&mut self, source: &SourceInterval, point: &Mpfr, scratch: &mut ProductScratch) {
        // The two FMAs for a point interval have the same exact product.
        // Adding an exact, in-range product reproduces each directed FMA,
        // including the sign of zero on exact cancellation.
        if source.point
            && let Some(product) = scratch.product(&source.bounds.lower, point)
        {
            self.lower.add_assign_round(product, Round::Down);
            self.upper.add_assign_round(product, Round::Up);
            return;
        }
        let source = &source.bounds;
        let (lower, upper) = if point.is_sign_negative() {
            (&source.upper, &source.lower)
        } else {
            (&source.lower, &source.upper)
        };
        self.lower.add_assign_round(lower * point, Round::Down);
        self.upper.add_assign_round(upper * point, Round::Up);
    }

    fn pack(self, p: Precision) -> Result<RealBall> {
        if !self.lower.is_finite() || !self.upper.is_finite() || self.lower > self.upper {
            return Err(range_error(p));
        }
        let lower = Float::from_raw(self.lower);
        if lower.as_raw() == &self.upper {
            return Ok(RealBall::exact(lower));
        }
        let ball = ball::from_bounds(lower, Float::from_raw(self.upper));
        if !ball.center.is_finite() || !ball.radius.is_finite() {
            return Err(range_error(p));
        }
        Ok(ball)
    }
}

struct SourceTerm {
    degree: usize,
    re: Option<SourceInterval>,
    im: Option<SourceInterval>,
}

struct ShiftedSource {
    len: usize,
    terms: Vec<SourceTerm>,
}

impl ShiftedSource {
    fn new(polynomial: &BallPolynomial, negate: bool, p: Precision) -> Result<Self> {
        let mut terms = Vec::new();
        for (degree, value) in polynomial.coefficients().iter().enumerate() {
            let re = Interval::source(&value.re, negate, p)?;
            let im = Interval::source(&value.im, negate, p)?;
            if re.is_some() || im.is_some() {
                terms.push(SourceTerm { degree, re, im });
            }
        }
        Ok(Self {
            len: polynomial.coefficients().len(),
            terms,
        })
    }
}

struct Accumulator {
    re: Interval,
    im: Interval,
}

impl Accumulator {
    fn zero(bits: u32) -> Self {
        Self {
            re: Interval::zero(bits),
            im: Interval::zero(bits),
        }
    }

    /// Form each entry polynomial's coefficient before adding it to the row.
    /// Its terms can cancel at a much smaller scale than the partial row sum.
    fn add_convolution(
        residual: &mut [Self],
        source: &ShiftedSource,
        values: &[Vec<C>],
        column: usize,
        bits: u32,
        scratch: &mut ProductScratch,
    ) {
        if values.is_empty() || source.terms.is_empty() {
            return;
        }
        if let [term] = source.terms.as_slice() {
            for (sum, row) in residual[term.degree..].iter_mut().zip(values) {
                let y = &row[column];
                sum.add_product(term, y.re.as_raw(), y.im.as_raw(), scratch);
            }
            return;
        }
        let mut entry = Self::zero(bits);
        let degree = source.terms.last().unwrap().degree;
        for (k, sum) in residual.iter_mut().take(values.len() + degree).enumerate() {
            entry.re.reset();
            entry.im.reset();
            for term in &source.terms {
                if term.degree > k {
                    break;
                }
                if let Some(row) = values.get(k - term.degree) {
                    let y = &row[column];
                    entry.add_product(term, y.re.as_raw(), y.im.as_raw(), scratch);
                }
            }
            sum.re.add(&entry.re);
            sum.im.add(&entry.im);
        }
    }

    #[inline]
    fn add_product(
        &mut self,
        source: &SourceTerm,
        re: &Mpfr,
        im: &Mpfr,
        scratch: &mut ProductScratch,
    ) {
        if !re.is_zero() {
            if let Some(value) = &source.re {
                self.re.add_product(value, re, scratch);
            }
            if let Some(value) = &source.im {
                self.im.add_product(value, re, scratch);
            }
        }
        if !im.is_zero() {
            if let Some(value) = &source.re {
                self.im.add_product(value, im, scratch);
            }
            if let Some(value) = &source.im {
                self.re.add_product(value, &im.as_neg(), scratch);
            }
        }
    }

    fn pack(self, p: Precision) -> Result<ComplexBall> {
        Ok(ComplexBall::new(self.re.pack(p)?, self.im.pack(p)?))
    }
}

/// Preserve every stored bit and give multiplication room for the full
/// integer factor. Check the ternary result as well as finiteness, since
/// excess precision alone cannot prevent a range error.
fn derivative(value: &Float, factor: usize, factor_bits: u32, p: Precision) -> Result<Mpfr> {
    let bits = value
        .prec()
        .checked_add(factor_bits)
        .ok_or_else(|| Error::Limit("exact-source derivative precision overflow".into()))?;
    let (value, rounded) = Mpfr::with_val_round(bits, value.as_raw() * factor, Round::Nearest);
    if rounded != Ordering::Equal || !value.is_finite() {
        return Err(range_error(p));
    }
    Ok(value)
}

fn product_len(left: usize, right: usize) -> Result<usize> {
    if left == 0 || right == 0 {
        return Ok(0);
    }
    (left - 1)
        .checked_add(right)
        .ok_or_else(|| Error::Limit("exact-source residual degree overflow".into()))
}

pub(super) fn construct(
    p: Precision,
    rows: &[ExactPolynomialRow],
    center: &C,
    coefficients: &[Vec<C>],
    channels: usize,
) -> Result<ExactSourceResidual> {
    construct_masked(p, rows, center, coefficients, channels, None)
}

/// `construct`, leaving the residual of every row with `active[i] == false`
/// as the zero polynomial. All range checks still cover every coefficient,
/// and every denominator enclosure is still built.
pub(super) fn construct_masked(
    p: Precision,
    rows: &[ExactPolynomialRow],
    center: &C,
    coefficients: &[Vec<C>],
    channels: usize,
    active: Option<&[bool]>,
) -> Result<ExactSourceResidual> {
    let min_exp = rug::float::exp_min();
    let max_exp = rug::float::exp_max();
    // Rug saturates its public range getters at i32 limits. In that rare case
    // the exponents of MPFR's smallest/largest finite positive values give the
    // actual limits, without creating an integer proportional to the exponent.
    let min_exp = if min_exp == i32::MIN {
        let mut tiny = Mpfr::new(2);
        tiny.next_up();
        stored_exponent(&Float::from_raw(tiny)).unwrap()
    } else {
        i64::from(min_exp)
    };
    let max_exp = if max_exp == i32::MAX {
        let mut huge = Mpfr::with_val(2, f64::INFINITY);
        huge.next_down();
        stored_exponent(&Float::from_raw(huge)).unwrap()
    } else {
        i64::from(max_exp)
    };
    let in_range = |value: &C| {
        [&value.re, &value.im]
            .into_iter()
            .all(|v| stored_exponent(v).is_none_or(|e| (min_exp..=max_exp).contains(&e)))
    };
    if !in_range(center) {
        return Err(range_error(p));
    }
    let n = rows.len();
    let mut solution_lengths = vec![0; n * channels];
    for (degree, values) in coefficients.iter().enumerate() {
        for (value, len) in values.iter().zip(&mut solution_lengths) {
            if !in_range(value) {
                return Err(range_error(p));
            }
            if !value.is_zero() {
                *len = degree + 1;
            }
        }
    }

    let all_real = polynomials::all_real(rows, center, coefficients);
    let variable = Arc::new(PolyVariable::Temporary(0));
    let complex_ring = FloatField::from_rep(dyadic_ball(p, &p.zero()));
    let real_ring = FloatField::from_rep(RealBall::exact(p.real(0)));
    let complex_center = dyadic_ball(p, center);
    let mut real_center = RealBall::exact(center.re.clone());
    real_center.set_precision(p.bits);
    let polynomial =
        |values| BallPolynomial::from_coefficients(&complex_ring, values, variable.clone());
    let shift = |source: &[Gaussian]| {
        if all_real {
            let real = UnivariatePolynomial::from_coefficients(
                &real_ring,
                source
                    .iter()
                    .map(|a| RealBall::from_rational_ball(&a.re, &Rational::zero(), p.bits))
                    .collect(),
                variable.clone(),
            );
            polynomials::promote(p, real.shift_var(&real_center))
        } else {
            polynomials::shift_complex_source(
                polynomial(source.iter().map(|a| exact_ball(a, p)).collect()),
                &complex_center,
                &variable,
            )
        }
    };

    let mut residuals = vec![polynomial(Vec::new()); n * channels];
    let mut denominators = Vec::with_capacity(n);
    let mut entries = Vec::new();
    let mut scratch = ProductScratch::new(p.bits, min_exp, max_exp);
    for (i, row) in rows.iter().enumerate() {
        let expanded = shift(&row.denominator);
        let denominator = ShiftedSource::new(&expanded, false, p)?;
        let mut factors = Vec::with_capacity(row.denominator_factors.len());
        for (factor, multiplicity) in &row.denominator_factors {
            let shifted = shift(factor);
            if shifted.coefficients().iter().any(|value| {
                [&value.re, &value.im]
                    .into_iter()
                    .any(|part| !part.lower_bound().is_finite() || !part.upper_bound().is_finite())
            }) {
                // Only a complete factorization certifies a product. The expanded
                // denominator can still give a positive lower bound on its own.
                factors.clear();
                break;
            }
            factors.push((shifted, *multiplicity));
        }
        for (column, a) in &row.entries {
            let offset = column / n;
            let component = column % n;
            if (0..channels - offset).any(|c| solution_lengths[c * n + component] != 0) {
                entries.push((*column, ShiftedSource::new(&shift(a), true, p)?));
            }
        }
        for channel in (0..channels).filter(|_| active.is_none_or(|active| active[i])) {
            let index = channel * n + i;
            let active_entries = entries
                .iter()
                .filter(|(column, _)| column / n <= channel)
                .map(|(column, source)| ((channel - column / n) * n + column % n, source));
            let derivative_len = solution_lengths[index].saturating_sub(1);
            let mut len = product_len(denominator.len, derivative_len)?;
            for (solution, source) in active_entries.clone() {
                len = len.max(product_len(source.len, solution_lengths[solution])?);
            }
            let mut residual: Vec<_> = (0..len).map(|_| Accumulator::zero(p.bits)).collect();
            if !denominator.terms.is_empty() {
                for (k, values) in coefficients
                    .iter()
                    .enumerate()
                    .take(derivative_len + 1)
                    .skip(1)
                {
                    let value = &values[index];
                    let factor_bits = usize::BITS - k.leading_zeros();
                    let re = derivative(&value.re, k, factor_bits, p)?;
                    let im = derivative(&value.im, k, factor_bits, p)?;
                    for term in &denominator.terms {
                        residual[term.degree + k - 1].add_product(term, &re, &im, &mut scratch);
                    }
                }
            }
            for (solution, source) in active_entries {
                let values = &coefficients[..solution_lengths[solution]];
                Accumulator::add_convolution(
                    &mut residual,
                    source,
                    values,
                    solution,
                    p.bits,
                    &mut scratch,
                );
            }
            residuals[index] = polynomial(
                residual
                    .into_iter()
                    .map(|sum| sum.pack(p))
                    .collect::<Result<Vec<_>>>()?,
            );
        }
        entries.clear();
        denominators.push(DenominatorEnclosure { expanded, factors });
    }
    Ok(ExactSourceResidual::from_polynomials(
        p,
        residuals,
        denominators,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn gaussian(re: (i64, i64), im: (i64, i64)) -> Gaussian {
        Gaussian::new(Rational::from(re), Rational::from(im))
    }

    fn contains(ball: &ComplexBall, exact: &Gaussian) {
        for (part, value) in [(&ball.re, &exact.re), (&ball.im, &exact.im)] {
            assert!(part.lower_bound().to_rational() <= *value);
            assert!(part.upper_bound().to_rational() >= *value);
        }
    }

    fn assert_point_fma(
        source: &Mpfr,
        point: &Mpfr,
        initial: &Mpfr,
        expected_shared: bool,
        scratch: &mut ProductScratch,
    ) {
        let mut low = initial.clone();
        let mut high = initial.clone();
        low.add_assign_round(source * point, Round::Down);
        high.add_assign_round(source * point, Round::Up);
        let source = SourceInterval {
            bounds: Interval {
                lower: source.clone(),
                upper: source.clone(),
            },
            point: true,
        };
        assert_eq!(
            scratch.product(&source.bounds.lower, point).is_some(),
            expected_shared
        );
        let mut actual = Interval {
            lower: initial.clone(),
            upper: initial.clone(),
        };
        actual.add_product(&source, point, scratch);
        for (actual, expected) in [(&actual.lower, &low), (&actual.upper, &high)] {
            assert_eq!(actual.prec(), expected.prec());
            assert_eq!(actual, expected);
            assert_eq!(actual.is_sign_negative(), expected.is_sign_negative());
        }
    }

    #[test]
    fn shared_point_product_matches_directed_fma_at_mixed_precision() {
        let bits = 1040;
        let mut scratch = ProductScratch::new(bits, -32_000_000, 32_000_000);
        let source = Mpfr::with_val(bits, -0.75);
        for point_bits in [31, bits, bits + 17, bits + 129] {
            let use_shared_product = point_bits <= bits + usize::BITS;
            let half = Mpfr::with_val(point_bits, 0.5);
            for initial in [Mpfr::with_val(bits, 0.375), Mpfr::with_val(bits, -0.0)] {
                assert_point_fma(&source, &half, &initial, use_shared_product, &mut scratch);
            }
            let third = Mpfr::with_val(point_bits, Mpfr::with_val(2, 1) / 3);
            let large = Mpfr::with_val(bits, 1) << 2048i32;
            assert_point_fma(&source, &third, &large, use_shared_product, &mut scratch);
        }
    }

    #[test]
    fn shared_point_product_preserves_fma_across_active_exponent_limits() {
        use std::ffi::{c_int, c_long};
        unsafe extern "C" {
            fn mpfr_buildopt_tls_p() -> c_int;
            fn mpfr_get_emin() -> c_long;
            fn mpfr_get_emax() -> c_long;
            fn mpfr_set_emin(exponent: c_long) -> c_int;
            fn mpfr_set_emax(exponent: c_long) -> c_int;
        }
        struct RestoreRange(c_long, c_long);
        impl Drop for RestoreRange {
            fn drop(&mut self) {
                // SAFETY: These limits were valid on entry on this thread.
                unsafe {
                    assert_eq!(mpfr_set_emin(self.0), 0);
                    assert_eq!(mpfr_set_emax(self.1), 0);
                }
            }
        }
        // SAFETY: These functions take no pointers. Narrow the exponent
        // range only when MPFR stores it in thread-local state.
        let _restore = unsafe {
            if mpfr_buildopt_tls_p() == 0 {
                return;
            }
            let prior = RestoreRange(mpfr_get_emin(), mpfr_get_emax());
            assert_eq!(mpfr_set_emin(-8), 0);
            assert_eq!(mpfr_set_emax(8), 0);
            prior
        };
        let bits = 1040;
        let mut scratch = ProductScratch::new(bits, -8, 8);
        for (a, b, initial, shared) in [
            // The product overflows on its own, but cancellation in the FMA
            // makes the result representable.
            (64.0, 4.0, -128.0, false),
            (0.0078125, 0.125, 1.0, false),
            (2.0, 0.5, -1.0, true),
        ] {
            let source = Mpfr::with_val(bits, a);
            let point = Mpfr::with_val(87, b);
            let initial = Mpfr::with_val(bits, initial);
            assert_point_fma(&source, &point, &initial, shared, &mut scratch);
        }
    }

    #[test]
    fn late_width_dominance_survives_an_earlier_defect_rejection() {
        let p = Precision { bits: 1040 };
        let unit = gaussian((1, 1), (0, 1));
        let a = gaussian((1, 3), (0, 1));
        let row = |entries| ExactPolynomialRow {
            denominator: vec![unit.clone()],
            denominator_factors: vec![],
            entries,
        };
        let rows = [
            row(vec![(0, vec![unit.clone()])]),
            row(vec![]),
            row(vec![(0, vec![a.clone()]), (1, vec![-a])]),
        ];
        let mixed = Precision { bits: 1200 };
        let values = [mixed.i(1), p.i(1), p.i(1)];
        let coefficients = [values.to_vec()];
        let tolerance = Float::from_raw(Mpfr::with_val(p.bits, 1) >> 1200i32);
        let budget = Some((values.as_slice(), &tolerance));
        let ball = ExactSourceResidual::new(p, &rows, &p.zero(), &coefficients, 1).unwrap();
        let bounds = ball.defect_bounds(p, &p.i(1), None).unwrap();
        assert_eq!(bounds[0], p.real(1));
        assert!(bounds[0] > tolerance);
        let adaptive = crate::ode::integer_residual::AdaptiveResidual::new(
            p,
            &rows,
            &p.zero(),
            &coefficients,
            1,
            &crate::CancellationToken::default(),
        )
        .unwrap();
        let hint = |result| match result {
            Err(Error::InsufficientPrecision {
                minimum_bits,
                context,
            }) => {
                assert!(minimum_bits > p.bits + 32);
                assert_eq!(
                    context,
                    "exact-source residual enclosure in component 2 exceeds the local error budget"
                );
                minimum_bits
            }
            other => panic!("expected a late-row precision hint, got {other:?}"),
        };
        assert_eq!(
            hint(ball.defect_bounds(p, &p.i(1), budget)),
            hint(adaptive.defect_bounds(p, &p.i(1), budget))
        );
    }

    #[test]
    fn directed_complex_convolution_contains_full_sparse_multichannel_defect() {
        let p = Precision { bits: 53 };
        let point = |bits, re, im| C::new(Float::with_val(bits, re), Float::with_val(bits, im));
        let zero = gaussian((0, 1), (0, 1));
        let unit = gaussian((1, 1), (0, 1));
        let a = gaussian((1, 3), (-2, 7));
        let b = gaussian((-3, 11), (2, 13));
        let mut sparse = vec![zero.clone(); 19];
        sparse[0] = a.clone();
        sparse[18] = b.clone();
        let rows = [
            ExactPolynomialRow {
                denominator: vec![a.clone(), b.clone()],
                denominator_factors: vec![(vec![a.clone(), b.clone()], 1)],
                entries: vec![(0, sparse), (3, vec![b.clone()]), (4, vec![a.clone()])],
            },
            ExactPolynomialRow {
                denominator: vec![unit],
                denominator_factors: Vec::new(),
                entries: vec![(1, vec![a]), (2, vec![b])],
            },
        ];
        let center = point(93, 0.125, -0.25);
        let coefficients = (0..7)
            .map(|k| {
                (0..6)
                    .map(|i| {
                        let bits = if i % 2 == 0 { 19 } else { 113 };
                        let v = |a| Float::from_raw(Mpfr::with_val(bits, Mpfr::with_val(5, a) / 3));
                        C::new(v(k - 2 * i), v(2 * k - i - 7))
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let dyadic = |value: &C| Gaussian::new(value.re.to_rational(), value.im.to_rational());
        let (expected, _) = polynomials::construct(
            FloatField::from_rep(zero.clone()),
            &rows,
            dyadic(&center),
            &coefficients,
            3,
            dyadic,
            Clone::clone,
            |poly, center, _| poly.shift_var(center),
            |left, right, _| left * right,
        );
        let actual = ExactSourceResidual::new(p, &rows, &center, &coefficients, 3).unwrap();
        let portable = ExactSourceResidual::polynomial_balls(p, &rows, &center, &coefficients, 3);
        for residuals in [&actual.residuals, &portable.residuals] {
            for (row, exact) in residuals.iter().zip(&expected) {
                assert_eq!(row.coefficients().len(), exact.coefficients().len());
                for (ball, exact) in row.coefficients().iter().zip(exact.coefficients()) {
                    contains(ball, exact);
                }
            }
        }
        assert_eq!(actual.residuals[0].degree(), 24);
    }

    #[test]
    fn directed_convolution_preserves_derivative_cancellation_and_constant_charts() {
        let p = Precision { bits: 53 };
        let row = ExactPolynomialRow {
            denominator: vec![gaussian((1, 1), (0, 1))],
            denominator_factors: Vec::new(),
            entries: vec![(0, vec![gaussian((1, 1), (0, 1))])],
        };
        // The constant term of P'-P cancels exactly. The higher stored
        // coefficients only approximately satisfy the same recurrence.
        let value = Float::with_val(113, 0.375);
        let point = C::new(value.clone(), -value);
        let coefficients = vec![
            vec![point.clone()],
            vec![point.clone()],
            vec![C::new(Float::with_val(19, 0.2), Float::with_val(19, -0.2))],
        ];
        let chart =
            ExactSourceResidual::new(p, std::slice::from_ref(&row), &p.zero(), &coefficients, 1)
                .unwrap();
        let a = chart.residuals[0].coefficients();
        assert_eq!(a.len(), 3);
        assert!(a[0].is_exact_zero());
        for (k, ball) in a.iter().enumerate().skip(1) {
            let exact = |value: &C| Gaussian::new(value.re.to_rational(), value.im.to_rational());
            let mut value = -exact(&coefficients[k][0]);
            if let Some(next) = coefficients.get(k + 1) {
                value += &exact(&next[0]) * gaussian(((k + 1) as i64, 1), (0, 1));
            }
            contains(ball, &value);
            assert!(!ball.is_exact_zero());
        }
        let constant = ExactSourceResidual::new(p, &[row], &p.zero(), &[vec![p.i(3)]], 1).unwrap();
        contains(
            &constant.residuals[0].get_constant(),
            &gaussian((-3, 1), (0, 1)),
        );
        assert_eq!(constant.residuals[0].degree(), 0);
    }

    #[test]
    fn entry_terms_cancel_before_combining_with_a_much_larger_row() {
        let p = Precision { bits: 53 };
        let unit = gaussian((1, 1), (0, 1));
        let zero = gaussian((0, 1), (0, 1));
        let scale = gaussian((1 << 40, 1), (0, 1));
        let row = |entries| ExactPolynomialRow {
            denominator: vec![unit.clone()],
            denominator_factors: vec![],
            entries,
        };
        let rows = [
            row(vec![
                (1, vec![unit.clone(), unit.clone()]),
                (2, vec![zero, &scale * &scale]),
            ]),
            row(vec![(2, vec![-unit.clone()])]),
            row(vec![]),
        ];
        let coefficients = [
            vec![p.zero(), p.i(1), p.i(1)],
            vec![p.zero(), p.i(-1), p.zero()],
            vec![
                C::new(Float::with_val(53, 2.0_f64.powi(79)), p.real(0)),
                p.zero(),
                p.zero(),
            ],
        ];
        let step = p.rational(&Rational::from((1, 1024)));
        let values = [
            C::new(Float::with_val(53, 2.0_f64.powi(59)), p.real(0)),
            p.rational(&Rational::from((1023, 1024))),
            p.i(1),
        ];
        let tolerance = Float::with_val(53, 2.0_f64.powi(-62));
        let chart = ExactSourceResidual::new(p, &rows, &p.zero(), &coefficients, 1).unwrap();
        assert!(chart.residuals[0].coefficients()[1].is_exact_zero());
        let bound = chart
            .defect_bounds(p, &step, Some((&values, &tolerance)))
            .unwrap();
        assert!(super::super::bounds_fit_budget(
            p, &bound, &values, &tolerance
        ));
    }

    #[test]
    fn zero_solution_does_not_require_an_unrepresentable_source_translation() {
        let p = Precision { bits: 53 };
        let unit = gaussian((1, 1), (0, 1));
        let zero = gaussian((0, 1), (0, 1));
        let row = ExactPolynomialRow {
            denominator: vec![unit.clone()],
            denominator_factors: vec![],
            entries: vec![(0, vec![zero.clone(), zero, unit])],
        };
        let center = C::new(
            Float::from_raw(Mpfr::with_val(53, 1) << (rug::float::exp_max() - 2)),
            p.real(0),
        );
        let chart = ExactSourceResidual::new(p, &[row], &center, &[vec![p.zero()]], 1).unwrap();
        assert!(chart.defect_bounds(p, &p.i(1), None).unwrap()[0].is_zero());
    }

    #[test]
    fn valid_expanded_denominator_survives_an_unrepresentable_auxiliary_factor() {
        let p = Precision { bits: 53 };
        let s = gaussian((1, 1 << 40), (0, 1));
        let f = vec![
            gaussian((2, 1), (0, 1)),
            gaussian((0, 1), (0, 1)),
            gaussian((1, 1), (0, 1)),
        ];
        let row = ExactPolynomialRow {
            denominator: f.iter().map(|x| x * &s).collect(),
            denominator_factors: vec![(vec![s], 1), (f, 1)],
            entries: vec![],
        };
        let center = C::new(
            Float::from_raw(Mpfr::with_val(53, 1) << (rug::float::exp_max() / 2 + 3)),
            p.real(0),
        );
        let chart = ExactSourceResidual::new(p, &[row], &center, &[vec![p.i(1)]], 1).unwrap();
        assert!(chart.denominators[0].factors.is_empty());
        assert!(chart.defect_bounds(p, &p.i(1), None).unwrap()[0].is_zero());

        let small = gaussian((1, 17), (0, 1));
        let row = ExactPolynomialRow {
            denominator: vec![small.clone()],
            denominator_factors: vec![(vec![small], 1)],
            entries: vec![],
        };
        let mut chart = ExactSourceResidual::new(p, &[row], &p.zero(), &[vec![p.i(1)]], 1).unwrap();
        chart.denominators[0].factors.clear();
        let bound = chart.denominators[0].lower(&p.real(1), p);
        assert!(bound > p.real(0) && bound.to_rational() <= Rational::from((1, 17)));
    }

    #[test]
    fn directed_convolution_rejects_unrepresentable_native_derivative() {
        let p = Precision { bits: 53 };
        let rows = [ExactPolynomialRow {
            denominator: vec![gaussian((1, 1), (0, 1))],
            denominator_factors: Vec::new(),
            entries: Vec::new(),
        }];
        let huge = Float::from_raw(Mpfr::with_val(p.bits, 1) << (rug::float::exp_max() - 1));
        let coefficients = vec![
            vec![p.zero()],
            vec![p.zero()],
            vec![C::new(huge, p.real(0))],
        ];
        assert!(matches!(
            ExactSourceResidual::new(p, &rows, &p.zero(), &coefficients, 1),
            Err(Error::InsufficientPrecision { .. })
        ));
    }

    #[test]
    fn masked_rows_keep_active_residuals_and_zero_inactive_bounds() {
        for bits in [53, 201, 933] {
            let p = Precision { bits };
            let unit = ExactPolynomialRow {
                denominator: vec![gaussian((1, 1), (0, 1))],
                denominator_factors: Vec::new(),
                entries: Vec::new(),
            };
            let row = |shift: i64| ExactPolynomialRow {
                denominator: vec![gaussian((2, 1), (0, 1)), gaussian((-1, 3), (1, 5))],
                denominator_factors: vec![(vec![gaussian((2, 1), (0, 1)), gaussian((-1, 3), (1, 5))], 1)],
                entries: vec![
                    (0, vec![gaussian((shift, 7), (1, 2)), gaussian((3, 11), (0, 1))]),
                    (2, vec![gaussian((-5, 13), (-2, 9))]),
                ],
            };
            let rows = vec![row(1), unit.clone(), row(-4), unit];
            let coefficients = (0..12)
                .map(|k| (0..4).map(|i| p.complex(k - 3 * i, 2 * i - k)).collect::<Vec<_>>())
                .collect::<Vec<_>>();
            let center = p.parse("0.25", "-0.5").unwrap();
            let step = p.parse("0.125", "0.0625").unwrap();
            let full = ExactSourceResidual::new(p, &rows, &center, &coefficients, 1).unwrap();
            let active = [true, false, true, false];
            let masked =
                ExactSourceResidual::new_masked(p, &rows, &center, &coefficients, &active).unwrap();
            let full_bounds = full.defect_bounds(p, &step, None).unwrap();
            let masked_bounds = masked.defect_bounds(p, &step, None).unwrap();
            for (i, &active) in active.iter().enumerate() {
                if active {
                    assert_eq!(masked_bounds[i], full_bounds[i]);
                    let (a, b) = (&masked.residuals[i], &full.residuals[i]);
                    assert_eq!(a.coefficients().len(), b.coefficients().len());
                    for (a, b) in a.coefficients().iter().zip(b.coefficients()) {
                        for (a, b) in [(&a.re, &b.re), (&a.im, &b.im)] {
                            assert_eq!(a.center.serialize(), b.center.serialize());
                            assert_eq!(a.radius.serialize(), b.radius.serialize());
                        }
                    }
                } else {
                    assert!(masked_bounds[i].is_zero() && full_bounds[i] > p.real(0));
                }
            }
            assert!(ExactSourceResidual::new_masked(p, &rows, &center, &coefficients, &active[..3]).is_err());
        }
    }
}
