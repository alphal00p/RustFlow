use std::sync::Arc;
use symbolica::domains::factorized_rational_polynomial::{
    FactorizedRationalPolynomial, FactorizedRationalPolynomialField,
    FromNumeratorAndFactorizedDenominator,
};
use symbolica::domains::integer::Integer;
use symbolica::poly::{PolyVariable, polynomial::MultivariatePolynomial};
use symbolica::prelude::*;

mod divisibility;

type Polynomial = MultivariatePolynomial<IntegerRing, u16>;
type Rational = FactorizedRationalPolynomial<IntegerRing, u16>;

/// A native coefficient whose denominator bases may be known to be primitive,
/// distinct, positive-leading primes and coprime to its numerator.
#[derive(Clone, Debug)]
pub(super) struct Coefficient {
    value: Rational,
    reduced_prime_bases: bool,
}

impl Coefficient {
    pub(super) fn from_num_den(numerator: Polynomial, denominator: Polynomial) -> Self {
        let univariate = has_at_most_one_active_variable(&denominator);
        let value = Rational::from_num_den(numerator, vec![(denominator, 1)], &Z, true);
        // Symbolica's integer univariate factorization is complete. Its
        // multivariate factorization can leave composite bases in some modes.
        // A primitive total-degree-one base is prime in either case.
        let reduced_prime_bases = univariate
            || value.denominators.iter().all(|(base, _)| {
                base.exponents_iter().all(|exponents| {
                    exponents
                        .iter()
                        .try_fold(1u16, |left, &exponent| left.checked_sub(exponent))
                        .is_some()
                }) && base.content().is_one()
            });
        Self {
            value,
            reduced_prime_bases,
        }
    }

    pub(super) fn as_rational(&self) -> &Rational {
        &self.value
    }

    pub(super) fn is_zero(&self) -> bool {
        self.value.is_zero()
    }

    /// Whether the value is a rational number, with no polynomial part or
    /// denominator factor in any variable.
    pub(super) fn is_constant(&self) -> bool {
        self.value.denominators.is_empty() && self.value.numerator.is_constant()
    }

    /// An upper bound on the word operations of `is_constant`: a single
    /// numerator term without denominator factors scans every exponent.
    pub(super) fn constant_check_work(&self) -> usize {
        if !self.value.denominators.is_empty() || self.value.numerator.nterms() != 1 {
            1
        } else {
            self.value.numerator.nvars().max(1)
        }
    }

    fn shares_prime_bases_with(&self, other: &Self) -> bool {
        self.reduced_prime_bases
            && other.reduced_prime_bases
            && self.value.get_variables() == other.value.get_variables()
    }
}

#[cfg(test)]
impl PartialEq for Coefficient {
    fn eq(&self, other: &Self) -> bool {
        self.value == other.value
    }
}

fn has_at_most_one_active_variable(polynomial: &Polynomial) -> bool {
    if polynomial.nvars() <= 1 {
        return true;
    }
    let mut active = None;
    for exponents in polynomial.exponents_iter() {
        for (index, &exponent) in exponents.iter().enumerate() {
            if exponent != 0 && *active.get_or_insert(index) != index {
                return false;
            }
        }
    }
    true
}

pub(super) struct CoefficientField(FactorizedRationalPolynomialField<IntegerRing, u16>);

impl CoefficientField {
    pub(super) fn new(variables: Arc<Vec<PolyVariable>>) -> Self {
        Self(FactorizedRationalPolynomialField::new(Z, variables))
    }

    pub(super) fn zero(&self) -> Coefficient {
        Coefficient {
            value: self.0.zero(),
            reduced_prime_bases: true,
        }
    }

    pub(super) fn one(&self) -> Coefficient {
        Coefficient {
            value: self.0.one(),
            reduced_prime_bases: true,
        }
    }

    pub(super) fn mul(&self, a: &Coefficient, b: &Coefficient) -> Coefficient {
        if let Some((a, b)) = on_one_map(&a.value, &b.value) {
            return Coefficient {
                value: self.0.mul(&a, &b),
                reduced_prime_bases: false,
            };
        }
        // Symbolica cancels each unshared denominator base against the opposite
        // numerator. Shared prime bases divide neither numerator. Primitivity
        // and the signs of the bases are preserved in the same variable order.
        Coefficient {
            value: self.0.mul(&a.value, &b.value),
            reduced_prime_bases: a.shares_prime_bases_with(b),
        }
    }

    pub(super) fn add(&self, a: &Coefficient, b: &Coefficient) -> Coefficient {
        if a.is_zero() {
            return b.clone();
        }
        if b.is_zero() {
            return a.clone();
        }
        if let Some((a, b)) = on_one_map(&a.value, &b.value) {
            return Coefficient {
                value: self.0.add(&a, &b),
                reduced_prime_bases: false,
            };
        }
        let reduced_prime_bases = a.shares_prime_bases_with(b);
        let a = &a.value;
        let b = &b.value;
        let value =
            if reduced_prime_bases && !(a.denominators.is_empty() && b.denominators.is_empty()) {
                add_reduced(a, b)
            } else {
                self.0.add(a, b)
            };
        Coefficient {
            value,
            reduced_prime_bases,
        }
    }
}

/// Both operands rewritten onto one variable map, or `None` if every part of
/// both already uses the left numerator's map.
///
/// Symbolica unifies operands with differing maps only in their numerators
/// and the left operand's denominator bases. The right operand's bases keep
/// their old map, so the result holds bases in two maps. A later operation
/// whose left bases disagree with the right numerator then remaps that
/// numerator back and forth and recurses until the stack overflows. Native
/// expansion meets differing maps when a seed from an earlier rule set lacks
/// a parameter of the current one. Rewriting every part onto the union of
/// all their maps first keeps each result in a single map.
fn on_one_map(a: &Rational, b: &Rational) -> Option<(Rational, Rational)> {
    fn parts(value: &Rational) -> impl Iterator<Item = &Polynomial> + '_ {
        std::iter::once(&value.numerator).chain(value.denominators.iter().map(|(base, _)| base))
    }
    let map = a.numerator.variables();
    if parts(a).chain(parts(b)).all(|part| part.variables() == map) {
        return None;
    }
    // Unification keeps the left map and appends the right one's new
    // variables, so the union extends the left numerator's map.
    let mut union = a.numerator.zero();
    for part in parts(a).chain(parts(b)) {
        union.unify_variables(&mut part.zero());
    }
    let remap = |part: &Polynomial| {
        let mut part = part.clone();
        union.clone().unify_variables(&mut part);
        debug_assert!(part.variables() == union.variables());
        part
    };
    let rewrite = |value: &Rational| Rational {
        numerator: remap(&value.numerator),
        numer_coeff: value.numer_coeff.clone(),
        denom_coeff: value.denom_coeff.clone(),
        denominators: value
            .denominators
            .iter()
            .map(|(base, power)| (remap(base), *power))
            .collect(),
    };
    Some((rewrite(a), rewrite(b)))
}

fn add_reduced(a: &Rational, b: &Rational) -> Rational {
    let mut left = a.numerator.clone();
    let mut right = b.numerator.clone();
    let mut bases = Vec::with_capacity(a.denominators.len() + b.denominators.len());
    for (base, left_power) in &a.denominators {
        let right_power = b
            .denominators
            .iter()
            .find(|(candidate, _)| candidate == base)
            .map_or(0, |(_, power)| *power);
        let left_power = *left_power;
        match left_power.cmp(&right_power) {
            std::cmp::Ordering::Less => left = left * &base.pow(right_power - left_power),
            std::cmp::Ordering::Equal => {}
            std::cmp::Ordering::Greater => right = right * &base.pow(left_power - right_power),
        }
        bases.push((base, left_power.max(right_power), left_power == right_power));
    }
    for (base, power) in &b.denominators {
        if a.denominators
            .iter()
            .all(|(candidate, _)| candidate != base)
        {
            left = left * &base.pow(*power);
            bases.push((base, *power, false));
        }
    }

    // Clear the scalar denominator separately. Nonzero scalars are units in
    // Q[x_1, ..., x_n] and cannot affect a nonconstant prime's valuation.
    //
    // Both operands are nonzero and certified: each scalar pair is coprime,
    // each denominator scalar is positive, and every polynomial part and base
    // is primitive. Write d_a = g u and d_b = g v with gcd(u, v) = 1. Then
    // gcd(n_a v, n_b u) = gcd(n_a, n_b): a prime dividing u divides neither
    // n_a (coprime to d_a) nor v, so it divides neither n_a v nor
    // gcd(n_a, n_b), although it may divide n_b; symmetrically for v.
    let mut left_scalar = a.numer_coeff.clone();
    let mut right_scalar = b.numer_coeff.clone();
    let mut scalar_denominator = a.denom_coeff.clone();
    let lifted_gcd = (a.denom_coeff != b.denom_coeff).then(|| {
        let gcd = Z.gcd(&a.denom_coeff, &b.denom_coeff);
        let left_lift = &b.denom_coeff / &gcd;
        left_scalar *= &left_lift;
        right_scalar *= &a.denom_coeff / &gcd;
        scalar_denominator *= left_lift;
        gcd
    });
    let denominator_gcd = lifted_gcd.as_ref().unwrap_or(&a.denom_coeff);
    let common_scalar = Z.gcd(&a.numer_coeff, &b.numer_coeff);
    debug_assert_eq!(common_scalar, Z.gcd(&left_scalar, &right_scalar));
    let mut numerator = left.mul_coeff(left_scalar / &common_scalar)
        + right.mul_coeff(right_scalar / &common_scalar);

    // With unequal powers, only the summand with the lower pole acquires
    // this base in the lift. Distinct bases are nonassociate primes, so the
    // other summand stays nonzero modulo it. Removing any other base from
    // the sum cannot change this valuation.
    let mut denominator = Vec::with_capacity(bases.len());
    if !numerator.is_zero() {
        let mut scratch = Vec::new();
        for (base, mut power, can_cancel) in bases {
            if can_cancel {
                // Each exact quotient is filtered again before the next
                // division by the same base.
                while power > 0 {
                    if divisibility::certainly_not_divisible(&numerator, base, &mut scratch) {
                        break;
                    }
                    let Some(quotient) = numerator.try_div(base) else {
                        break;
                    };
                    numerator = quotient;
                    power -= 1;
                }
            }
            if power > 0 {
                denominator.push((base.clone(), power));
            }
        }
    }

    let mut result = Rational::from_num_den(numerator, Vec::new(), &Z, false);
    if !result.is_zero() {
        // The signed content kappa of the reduced sum shares no prime with u
        // or v: modulo such a prime only one lifted primitive summand
        // survives, and exact division by primitive bases preserves content.
        // The common scalar is coprime to D = g u v, so the full scalar gcd
        // gcd(kappa c, D) equals gcd(kappa, g).
        #[cfg(debug_assertions)]
        let legacy = {
            let numer = &result.numer_coeff * &common_scalar;
            let gcd = Z.gcd(&numer, &scalar_denominator);
            (&numer / &gcd, &scalar_denominator / &gcd)
        };
        let kappa = &result.numer_coeff;
        if !(matches!(kappa, Integer::Single(1 | -1)) || denominator_gcd.is_one()) {
            let gcd = Z.gcd(kappa, denominator_gcd);
            if !gcd.is_one() {
                result.numer_coeff /= &gcd;
                scalar_denominator /= &gcd;
            }
        }
        result.numer_coeff *= common_scalar;
        #[cfg(debug_assertions)]
        assert_eq!(
            (&result.numer_coeff, &scalar_denominator),
            (&legacy.0, &legacy.1)
        );
        result.denom_coeff = scalar_denominator;
        result.denominators = denominator;
    }
    result
}

#[cfg(test)]
mod reference_tests;

#[cfg(test)]
mod tests {
    use super::*;

    fn field(names: &[&str]) -> (CoefficientField, Arc<Vec<PolyVariable>>) {
        let variables: Arc<Vec<_>> = Arc::new(
            names
                .iter()
                .map(|name| {
                    PolyVariable::Symbol(
                        Atom::parse(name, "coefficient_test", Default::default())
                            .unwrap()
                            .get_symbol()
                            .unwrap(),
                    )
                })
                .collect(),
        );
        (CoefficientField::new(variables.clone()), variables)
    }

    fn parse(text: &str, variables: &Arc<Vec<PolyVariable>>) -> Coefficient {
        let value: RationalPolynomial<IntegerRing, u16> =
            Atom::parse(text, "coefficient_test", Default::default())
                .unwrap()
                .try_to_rational_polynomial(&Q, &Z, Some(variables.clone()))
                .unwrap();
        Coefficient::from_num_den(value.numerator, value.denominator)
    }

    fn assert_sum(
        field: &CoefficientField,
        a: &Coefficient,
        b: &Coefficient,
        expected: &Coefficient,
    ) -> Coefficient {
        let sum = field.add(a, b);
        assert_eq!(sum.value, &a.value + &b.value);
        let difference = &sum.value - &expected.value;
        assert!(difference.is_zero(), "{:?}", difference);
        sum
    }

    #[test]
    fn unequal_equal_and_absent_powers_with_rational_content() {
        let (field, variables) = field(&["coefficient_test::x", "coefficient_test::unused"]);
        let f = |text| parse(text, &variables);
        let a = f("-5/(6*(x+1)^3*(x^2+1))");
        let b = f("7/(10*(x+1)*(x^2+1))");
        assert!(a.shares_prime_bases_with(&b));
        let sum = assert_sum(&field, &a, &b, &f("(21*(x+1)^2-25)/(30*(x+1)^3*(x^2+1))"));
        assert!(sum.reduced_prime_bases);

        let a = f("1/(2*(x+1)^2)");
        let b = f("(2*x^2+4*x+1)/(2*(x+1)^2)");
        assert_eq!(
            assert_sum(&field, &a, &b, &field.one()).value,
            field.one().value
        );
        assert!(assert_sum(&field, &a, &f("-1/(2*(x+1)^2)"), &field.zero()).is_zero());
        assert_sum(&field, &a, &f("1/3"), &f("(3+2*(x+1)^2)/(6*(x+1)^2)"));
        assert_sum(&field, &f("2/3"), &f("-5/3"), &f("-1"));
    }

    #[test]
    fn multivariate_primes_and_products_keep_reduced_bases() {
        let (field, variables) = field(&["coefficient_test::x", "coefficient_test::y"]);
        let f = |text| parse(text, &variables);
        let a = f("(x+y-1)/(3*(x+y+1)^2*(2*x-y+1))");
        let b = f("9*(2*x-y+1)/(5*(x+y-1)*(x+y+1))");
        let product = field.mul(&a, &b);
        assert!(product.reduced_prime_bases);
        assert_eq!(product.value, f("3/(5*(x+y+1)^3)").value);
        let c = f("-2/(5*(x+y+1))");
        assert_sum(&field, &product, &c, &f("(3-2*(x+y+1)^2)/(5*(x+y+1)^3)"));

        let nonlinear = f("1/(x*y+1)");
        assert!(!nonlinear.reduced_prime_bases);
        assert_sum(
            &field,
            &nonlinear,
            &c,
            &f("(5*(x+y+1)-2*(x*y+1))/(5*(x*y+1)*(x+y+1))"),
        );
    }

    #[test]
    fn overlapping_composite_bases_use_normal_division() {
        let (field, variables) = field(&["coefficient_test::x"]);
        let polynomial = |text| {
            Atom::parse(text, "coefficient_test", Default::default())
                .unwrap()
                .try_to_rational_polynomial::<_, _, u16>(&Q, &Z, Some(variables.clone()))
                .unwrap()
                .numerator
        };
        let raw = |denominator| Coefficient {
            value: Rational::from_num_den(
                polynomial("1"),
                vec![(polynomial(denominator), 1)],
                &Z,
                false,
            ),
            reduced_prime_bases: false,
        };
        let a = raw("(x+1)*(x+2)");
        let b = raw("(x+1)*(x+2)*(x+3)");
        let sum = assert_sum(
            &field,
            &a,
            &b,
            &parse("(x+4)/((x+1)*(x+2)*(x+3))", &variables),
        );
        // The first stored base has absent power on the right, but it
        // divides the lifted numerator because it also divides the right base.
        assert_eq!(sum.value.denominators, b.value.denominators);
        assert!(!sum.reduced_prime_bases);
        let certified = parse("1/((x+1)*(x+2))", &variables);
        assert_sum(
            &field,
            &certified,
            &b,
            &parse("(x+4)/((x+1)*(x+2)*(x+3))", &variables),
        );
    }

    #[test]
    fn differing_variable_orders_use_normal_unification() {
        let (first, variables) = field(&["coefficient_test::x", "coefficient_test::y"]);
        let (_, opposite) = field(&["coefficient_test::y", "coefficient_test::x"]);
        let a = parse("1/(x+y+1)", &variables);
        let b = parse("x/3", &opposite);
        assert!(a.reduced_prime_bases && b.reduced_prime_bases);
        assert!(!a.shares_prime_bases_with(&b));
        let sum = assert_sum(
            &first,
            &a,
            &b,
            &parse("(3+x*(x+y+1))/(3*(x+y+1))", &variables),
        );
        assert!(!sum.reduced_prime_bases);
        assert!(!first.mul(&a, &b).reduced_prime_bases);
    }

    fn one_map(value: &Coefficient) -> bool {
        let map = value.value.numerator.variables();
        value.value.denominators.iter().all(|(base, _)| base.variables() == map)
    }

    /// Symbolica leaves the right operand's denominator bases in their old
    /// map. The first product below then held bases in two maps, and the
    /// second recursed until the stack overflowed.
    #[test]
    fn operands_in_differing_variable_maps_give_results_in_one_map() {
        let (first, variables) = field(&["coefficient_test::x", "coefficient_test::y"]);
        let (_, opposite) = field(&["coefficient_test::y", "coefficient_test::x"]);
        let (_, partial) = field(&["coefficient_test::y"]);
        let a = parse("1/(x+2*y+1)", &variables);
        let b = parse("(x-y)/(2*x+y+3)", &opposite);
        let product = first.mul(&a, &b);
        assert!(one_map(&product));
        assert!(!product.reduced_prime_bases);
        let c = parse("(x+1)/(3*y+1)", &opposite);
        let twice = first.mul(&product, &c);
        assert!(one_map(&twice));
        let d = parse("y/(y^2+5)", &partial);
        let thrice = first.mul(&twice, &d);
        assert!(one_map(&thrice));
        let sum = first.add(&thrice, &parse("1/(2*x+y+3)", &opposite));
        assert!(one_map(&sum));
        assert!(!sum.reduced_prime_bases);
        let expected = parse(
            "(x-y)*(x+1)*y/((x+2*y+1)*(2*x+y+3)*(3*y+1)*(y^2+5))+1/(2*x+y+3)",
            &variables,
        );
        let difference = &sum.value - &expected.value;
        assert!(difference.is_zero(), "{:?}", difference);
        // Equal maps take the unchanged path.
        let same = first.mul(&a, &parse("1/(x+2*y+1)", &variables));
        assert!(one_map(&same) && same.reduced_prime_bases);
    }
}
