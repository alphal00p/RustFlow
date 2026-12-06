//! Differential tests of `add_reduced` against the frozen arithmetic of
//! RustFlow 29fb170, which used the lifted scalar numerators for the common
//! scalar and the full final gcd `gcd(kappa c, D)`. Every field of the
//! factorized result must agree, including the order of denominator factors.

use super::*;

/// RustFlow 29fb170 `add_reduced`, unchanged except for its name.
fn reference_add_reduced(a: &Rational, b: &Rational) -> Rational {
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

    let mut left_scalar = a.numer_coeff.clone();
    let mut right_scalar = b.numer_coeff.clone();
    let mut scalar_denominator = a.denom_coeff.clone();
    if a.denom_coeff != b.denom_coeff {
        let gcd = Z.gcd(&a.denom_coeff, &b.denom_coeff);
        let left_lift = &b.denom_coeff / &gcd;
        left_scalar *= &left_lift;
        right_scalar *= &a.denom_coeff / &gcd;
        scalar_denominator *= left_lift;
    }
    let common_scalar = Z.gcd(&left_scalar, &right_scalar);
    let mut numerator = left.mul_coeff(left_scalar / &common_scalar)
        + right.mul_coeff(right_scalar / &common_scalar);

    let mut denominator = Vec::with_capacity(bases.len());
    if !numerator.is_zero() {
        for (base, mut power, can_cancel) in bases {
            if can_cancel {
                while power > 0 {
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
        result.numer_coeff *= common_scalar;
        let gcd = Z.gcd(&result.numer_coeff, &scalar_denominator);
        if !gcd.is_one() {
            result.numer_coeff /= &gcd;
            scalar_denominator /= &gcd;
        }
        result.denom_coeff = scalar_denominator;
        result.denominators = denominator;
    }
    result
}

fn field(names: &[&str]) -> (CoefficientField, Arc<Vec<PolyVariable>>) {
    let variables: Arc<Vec<_>> = Arc::new(
        names
            .iter()
            .map(|name| {
                PolyVariable::Symbol(
                    Atom::parse(name, "reference_test", Default::default())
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
        Atom::parse(text, "reference_test", Default::default())
            .unwrap()
            .try_to_rational_polynomial(&Q, &Z, Some(variables.clone()))
            .unwrap();
    Coefficient::from_num_den(value.numerator, value.denominator)
}

#[derive(Default)]
struct Counts {
    compared: usize,
    zero: usize,
    lifted: usize,
    scalar_reduced: usize,
    cancelled: usize,
}

/// Compare the fast path with the frozen arithmetic when `add` would use it,
/// and return the field sum.
fn checked_sum(
    field: &CoefficientField,
    a: &Coefficient,
    b: &Coefficient,
    counts: &mut Counts,
) -> Coefficient {
    let sum = field.add(a, b);
    let eligible = !a.is_zero()
        && !b.is_zero()
        && a.shares_prime_bases_with(b)
        && !(a.value.denominators.is_empty() && b.value.denominators.is_empty());
    if eligible {
        let actual = add_reduced(&a.value, &b.value);
        let expected = reference_add_reduced(&a.value, &b.value);
        let context = || format!("({:?}) + ({:?})", a.value, b.value);
        assert_eq!(actual.numer_coeff, expected.numer_coeff, "{}", context());
        assert_eq!(actual.denom_coeff, expected.denom_coeff, "{}", context());
        assert_eq!(actual.numerator, expected.numerator, "{}", context());
        assert_eq!(actual.denominators, expected.denominators, "{}", context());
        assert_eq!(actual.is_zero(), expected.is_zero(), "{}", context());
        assert_eq!(actual, expected, "{}", context());
        assert_eq!(sum.value, expected, "{}", context());
        assert!((&sum.value - &(&a.value + &b.value)).is_zero());
        counts.compared += 1;
        if expected.is_zero() {
            counts.zero += 1;
        }
        if a.value.denom_coeff != b.value.denom_coeff {
            counts.lifted += 1;
        }
        // The final scalar gcd removed a factor of g = gcd(d_a, d_b).
        let gcd = Z.gcd(&a.value.denom_coeff, &b.value.denom_coeff);
        let lcm = &(&a.value.denom_coeff / &gcd) * &b.value.denom_coeff;
        if !expected.is_zero() && expected.denom_coeff != lcm {
            counts.scalar_reduced += 1;
        }
        let poles = |value: &Rational| {
            value
                .denominators
                .iter()
                .map(|(_, p)| *p as usize)
                .sum::<usize>()
        };
        if !expected.is_zero() && poles(&expected) < poles(&a.value).max(poles(&b.value)) {
            counts.cancelled += 1;
        }
    }
    sum
}

const UNIVARIATE: &[&str] = &[
    "1",
    "-1",
    "2/3",
    "-5/3",
    "6",
    "-35/4",
    "1/(x+1)",
    "-1/(x+1)",
    "x/(4*(x+1))",
    "(x+2)/(4*(x+1))",
    "1/(12*(x-1))",
    "5/(18*(x-1))",
    "-7/(18*(x-1)^2)",
    "(x-1)/(12*(x+1))",
    "6*x/(35*(x+1))",
    "10/(21*(x+1))",
    "(2*x+2)/(-4*(x-1))",
    "(3*x+3)/(6*(x+1)^2)",
    "1/(2*(x+1)^2)",
    "(2*x^2+4*x+1)/(2*(x+1)^2)",
    "-1/(2*(x+1)^2)",
    "x^2/(4*(x-1)^2)",
    "(2-4*x+x^2)/(4*(x-1)^2)",
    "x^2/(6*(x-1)^2)",
    "(1-2*x)/(6*(x-1)^2)",
    "-(x^2)/(6*(x-1)^2)",
    "-(2^200+7)*3/(5*(x-1))",
    "-(2^200+7)*11/(15*(x-1))",
    "(2^200+7)*(x+4)/(10*(x-1)^2)",
    "(x^2+x+1)/(9*(x-1)^3*(x+2))",
    "x/(27*(x-1)*(x+2)^2)",
    "-(x-1)/(8*(x+3))",
    "(x+3)/(8*(x-1))",
    "(2^70+1)*(x+5)/(3*(x-1)^2)",
    "-(2^70+1)/(6*(x-1))",
    "-(2^130)/(2^64*(x^2+x+1))",
    "(x+7)/(2^65*(x^2+x+1))",
    "-(x^3-1)/(2^66*(x^2+x+1)^2)",
    "1/(x^2+1)",
    "-x/(3*(x^2+1)^2*(x+1))",
];

const MULTIVARIATE: &[&str] = &[
    "1/(x+y+1)",
    "-3/(4*(x+y+1))",
    "(x-y)/(3*(x+y+1)^2*(2*x-y+1))",
    "9*(2*x-y+1)/(5*(x+y-1)*(x+y+1))",
    "(x+y+1)/(12*(2*x-y+1))",
    "-(2*x-y+1)/(18*(x+y+1)^2)",
    "y/(-6*(x+y-1))",
    "(2^90+3)/(10*(x+y-1)^2)",
];

fn exhaust(names: &[&str], pool: &[&str]) -> Counts {
    let (field, variables) = field(names);
    let values = pool
        .iter()
        .map(|text| parse(text, &variables))
        .collect::<Vec<_>>();
    let mut counts = Counts::default();
    // Every ordered pair, including each value with itself and its negation.
    for a in &values {
        let negated = field.mul(a, &parse("-1", &variables));
        checked_sum(&field, a, &negated, &mut counts);
        for b in &values {
            checked_sum(&field, a, b, &mut counts);
        }
    }
    // Field multiply/add chains: products and sums feed later sums.
    let mut generated = Vec::new();
    for (index, a) in values.iter().enumerate() {
        let b = &values[(index * 7 + 3) % values.len()];
        let c = &values[(index * 11 + 5) % values.len()];
        let product = field.mul(a, b);
        let sum = checked_sum(&field, &product, c, &mut counts);
        let twice = checked_sum(
            &field,
            &sum,
            &field.mul(&sum, &parse("-1/2", &variables)),
            &mut counts,
        );
        generated.push(product);
        generated.push(sum);
        generated.push(twice);
    }
    for a in &generated {
        for b in values.iter().step_by(3) {
            checked_sum(&field, a, b, &mut counts);
            checked_sum(&field, b, a, &mut counts);
        }
    }
    counts
}

#[test]
fn scalar_gcds_match_the_frozen_arithmetic_in_every_field() {
    for names in [
        &["reference_test::x"][..],
        &["reference_test::x", "reference_test::unused"][..],
    ] {
        // Unqualified symbols parse in the test namespace.
        let counts = exhaust(names, UNIVARIATE);
        eprintln!(
            "{names:?}: compared {} zero {} lifted {} scalar-reduced {} cancelled {}",
            counts.compared, counts.zero, counts.lifted, counts.scalar_reduced, counts.cancelled
        );
        assert!(counts.compared > 4_000, "{}", counts.compared);
        assert!(counts.zero >= 30);
        assert!(counts.lifted > 4_000);
        assert!(counts.scalar_reduced >= 100, "{}", counts.scalar_reduced);
        assert!(counts.cancelled >= 10, "{}", counts.cancelled);
    }
    let counts = exhaust(&["reference_test::x", "reference_test::y"], MULTIVARIATE);
    assert!(counts.compared > 60, "{}", counts.compared);
}

#[test]
fn nonprimitive_raw_polynomials_enter_normalized() {
    // Supply nonprimitive integer polynomials directly, bypassing the
    // rational-polynomial parser, which could normalize them first.
    let (field, variables) = field(&["reference_test::x"]);
    let polynomial = |text: &str| {
        Atom::parse(text, "reference_test", Default::default())
            .unwrap()
            .to_polynomial::<_, u16>(&Z, Some(variables.clone()))
    };
    let raw = Coefficient::from_num_den(polynomial("2*x+2"), polynomial("-4*x+4"));
    assert!(raw.reduced_prime_bases);
    assert_eq!(raw.value.numer_coeff, Integer::from(-1));
    assert_eq!(raw.value.denom_coeff, Integer::from(2));
    assert_eq!(raw.value.numerator, polynomial("x+1"));
    assert_eq!(raw.value.denominators, vec![(polynomial("x-1"), 1)]);
    let mut counts = Counts::default();
    for other in ["1/(x-1)", "3/(4*(x-1))", "-(x+1)/(6*(x-1))", "x/(x+1)", "5"] {
        let other = parse(other, &variables);
        for (a, b) in [(&raw, &other), (&other, &raw)] {
            let sum = checked_sum(&field, a, b, &mut counts);
            assert!((&sum.value - &(&a.value + &b.value)).is_zero());
        }
    }
    assert!(counts.compared >= 6, "{}", counts.compared);
}

#[test]
fn scalar_gcd_lemma_witnesses() {
    let (field, variables) = field(&["reference_test::x"]);
    let f = |text: &str| parse(text, &variables);
    let mut counts = Counts::default();
    // kappa = 2 shares a prime with g = 4 after one exact base cancellation.
    let sum = checked_sum(
        &field,
        &f("x/(4*(x+1))"),
        &f("(x+2)/(4*(x+1))"),
        &mut counts,
    );
    assert_eq!(sum.value, f("1/2").value);
    // Two exact cancellations, then kappa = 2 against g = 4.
    let sum = checked_sum(
        &field,
        &f("x^2/(4*(x-1)^2)"),
        &f("(2-4*x+x^2)/(4*(x-1)^2)"),
        &mut counts,
    );
    assert_eq!(sum.value, f("1/2").value);
    // Denominators 12 and 18: g = 6 with unequal valuations of 2 and 3.
    let sum = checked_sum(&field, &f("1/(12*(x-1))"), &f("5/(18*(x-1))"), &mut counts);
    assert_eq!(sum.value, f("13/(36*(x-1))").value);
    // Scalar numerators sharing a large prime power; the lifted and unlifted
    // common scalars agree.
    let sum = checked_sum(
        &field,
        &f("-(2^200+7)*3/(5*(x-1))"),
        &f("-(2^200+7)*11/(15*(x-1))"),
        &mut counts,
    );
    assert_eq!(sum.value, f("-(2^200+7)*20/(15*(x-1))").value);
    // Signed unit content: the sum is minus a primitive polynomial.
    let sum = checked_sum(
        &field,
        &f("-(x^2)/(6*(x-1)^2)"),
        &f("(1-2*x)/(6*(x-1)^2)"),
        &mut counts,
    );
    assert_eq!(sum.value, f("-(x^2+2*x-1)/(6*(x-1)^2)").value);
    assert_eq!(counts.compared, 5);
}
