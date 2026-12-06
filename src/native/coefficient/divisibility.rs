//! A one-sided divisibility filter for exact base cancellation.
//!
//! Reduction modulo `2^64` is a ring homomorphism `Z[x] -> (Z/2^64)[x]`. If
//! an integer polynomial `base` divides `numerator`, say `numerator = base * q`,
//! then the images satisfy the same identity. When the image of `base` has a
//! unit (odd) leading coefficient it can be made monic, and the remainder of
//! division by a monic polynomial is unique over any commutative ring. A
//! nonzero modular remainder therefore certifies that `base` does not divide
//! `numerator` over the integers. A zero remainder proves nothing: the caller
//! must still perform the exact division, which also supplies the quotient.
//!
//! The filter reads one machine word per coefficient. It never decides that a
//! division succeeds, and every case it cannot settle cheaply is deferred.

use super::Polynomial;
use symbolica::domains::integer::Integer;

/// Largest numerator degree whose dense image the filter builds. The scratch
/// vector holds `deg base + deg numerator + 1 <= 8,193` words (65,544 bytes)
/// and is grown with an exact reservation, so its capacity never exceeds that.
const MAX_DEGREE: usize = 4096;
/// Largest number of word multiply-adds of the synthetic division, about
/// `(deg numerator - deg base + 1) * deg base`.
const MAX_WORK: usize = 1 << 16;

/// The residue of `value` modulo `2^64`, in two's complement. Returns `None`
/// when the backend does not expose it in constant time.
pub(super) fn low_u64(value: &Integer) -> Option<u64> {
    match value {
        Integer::Single(value) => Some(*value as u64),
        Integer::Double(value) => Some(value.get() as u64),
        // GMP's wrapping conversion returns the signed residue, unlike a read
        // of the low magnitude limb, and handles 32-bit limbs.
        #[cfg(feature = "native")]
        Integer::Large(value) => Some(value.as_raw().to_u64_wrapping()),
        #[cfg(not(feature = "native"))]
        Integer::Large(_) => None,
    }
}

/// The single coordinate with a nonzero exponent in `polynomial`. `Ok(None)`
/// means a constant; `Err(())` means more than one active coordinate.
fn active_coordinate(polynomial: &Polynomial) -> Result<Option<usize>, ()> {
    let mut active = None;
    for exponents in polynomial.exponents_iter() {
        for (index, &exponent) in exponents.iter().enumerate() {
            if exponent != 0 && *active.get_or_insert(index) != index {
                return Err(());
            }
        }
    }
    Ok(active)
}

/// Returns `true` only if `base` certainly does not divide `numerator` in the
/// integer polynomial ring. `false` means the exact division must decide.
pub(super) fn certainly_not_divisible(
    numerator: &Polynomial,
    base: &Polynomial,
    scratch: &mut Vec<u64>,
) -> bool {
    // Every nonzero base divides zero.
    if numerator.is_zero() || base.is_constant() {
        return false;
    }
    if numerator.nvars() != base.nvars() || numerator.variables() != base.variables() {
        return false;
    }
    let Ok(Some(coordinate)) = active_coordinate(base) else {
        return false;
    };
    match active_coordinate(numerator) {
        Ok(None) => {}
        Ok(Some(active)) if active == coordinate => {}
        _ => return false,
    }
    // Terms are sorted by ascending exponents. With one active coordinate the
    // last term has the integer degree in that coordinate.
    let degree = |polynomial: &Polynomial| {
        polynomial
            .exponents_iter()
            .last()
            .map_or(0, |exponents| exponents[coordinate] as usize)
    };
    let base_degree = degree(base);
    let numerator_degree = degree(numerator);
    // A nonzero integer multiple of a nonconstant base has at least its degree.
    // Only the true integer degrees justify this; modular images may lose terms.
    if numerator_degree < base_degree {
        return true;
    }
    if numerator_degree > MAX_DEGREE {
        return false;
    }
    let Some(leading) = base.coefficients.last().and_then(low_u64) else {
        return false;
    };
    if leading & 1 == 0 {
        return false;
    }
    // Newton's iteration doubles the number of correct low bits of the inverse
    // of an odd number each step, starting from one correct bit.
    let mut inverse = leading;
    for _ in 0..6 {
        inverse = inverse.wrapping_mul(2u64.wrapping_sub(leading.wrapping_mul(inverse)));
    }
    debug_assert_eq!(leading.wrapping_mul(inverse), 1);

    if base_degree == 1 {
        // Division by `a x + b` leaves the value at the root `-b / a`. Sparse
        // terms and an absent constant are handled by the explicit exponents.
        let constant = match base.exponents_iter().next() {
            Some(exponents) if exponents[coordinate] == 0 => match low_u64(&base.coefficients[0]) {
                Some(constant) => constant,
                None => return false,
            },
            _ => 0,
        };
        let root = constant.wrapping_neg().wrapping_mul(inverse);
        let mut value = 0u64;
        let mut power = 1u64;
        let mut current = 0usize;
        for (coefficient, exponents) in numerator
            .coefficients
            .iter()
            .zip(numerator.exponents_iter())
        {
            let Some(coefficient) = low_u64(coefficient) else {
                return false;
            };
            let exponent = exponents[coordinate] as usize;
            while current < exponent {
                power = power.wrapping_mul(root);
                current += 1;
            }
            value = value.wrapping_add(coefficient.wrapping_mul(power));
        }
        return value != 0;
    }

    if (numerator_degree - base_degree + 1).saturating_mul(base_degree) > MAX_WORK {
        return false;
    }
    // Synthetic division by the monic image `base / leading`. The low part of
    // the scratch holds the monic divisor's lower coefficients.
    let needed = base_degree + numerator_degree + 1;
    scratch.clear();
    if scratch.capacity() < needed {
        scratch.reserve_exact(needed);
    }
    scratch.resize(needed, 0);
    let (divisor, remainder) = scratch.split_at_mut(base_degree);
    for (coefficient, exponents) in base.coefficients.iter().zip(base.exponents_iter()) {
        let exponent = exponents[coordinate] as usize;
        if exponent < base_degree {
            let Some(coefficient) = low_u64(coefficient) else {
                return false;
            };
            divisor[exponent] = coefficient.wrapping_mul(inverse);
        }
    }
    for (coefficient, exponents) in numerator
        .coefficients
        .iter()
        .zip(numerator.exponents_iter())
    {
        let Some(coefficient) = low_u64(coefficient) else {
            return false;
        };
        remainder[exponents[coordinate] as usize] = coefficient;
    }
    for top in (base_degree..=numerator_degree).rev() {
        let quotient = remainder[top];
        if quotient == 0 {
            continue;
        }
        let offset = top - base_degree;
        for (index, &term) in divisor.iter().enumerate() {
            remainder[offset + index] =
                remainder[offset + index].wrapping_sub(quotient.wrapping_mul(term));
        }
        remainder[top] = 0;
    }
    remainder[..base_degree].iter().any(|&word| word != 0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;
    use symbolica::poly::PolyVariable;
    use symbolica::prelude::*;

    fn variables(names: &[&str]) -> Arc<Vec<PolyVariable>> {
        Arc::new(
            names
                .iter()
                .map(|name| {
                    PolyVariable::Symbol(
                        Atom::parse(name, "divisibility_test", Default::default())
                            .unwrap()
                            .get_symbol()
                            .unwrap(),
                    )
                })
                .collect(),
        )
    }

    fn univariate() -> Arc<Vec<PolyVariable>> {
        variables(&["divisibility_test::x"])
    }

    fn parse(text: &str, variables: &Arc<Vec<PolyVariable>>) -> Polynomial {
        Atom::parse(text, "divisibility_test", Default::default())
            .unwrap()
            .to_polynomial(&Z, Some(variables.clone()))
    }

    /// A dense univariate polynomial with the given coefficients, constant first.
    fn dense(coefficients: &[Integer], variables: &Arc<Vec<PolyVariable>>) -> Polynomial {
        let mut polynomial = Polynomial::new(&Z, None, variables.clone());
        for (exponent, coefficient) in coefficients.iter().enumerate() {
            if !coefficient.is_zero() {
                let mut exponents = vec![0u16; variables.len()];
                exponents[0] = exponent as u16;
                polynomial.append_monomial(coefficient.clone(), &exponents);
            }
        }
        polynomial
    }

    fn power_of_two(bits: u32) -> Integer {
        Integer::from(2i64).pow(bits as u64)
    }

    fn signed_values() -> Vec<Integer> {
        let two64 = power_of_two(64);
        let two128 = power_of_two(128);
        let mut values = vec![
            Integer::zero(),
            Integer::one(),
            Integer::from(-1),
            Integer::from(i64::MIN),
            Integer::from(i64::MAX),
            Integer::from(i64::MIN) - Integer::one(),
            Integer::from(i64::MAX) + Integer::one(),
            Integer::from(i128::MIN),
            Integer::from(i128::MIN + 1),
            Integer::from(i128::MAX),
        ];
        for big in [&two64, &two128] {
            for delta in [-5i64, -1, 0, 1, 5] {
                let value = big + &Integer::from(delta);
                values.push(-value.clone());
                values.push(value);
            }
        }
        // Large negative residues whose low word is zero and nonzero.
        values.push(-(&two128 * &Integer::from(3)));
        values.push(-(&(&two128 * &Integer::from(3)) + &Integer::from(7)));
        values.push(-(&power_of_two(200) + &two64));
        values.push(&power_of_two(300) - &Integer::from(12345));
        values
    }

    /// Reference residue computed with exact integer arithmetic.
    fn reference_residue(value: &Integer) -> u64 {
        let modulus = power_of_two(64);
        let mut residue = value % &modulus;
        if residue.is_negative() {
            residue = &residue + &modulus;
        }
        let high = &residue / &power_of_two(32);
        let low = &residue - &(&high * &power_of_two(32));
        let word = |value: &Integer| match value {
            Integer::Single(value) => *value as u64,
            _ => unreachable!("a 32-bit word"),
        };
        (word(&high) << 32) | word(&low)
    }

    #[test]
    fn residues_are_signed_two_complement_words() {
        for value in signed_values() {
            match low_u64(&value) {
                Some(word) => assert_eq!(word, reference_residue(&value), "{value}"),
                None => {
                    assert!(matches!(value, Integer::Large(_)), "{value}");
                    assert!(cfg!(not(feature = "native")));
                }
            }
        }
        assert_eq!(low_u64(&Integer::from(i64::MIN)), Some(1 << 63));
        assert_eq!(low_u64(&Integer::from(-1)), Some(u64::MAX));
    }

    /// Check the filter against Symbolica's exact division and return its verdict.
    fn sound(numerator: &Polynomial, base: &Polynomial) -> bool {
        let mut scratch = Vec::new();
        let rejected = certainly_not_divisible(numerator, base, &mut scratch);
        if rejected {
            assert!(
                numerator.try_div(base).is_none(),
                "rejected an exact multiple {numerator} / {base}"
            );
        }
        rejected
    }

    fn odd_leading_bases(variables: &Arc<Vec<PolyVariable>>) -> Vec<Polynomial> {
        [
            "x-1",
            "x+1",
            "x",
            "x-2",
            "3*x+2",
            "-x+4",
            "x^2+x+1",
            "3*x^2-x+5",
            "x^2+1",
            "5*x^3-2*x+6",
            "x^3+2",
            "-7*x^4+x^2-3",
            "x^5-x",
            "9*x^2-4",
        ]
        .iter()
        .map(|text| parse(text, variables))
        .collect()
    }

    fn quotients(variables: &Arc<Vec<PolyVariable>>) -> Vec<Polynomial> {
        let two64 = power_of_two(64);
        let two128 = power_of_two(128);
        let mut quotients = [
            "1",
            "-1",
            "x^7-3",
            "-4*x^9+x^2-x",
            "x^40+x^17-11",
            "2^63",
            "-2^63*x+5",
            "x^3*(2^64+1)-x",
            "-(2^128)*x^2+2^128",
            "x^100-1",
        ]
        .iter()
        .map(|text| parse(text, variables))
        .collect::<Vec<_>>();
        let mut values = signed_values();
        values.retain(|value| !value.is_zero());
        quotients.push(dense(&values[..8], variables));
        quotients.push(dense(&values[8..], variables));
        quotients.push(dense(
            &[two64.clone(), Integer::zero(), -two128.clone()],
            variables,
        ));
        quotients
    }

    #[test]
    fn exact_signed_and_sparse_multiples_are_never_rejected() {
        let x = univariate();
        let mut checked = 0;
        for base in odd_leading_bases(&x) {
            for quotient in quotients(&x) {
                let product = &base * &quotient;
                assert!(!sound(&product, &base), "{product} / {base}");
                assert_eq!(product.try_div(&base), Some(quotient.clone()));
                checked += 1;
            }
        }
        assert!(checked > 150);
    }

    #[test]
    fn small_nonmultiples_are_rejected() {
        let x = univariate();
        for base in odd_leading_bases(&x) {
            for quotient in quotients(&x) {
                let product = &base * &quotient;
                // Adding one changes the remainder by a unit modulo 2^64.
                let nonmultiple = &product + &parse("1", &x);
                if nonmultiple
                    .coefficients
                    .iter()
                    .all(|c| !matches!(c, Integer::Large(_)))
                    || cfg!(feature = "native")
                {
                    assert!(sound(&nonmultiple, &base), "{nonmultiple} / {base}");
                } else {
                    sound(&nonmultiple, &base);
                }
            }
        }
        // Profile shapes that Symbolica's own prechecks cannot reject.
        for (numerator, base) in [
            ("x^20+3*x^7-x+5", "x-1"),
            ("x^60-x^3+2", "x+1"),
            ("2*x^150+x^75+x", "x^2+x+1"),
            ("x^5", "x-1"),
        ] {
            assert!(sound(&parse(numerator, &x), &parse(base, &x)));
        }
    }

    #[test]
    fn repeated_powers_retest_each_exact_quotient() {
        let x = univariate();
        for base in odd_leading_bases(&x) {
            let tail = parse("x^4+7*x-2^70", &x);
            let mut numerator = &base.pow(3) * &tail;
            for _ in 0..3 {
                assert!(!sound(&numerator, &base));
                numerator = numerator.try_div(&base).expect("exact power");
            }
            assert_eq!(numerator, tail);
            sound(&numerator, &base);
        }
        // The tail is not divisible by x-1 (its value 8 - 2^70 at one is 8
        // modulo 2^64), so the filter rejects after the third division. The
        // coefficient 2^70 is a double-word integer on both backends.
        let base = parse("x-1", &x);
        let tail = parse("x^4+7*x-2^70", &x);
        assert!(matches!(tail.coefficients[0], Integer::Double(_)));
        assert!(sound(&tail, &base));
    }

    #[test]
    fn zero_constant_and_even_leading_cases_defer() {
        let x = univariate();
        let mut scratch = Vec::new();
        let zero = Polynomial::new(&Z, None, x.clone());
        for base in odd_leading_bases(&x) {
            assert!(!certainly_not_divisible(&zero, &base, &mut scratch));
        }
        // Zero and constant bases are left to Symbolica.
        let numerator = parse("x^2+3", &x);
        assert!(!certainly_not_divisible(&numerator, &zero, &mut scratch));
        assert!(!certainly_not_divisible(
            &numerator,
            &parse("3", &x),
            &mut scratch
        ));
        assert!(!certainly_not_divisible(
            &numerator,
            &parse("-1", &x),
            &mut scratch
        ));
        // Even leading coefficients bypass the filter, including the review's
        // trimmed-residue witness N = (2x+1) * 2^63.
        for (numerator, base) in [
            ("(2*x+1)*2^63", "2*x+1"),
            ("(4*x^2+2*x+1)*(x+3)", "4*x^2+2*x+1"),
            ("(2*x^2+x+2)*(x-5)", "2*x^2+x+2"),
            ("x^3+1", "2*x+1"),
            ("x^3", "2*x^2+x+2"),
        ] {
            let numerator = parse(numerator, &x);
            let base = parse(base, &x);
            assert!(!certainly_not_divisible(&numerator, &base, &mut scratch));
        }
        // A nonzero constant numerator has smaller integer degree.
        assert!(sound(&parse("5", &x), &parse("x-1", &x)));
        assert!(sound(&parse("2^64", &x), &parse("2*x+1", &x)));
        // Lower integer degree rejects even when every residue vanishes.
        assert!(sound(&parse("2^64*x", &x), &parse("x^2+1", &x)));
    }

    #[test]
    fn modular_collisions_are_inconclusive() {
        let x = univariate();
        let base = parse("x-1", &x);
        for numerator in ["x-1+2^64", "2^64*x^3", "x^2-1+2^64*x", "2^64*(x^5+3)"] {
            let numerator = parse(numerator, &x);
            assert!(!sound(&numerator, &base), "{numerator}");
            assert!(numerator.try_div(&base).is_none());
        }
        let base = parse("3*x^2-x+5", &x);
        let numerator = &(&base * &parse("x^3-2", &x)) + &parse("2^64*x", &x);
        assert!(!sound(&numerator, &base));
        assert!(numerator.try_div(&base).is_none());
    }

    #[test]
    fn sparse_high_degrees_respect_the_work_bound() {
        let x = univariate();
        // Linear bases evaluate gaps directly up to the degree cutoff.
        assert!(sound(&parse("x^4000+1", &x), &parse("x+1", &x)));
        assert!(!sound(&parse("x^4001+1", &x), &parse("x+1", &x)));
        assert!(sound(&parse("x^4096+x", &x), &parse("x-1", &x)));
        // Beyond the degree cutoff nothing is allocated or decided.
        for numerator in ["x^4097+1", "x^65535+3", "x^65535"] {
            let numerator = parse(numerator, &x);
            for base in ["x+1", "x^2+x+1", "x-1"] {
                let mut fresh = Vec::new();
                let base = parse(base, &x);
                assert!(!certainly_not_divisible(&numerator, &base, &mut fresh));
                assert_eq!(fresh.capacity(), 0);
            }
        }
        // The scratch capacity never exceeds the largest dense image, 8,193
        // words, even when it grows across successive bases.
        let mut scratch = Vec::new();
        let numerator = parse("x^4096+3", &x);
        for base in ["x^4095+2", "x^4096+2"] {
            certainly_not_divisible(&numerator, &parse(base, &x), &mut scratch);
            assert!(
                scratch.capacity() <= 4096 + 4096 + 1,
                "{}",
                scratch.capacity()
            );
        }
        assert_eq!(scratch.len(), 8_193);
        // Higher-degree bases stop at the multiply-add bound.
        let base = parse("x^40+x+1", &x);
        let numerator = parse("x^3000+5", &x);
        assert!(!certainly_not_divisible(&numerator, &base, &mut scratch));
        let base = parse("x^3+x+1", &x);
        assert!(sound(&parse("x^3000+5", &x), &base));
        // The base degree exceeds the numerator degree: no division at all.
        assert!(sound(&parse("x^3+1", &x), &parse("x^65535+1", &x)));
    }

    #[test]
    fn variable_maps_and_multivariate_inputs_defer() {
        let xy = variables(&["divisibility_test::x", "divisibility_test::y"]);
        let yx = variables(&["divisibility_test::y", "divisibility_test::x"]);
        let mut scratch = Vec::new();
        // Opposite variable orders are not compared.
        let numerator = parse("x^2+1", &xy);
        let base = parse("x-1", &yx);
        assert!(!certainly_not_divisible(&numerator, &base, &mut scratch));
        // Different active coordinates or several active coordinates defer.
        assert!(!certainly_not_divisible(
            &parse("x*y+1", &xy),
            &parse("x-1", &xy),
            &mut scratch
        ));
        assert!(!certainly_not_divisible(
            &parse("x^2+1", &xy),
            &parse("x+y", &xy),
            &mut scratch
        ));
        assert!(!certainly_not_divisible(
            &parse("y^2+1", &xy),
            &parse("x-1", &xy),
            &mut scratch
        ));
        // An unused coordinate is harmless.
        let base = parse("x-1", &xy);
        assert!(!sound(&parse("x^2-1", &xy), &base));
        assert!(sound(&parse("x^2+1", &xy), &base));
        let base = parse("y^2+y+1", &xy);
        assert!(sound(&parse("y^5+2", &xy), &base));
        assert!(!sound(&(&base * &parse("y^3-7", &xy)), &base));
    }

    #[test]
    fn pseudo_random_multiples_and_nonmultiples() {
        let x = univariate();
        let mut state = 0x9e37_79b9_7f4a_7c15u64;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        let random_poly =
            |degree: usize, big: bool, odd_leading: bool, next: &mut dyn FnMut() -> u64| {
                let mut coefficients = Vec::with_capacity(degree + 1);
                for index in 0..=degree {
                    let mut value = Integer::from((next() >> 1) as i64 - (1 << 61));
                    if big {
                        value =
                            &(&value * &power_of_two(130)) + &Integer::from((next() >> 3) as i64);
                    }
                    if next() % 4 == 0 && index != degree {
                        value = Integer::zero();
                    }
                    if index == degree
                        && (value.is_zero() || (odd_leading && reference_residue(&value) & 1 == 0))
                    {
                        value += Integer::one();
                    }
                    coefficients.push(value);
                }
                dense(&coefficients, &x)
            };
        let mut rejected = 0;
        for trial in 0..600 {
            let base_degree = 1 + trial % 4;
            let base = random_poly(base_degree, trial % 3 == 0, true, &mut next);
            let quotient = random_poly(trial % 23, trial % 2 == 0, false, &mut next);
            let product = &base * &quotient;
            assert!(!sound(&product, &base));
            let perturbed = &product + &dense(&[Integer::from(1 + (trial as i64 % 5))], &x);
            if sound(&perturbed, &base) {
                rejected += 1;
            }
        }
        assert!(rejected > 0);
        if cfg!(feature = "native") {
            assert!(rejected > 500, "{rejected}");
        }
    }
}
