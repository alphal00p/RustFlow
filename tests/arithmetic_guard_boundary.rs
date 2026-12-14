//! Large arithmetic guards with recursive boundaries.
//!
//! Boundary children solve to the accuracy targets, not to the extra
//! arithmetic digits. The consistency check of the boundary constraints must
//! therefore not tighten with `arithmetic_guard_digits`. These families have
//! exact boundary children and must give the same values with and without a
//! 200-digit guard; the consistency check itself is tested in `numeric`.
use symbolica::prelude::*;
use symbolica_amflow::*;

fn sunset(masses: [i64; 3]) -> IntegralFamily {
    let lines = [[1, 0], [0, 1], [1, 1]];
    IntegralFamily {
        name: "guard_sunset".into(),
        loops: vec!["l1".into(), "l2".into()],
        external: vec![],
        external_gram: vec![],
        propagators: lines
            .iter()
            .zip(masses)
            .map(|(l, m)| Propagator::quadratic(l, &[], Atom::num(m), &[]).unwrap())
            .collect(),
        physical_propagators: 3,
        epsilon: symbol!("guard_eps"),
        dimension: 4,
    }
}

/// AMFlow 2.0 sunrise example: s = 1/2, m^2 = 1 on one line, two numerators.
fn sunrise() -> IntegralFamily {
    let gram = vec![vec![Atom::num((1, 2))]];
    let propagators = [
        ([1, 0], [0], 1),
        ([0, 1], [0], 0),
        ([1, 1], [1], 0),
        ([1, 0], [-1], 0),
        ([0, 1], [-1], 0),
    ]
    .iter()
    .map(|(l, e, m)| Propagator::quadratic(l, e, Atom::num(*m), &gram).unwrap())
    .collect();
    IntegralFamily {
        name: "guard_sunrise".into(),
        loops: vec!["l1".into(), "l2".into()],
        external: vec!["p".into()],
        external_gram: gram,
        propagators,
        physical_propagators: 3,
        epsilon: symbol!("guard_sunrise_eps"),
        dimension: 4,
    }
}

fn evaluate(
    family: &IntegralFamily,
    target: &[i16],
    eps: Rational,
    mass_mode: MassMode,
    arithmetic_guard_digits: u32,
) -> Result<ComplexFloat> {
    let options = FlowOptions {
        mass_mode,
        arithmetic_guard_digits,
        ..Default::default()
    };
    let backend = RustRedBackend::default();
    let context = RunContext::default();
    let targets = [Integral(target.to_vec())];
    let point = KinematicPoint::default();
    let prepared = if family.external.is_empty() {
        PreparedFlow::new(family, &targets, &point, &backend, &options, &context)?
    } else {
        PreparedFlow::new_at_epsilon(family, &targets, &point, &backend, &options, &context, &eps)?
    };
    let provider = recursive::RecursiveBoundary::new(&backend, &options, &context);
    Ok(prepared
        .evaluate(&eps, &options, &provider, &context)?
        .remove(0))
}

fn check(name: &str, expected: &ComplexFloat, value: impl Fn(u32) -> Result<ComplexFloat>) {
    let p = Precision::decimal(60).unwrap();
    for guard in [0, 200] {
        let started = std::time::Instant::now();
        let value = value(guard).unwrap_or_else(|e| panic!("{name}, guard {guard}: {e}"));
        eprintln!(
            "{name}: guard {guard}: {:.2} s",
            started.elapsed().as_secs_f64()
        );
        assert!(
            p.close(&value, expected, 20),
            "{name}, guard {guard}: {value} != {expected}"
        );
    }
}

#[test]
fn single_mass_sunset_with_a_200_digit_arithmetic_guard() {
    let p = Precision::decimal(60).unwrap();
    let expected =
        vacuum::single_mass_sunset([1, 1, 1], &p.i(3), &Rational::from((19, 5)), p).unwrap();
    check("single-mass sunset", &expected, |guard| {
        evaluate(
            &sunset([3, 0, 0]),
            &[1, 1, 1],
            Rational::from((1, 10)),
            MassMode::Propagators(vec![0]),
            guard,
        )
    });
}

#[test]
fn two_mass_sunset_with_a_200_digit_arithmetic_guard() {
    // -Gamma(1/2) Gamma(3/4)^2 / [Gamma(3/2) / 4] at epsilon = 3/4.
    let p = Precision::decimal(60).unwrap();
    let gamma = |n, d| {
        p.gamma_real(&p.rational(&Rational::from((n, d))).re)
            .unwrap()
    };
    let expected = p.neg(&p.div(
        &p.mul(&gamma(1, 2), &p.powi(&gamma(3, 4), 2)),
        &p.scale(&gamma(3, 2), 1, 4),
    ));
    check("two-mass sunset", &expected, |guard| {
        evaluate(
            &sunset([1, 1, 0]),
            &[1, 1, 1],
            Rational::from((3, 4)),
            MassMode::Auto,
            guard,
        )
    });
}

#[test]
fn nonvacuum_sunrise_with_a_200_digit_arithmetic_guard() {
    let p = Precision::decimal(80).unwrap();
    let expected = p
        .parse(
            "5.0007982346841555790321435863400882030491840852200593889e7",
            "0",
        )
        .unwrap();
    check("sunrise", &expected, |guard| {
        evaluate(
            &sunrise(),
            &[1, 1, 1, 0, 0],
            Rational::from((1, 10000)),
            MassMode::Auto,
            guard,
        )
    });
}
