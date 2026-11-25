use super::*;
use crate::boundary::RegionBoundary;

// A physical constant solution y=(1,1) and an extra homogeneous solution
// y=(x^lambda,0). This is the exact nonlinear root of the archived D197
// four-loop child at its first nonzero regulator node.
fn fixture(sample: &Rational) -> Result<frobenius::FrobeniusBasis> {
    let p = Precision::decimal(50)?;
    let x = symbol!("sampled_infinity_tests::x");
    let e = Atom::num(sample.clone());
    let lambda = ((&e * &e * 4 - &e * 10 + 7) / ((&e - 2) * 4))
        .together()
        .cancel();
    let a = lambda / Atom::var(x);
    DifferentialSystem {
        variable: x,
        matrix: vec![vec![a.clone(), -a], vec![Atom::new(), Atom::new()]],
    }
    .frobenius(p, &Default::default(), 5)
}

#[test]
fn sampled_infinity_only_admits_exactly_absent_modes() -> Result<()> {
    let sample = Rational::from((1, 160000));
    let eps = symbol!("sampled_infinity_tests::eps");
    let mut basis = fixture(&sample)?;
    let p = basis.precision;
    // Same policy used for the physical endpoint and for custom providers.
    assert!(
        PreparedFlow::lift_sampled_exponents(&mut basis.clone(), &sample, eps, 4, false).is_err()
    );
    let unmatched = PreparedFlow::lift_sampled_exponents(&mut basis, &sample, eps, 4, true)?;
    assert_eq!(unmatched.len(), 1);
    let mut regions = vec![
        vec![RegionBoundary {
            exponent: Atom::new(),
            coefficients: vec![p.i(5)],
        }];
        2
    ];
    let mut constants = basis.match_regions(&regions)?;
    check_unmatched_infinity_constants(&basis, &constants, &unmatched)?;
    assert_eq!(constants[unmatched[0]], p.zero());
    let values = basis.evaluate(&p.scale(&p.i(1), 1, 4), &Default::default())?;
    for row in values {
        let value = row
            .iter()
            .zip(&constants)
            .fold(p.zero(), |s, (v, c)| p.add(&s, &p.mul(v, c)));
        assert!(p.close(&value, &p.i(5), 40));
    }
    constants[unmatched[0]] = p.parse("1e-70", "0")?;
    assert!(check_unmatched_infinity_constants(&basis, &constants, &unmatched).is_err());
    assert!(check_unmatched_infinity_constants(&basis, &constants[..1], &unmatched).is_err());
    regions[0][0].coefficients[0] = p.i(6);
    assert!(basis.match_regions(&regions).is_err());
    Ok(())
}

#[test]
fn sampled_infinity_refuses_ambiguous_or_resonant_unlifted_classes() -> Result<()> {
    let eps = symbol!("sampled_infinity_tests::eps");
    let sample = Rational::from((1, 160000));
    let mut basis = fixture(&sample)?;
    for column in &mut basis.columns {
        column.exponent = Atom::num((7, 8));
    }
    basis.columns[1].exponent += Atom::one();
    assert!(PreparedFlow::lift_sampled_exponents(&mut basis, &sample, eps, 4, true).is_err());
    basis.columns[0].exponent = Atom::new();
    let nongeneric = Rational::from((1, 2));
    assert!(PreparedFlow::lift_sampled_exponents(&mut basis, &nongeneric, eps, 4, true).is_err());
    Ok(())
}
