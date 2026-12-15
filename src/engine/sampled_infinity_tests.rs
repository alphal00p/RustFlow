use super::*;
use crate::boundary::RegionBoundary;

// A physical constant solution y=(1,1) and an extra homogeneous solution
// y=(x^lambda,0). This is the exact nonlinear root of the archived D197
// four-loop child at its first nonzero regulator node.
fn fixture(sample: &Rational) -> Result<frobenius::FrobeniusBasis> {
    let p = Precision::decimal(50)?;
    let x = symbol!("sampled_infinity_tests::x");
    let a = d197_root(sample) / Atom::var(x);
    DifferentialSystem {
        variable: x,
        matrix: vec![vec![a.clone(), -a], vec![Atom::new(), Atom::new()]],
    }
    .frobenius(p, &Default::default(), 5)
}

/// The exact nonlinear root of the archived D197 four-loop child at the
/// regulator `sample`.
fn d197_root(sample: &Rational) -> Atom {
    let e = Atom::num(sample.clone());
    ((&e * &e * 4 - &e * 10 + 7) / ((&e - 2) * 4)).together().cancel()
}

/// Matches the constant region `5` in each of `basis`'s components, checks
/// that every `unmatched` constant is exactly zero and that the basis
/// reproduces the constant, and that a tiny nonzero amplitude on any
/// unmatched column is refused.
fn assert_unmatched_constants_vanish(basis: &frobenius::FrobeniusBasis, unmatched: &[usize]) -> Result<()> {
    let p = basis.precision;
    let regions = vec![
        vec![RegionBoundary {
            exponent: Atom::new(),
            coefficients: vec![p.i(5)],
        }];
        basis.columns.len()
    ];
    let mut constants = basis.match_regions(&regions)?;
    check_unmatched_infinity_constants(basis, &constants, unmatched)?;
    for &index in unmatched {
        assert_eq!(constants[index], p.zero(), "column {index}");
    }
    let values = basis.evaluate(&p.scale(&p.i(1), 1, 4), &Default::default())?;
    for row in values {
        let value = row
            .iter()
            .zip(&constants)
            .fold(p.zero(), |s, (v, c)| p.add(&s, &p.mul(v, c)));
        assert!(p.close(&value, &p.i(5), 40));
    }
    for &index in unmatched {
        let kept = std::mem::replace(&mut constants[index], p.parse("1e-70", "0")?);
        assert!(check_unmatched_infinity_constants(basis, &constants, unmatched).is_err());
        constants[index] = kept;
    }
    Ok(())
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

/// Unmatched roots at integer distances from one another are admitted: a
/// physical constant mode beside spurious `z^l`, a double `z^l` (a Jordan
/// block: `z^l log z`) and `z^(l+1)`, which a regular coupling from the
/// `z^l` column makes logarithmic too, for `l = 1/4 + 11/2 eps` (`D0247`'s
/// 105- and 148-master children). The three spurious columns stay
/// unmatched, their constants are exactly zero and the constant mode is
/// reproduced; a perturbed constant still fails.
#[test]
fn sampled_infinity_admits_resonant_unmatched_classes_with_exact_zero_constants() -> Result<()> {
    let eps = symbol!("sampled_infinity_tests::eps");
    let x = symbol!("sampled_infinity_tests::x");
    let sample = Rational::from((-3, 100000));
    let p = Precision::decimal(50)?;
    let l = Atom::num(&Rational::from((1, 4)) + &(&sample * &Rational::from((11, 2))));
    let one = Atom::one();
    let over = |c: &Atom| c.clone() / Atom::var(x);
    let zero = Atom::new();
    // y0' = 0; y1' = l/x (y1 - y0) + 1/x (y2 - y0);
    // y2' = l/x (y2 - y0); y3' = (l+1)/x (y3 - y0) + (y1 - y0).
    let l1 = l.clone() + one.clone();
    let matrix = vec![
        vec![zero.clone(), zero.clone(), zero.clone(), zero.clone()],
        vec![-over(&l1), over(&l), over(&one), zero.clone()],
        vec![-over(&l), zero.clone(), over(&l), zero.clone()],
        vec![-over(&l1) - one.clone(), one.clone(), zero.clone(), over(&l1)],
    ];
    let mut basis = DifferentialSystem { variable: x, matrix }.frobenius(p, &Default::default(), 6)?;
    assert_eq!(basis.columns.len(), 4);
    // Without the region inventory an unmatched root still fails.
    assert!(PreparedFlow::lift_sampled_exponents(&mut basis.clone(), &sample, eps, 5, false).is_err());
    let unmatched = PreparedFlow::lift_sampled_exponents(&mut basis, &sample, eps, 5, true)?;
    assert_eq!(unmatched.len(), 3, "{:?}", basis.columns.iter().map(|c| c.exponent.to_string()).collect::<Vec<_>>());
    assert!(basis.columns.iter().any(|c| c.coefficients.iter().any(|k| k.len() > 1)), "a logarithmic column");
    assert_unmatched_constants_vanish(&basis, &unmatched)
}

/// An accidental resonance: `l1(eps)` is the D197 root and a second root
/// equals `l1 - 1` at the sample only, coupled to it so that `z^l1` gets a
/// logarithm. Both stay unmatched and are admitted with exact zero
/// constants.
#[test]
fn sampled_infinity_admits_an_accidental_resonance_with_exact_zero_constants() -> Result<()> {
    let eps = symbol!("sampled_infinity_tests::eps");
    let x = symbol!("sampled_infinity_tests::x");
    let sample = Rational::from((1, 160000));
    let p = Precision::decimal(50)?;
    let l1 = d197_root(&sample);
    let l2 = (l1.clone() - Atom::one()).together().cancel();
    let over = |c: &Atom| c.clone() / Atom::var(x);
    let zero = Atom::new();
    // y0' = 0; y1' = l1/x (y1 - y0) + (y2 - y0); y2' = l2/x (y2 - y0).
    let matrix = vec![
        vec![zero.clone(), zero.clone(), zero.clone()],
        vec![-over(&l1) - Atom::one(), over(&l1), Atom::one()],
        vec![-over(&l2), zero.clone(), over(&l2)],
    ];
    let mut basis = DifferentialSystem { variable: x, matrix }.frobenius(p, &Default::default(), 6)?;
    let unmatched = PreparedFlow::lift_sampled_exponents(&mut basis, &sample, eps, 4, true)?;
    assert_eq!(unmatched.len(), 2);
    assert_unmatched_constants_vanish(&basis, &unmatched)
}

#[test]
fn sampled_infinity_refuses_ambiguous_or_unmatched_without_regions() -> Result<()> {
    let eps = symbol!("sampled_infinity_tests::eps");
    let sample = Rational::from((1, 160000));
    let mut basis = fixture(&sample)?;
    // An unmatched root fails without the full region inventory.
    assert!(PreparedFlow::lift_sampled_exponents(&mut basis.clone(), &sample, eps, 4, false).is_err());
    // A root several lifts reach at the sample (every slope at eps = 1/2).
    basis.columns[0].exponent = Atom::new();
    let nongeneric = Rational::from((1, 2));
    assert!(PreparedFlow::lift_sampled_exponents(&mut basis, &nongeneric, eps, 4, true).is_err());
    Ok(())
}
