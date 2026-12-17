//! [`limit_projection_order`]: the shortest evaluation that projects exactly
//! like the full one.

use super::*;

fn eps() -> Symbol {
    symbol!("projection_order_tests::eps")
}

fn eta() -> Symbol {
    symbol!("projection_order_tests::eta")
}

fn column(p: Precision, exponent: Atom, orders: usize) -> FrobeniusColumn {
    FrobeniusColumn {
        exponent,
        coefficients: vec![vec![vec![p.i(1)]]; orders + 1],
    }
}

fn basis(p: Precision, exponents: &[Atom], orders: usize) -> FrobeniusBasis {
    FrobeniusBasis {
        columns: exponents
            .iter()
            .map(|e| column(p, e.clone(), orders))
            .collect(),
        precision: p,
    }
}

#[test]
fn order_is_the_deepest_index_a_projection_reads() -> Result<()> {
    let p = Precision::decimal(30)?;
    let z = Atom::var(eta());
    let half = |n: i64| Atom::num(Rational::from((n, 2)));
    // Exponents -3, -5/2, 0, 1/2; weight valuations -2, 0, 1.
    let exponents = [Atom::num(-3), half(-5), Atom::num(0), half(1)];
    let full = basis(p, &exponents, 80);
    let order = |weights: &[Vec<Atom>]| limit_projection_order(&full, weights, eps(), eta(), 80);
    // floor(3) - (-2) = 5 for the exponent -3 column.
    let w = vec![
        Atom::num(1) / z.pow(2),
        Atom::num(1),
        z.clone(),
        Atom::new(),
    ];
    assert_eq!(order(std::slice::from_ref(&w)), 5);
    // Valuation 0: floor(3) = 3; -5/2 reads floor(5/2) = 2.
    assert_eq!(order(&[vec![Atom::num(1); 4]]), 3);
    // Valuation 1 throughout: 3 - 1 = 2.
    assert_eq!(order(&[vec![z.clone(); 4]]), 2);
    // Several targets: the deepest of them.
    assert_eq!(order(&[vec![z.clone(); 4], w.clone()]), 5);
    // Zero weights read nothing; an all-zero target set needs order 0.
    assert_eq!(order(&[vec![Atom::new(); 4]]), 0);
    assert_eq!(order(&[]), 0);
    // A weight vanishing faster than every column diverges: through < valuation.
    assert_eq!(order(&[vec![z.pow(5); 4]]), 0);
    // Never more than the maximum.
    assert_eq!(
        limit_projection_order(&full, std::slice::from_ref(&w), eps(), eta(), 4),
        4
    );
    assert_eq!(
        limit_projection_order(
            &full,
            &[vec![Atom::num(1) / z.pow(90); 4]],
            eps(),
            eta(),
            80
        ),
        80
    );
    Ok(())
}

#[test]
fn order_skips_columns_the_projection_skips() -> Result<()> {
    let p = Precision::decimal(30)?;
    let parameter = symbol!("projection_order_tests::a");
    let regulated = Atom::num(-7) + Atom::var(eps());
    let symbolic = Atom::num(-9) + Atom::var(parameter);
    let full = basis(p, &[regulated, symbolic, Atom::num(-1)], 80);
    // Only the exponent -1 column is projected: floor(1) - 0 = 1.
    assert_eq!(
        limit_projection_order(&full, &[vec![Atom::num(1); 3]], eps(), eta(), 80),
        1
    );
    // A weight whose valuation cannot be indexed keeps the full order.
    let opaque = Atom::var(eta()).pow(Atom::num(1) / Atom::num(3));
    assert_eq!(
        limit_projection_order(
            &full,
            &[vec![Atom::num(1), Atom::num(1), opaque]],
            eps(),
            eta(),
            80
        ),
        80
    );
    Ok(())
}

/// A coupled system with a shearing basis transformation (a pole of second
/// order), an integer resonance with logarithms (`-1` against `0`), a
/// negative, a half-integer and an `eps`-dependent exponent. Rows 2 to 4
/// depend on rows 0 and 1 but not conversely, so the residue is block
/// triangular with rational eigenvalues; row 1 is constant.
fn system() -> DifferentialSystem {
    let x = eta();
    let z = Atom::var(x);
    let pole = |a: i64| Atom::num(1) / (&z - Atom::num(a));
    let zero = Atom::new();
    DifferentialSystem {
        variable: x,
        matrix: vec![
            vec![
                zero.clone(),
                z.pow(-2) + z.pow(-1) + pole(3),
                zero.clone(),
                zero.clone(),
                zero.clone(),
            ],
            vec![zero.clone(); 5],
            vec![
                pole(4),
                zero.clone(),
                Atom::num(-5) / (Atom::num(2) * &z) + pole(7),
                zero.clone(),
                pole(5),
            ],
            vec![
                zero.clone(),
                pole(6),
                pole(2),
                Atom::num(-2) / &z,
                zero.clone(),
            ],
            vec![
                pole(9),
                zero.clone(),
                zero.clone(),
                pole(3),
                -Atom::var(eps()) / &z + pole(8),
            ],
        ],
    }
}

/// The exact column exponents are those of every evaluation: at every
/// order, sample, precision and policy, through a kernel balance that
/// shifts them, a diagonal shearing (nonnegative powers) that does not,
/// and without a transformation.
#[test]
fn exact_basis_exponents_are_those_of_every_evaluation() -> Result<()> {
    let context = RunContext::default();
    let exponents = |basis: &FrobeniusBasis| {
        basis
            .columns
            .iter()
            .map(|c| c.exponent.clone())
            .collect::<Vec<_>>()
    };
    let unshifted = |prepared: &PreparedFrobenius| {
        prepared
            .eigenspaces
            .iter()
            .flat_map(|space| std::iter::repeat_n(space.exponent.clone(), space.leading.len()))
            .collect::<Vec<_>>()
    };
    let sheared = system().prepare_frobenius(&context)?;
    assert!(!sheared.identity_transformation());
    let z = Atom::var(eta());
    let identity = DifferentialSystem {
        variable: eta(),
        matrix: vec![
            vec![
                Atom::num(-3) / (Atom::num(2) * &z),
                Atom::num(1) / (&z - Atom::num(2)),
            ],
            vec![Atom::new(), -Atom::var(eps()) / &z],
        ],
    }
    .prepare_frobenius(&context)?;
    assert!(identity.identity_transformation());
    // `diag(1/3, -eps) / eta` in the basis of the balance `B = I - P + P/eta`
    // of the projector `P = [[1, 1], [1, 1]] / 2`: `B R B^-1 / eta + B' B^-1`,
    // with the nilpotent double pole `P R (I - P) / eta^2`. No diagonal
    // shearing removes it; a kernel balance does, and its `1/eta` lowers
    // the exponents of the source columns.
    let half = Atom::num(1) / Atom::num(2);
    let unit = |i: usize, j: usize| Atom::num(i64::from(i == j));
    let balance = |i: usize, j: usize| unit(i, j) - &half + &half / &z;
    let inverse = |i: usize, j: usize| unit(i, j) - &half + &half * &z;
    let residue = [Atom::num(1) / Atom::num(3), -Atom::var(eps())];
    let balanced = DifferentialSystem {
        variable: eta(),
        matrix: (0..2)
            .map(|i| {
                (0..2)
                    .map(|j| {
                        (0..2)
                            .fold(-(&half / &z), |sum, k| {
                                sum + balance(i, k) * &residue[k] * inverse(k, j) / &z
                            })
                            .together()
                            .cancel()
                    })
                    .collect()
            })
            .collect(),
    }
    .prepare_frobenius(&context)?;
    assert!(!balanced.identity_transformation());
    for prepared in [&balanced, &sheared, &identity] {
        let exact = prepared.basis_exponents(1, &context)?;
        for order in [0, 1, 2, 7, 30] {
            assert_eq!(
                prepared.basis_exponents(order, &context)?,
                exact,
                "order {order}"
            );
            for (digits, sample) in [(30, (1, 7)), (60, (-2, 9))] {
                let p = Precision::decimal(digits)?;
                let values = ahash::HashMap::from_iter([(
                    Atom::var(eps()),
                    p.rational(&Rational::from(sample)),
                )]);
                let evaluated = [
                    prepared.evaluate(p, &values, order, &context)?,
                    prepared.evaluate_with_fixed_sums(p, &values, order, &context)?,
                    prepared.evaluate_endpoint(p, &values, order, &context)?,
                ];
                for basis in &evaluated {
                    assert_eq!(exponents(basis), exact, "order {order}, {digits} digits");
                }
            }
        }
    }
    // The kernel balance shifts the exponents; the diagonal shearing, whose
    // powers are nonnegative, does not.
    assert_ne!(
        balanced.basis_exponents(1, &context)?,
        unshifted(&balanced),
        "transformation {:?}",
        balanced.transformation
    );
    assert_eq!(sheared.basis_exponents(1, &context)?, unshifted(&sheared));
    Ok(())
}

fn bit_identical(a: &C, b: &C) -> bool {
    a == b && a.re.prec() == b.re.prec() && a.im.prec() == b.im.prec()
}

fn same_projection(a: &Result<ProjectedLimit>, b: &Result<ProjectedLimit>) -> bool {
    match (a, b) {
        (Ok(a), Ok(b)) => {
            bit_identical(&a.value, &b.value)
                && a.scale == b.scale
                && match (&a.reference, &b.reference) {
                    (Some(x), Some(y)) => bit_identical(x, y),
                    (None, None) => true,
                    _ => false,
                }
                && a.divergences.len() == b.divergences.len()
                && a.divergences
                    .iter()
                    .zip(&b.divergences)
                    .all(|(x, y)| x.message == y.message && x.bucket == y.bucket)
        }
        (Err(a), Err(b)) => a.to_string() == b.to_string(),
        _ => false,
    }
}

#[test]
fn truncated_evaluation_projects_bit_identically() -> Result<()> {
    let context = RunContext::default();
    let prepared = system().prepare_frobenius(&context)?;
    let z = Atom::var(eta());
    let p = Precision::decimal(60)?;
    let values =
        ahash::HashMap::from_iter([(Atom::var(eps()), p.rational(&Rational::from((1, 7))))]);
    let maximum = 40;
    let full = prepared.evaluate(p, &values, maximum, &context)?;
    assert!(!prepared.identity_transformation());
    let exponents = full
        .columns
        .iter()
        .map(|c| c.exponent.to_string())
        .collect::<Vec<_>>();
    // A shifted (negative), a half-integer, an epsilon-dependent exponent and
    // a logarithm from the resonance.
    assert!(
        full.columns
            .iter()
            .any(|c| c.exponent.derivative(eps()).is_zero()
                && physical_exponent(&c.exponent).is_ok_and(|l| l < Rational::zero()))
    );
    assert!(
        full.columns
            .iter()
            .any(|c| physical_exponent(&c.exponent).is_ok_and(|l| !l.is_integer()))
    );
    assert!(
        full.columns
            .iter()
            .any(|c| !c.exponent.derivative(eps()).is_zero())
    );
    assert!(
        full.columns
            .iter()
            .any(|c| c.coefficients.iter().any(|logs| logs.len() > 1)),
        "{exponents:?}"
    );
    let n = full.columns.len();
    let constants = (0..n)
        .map(|j| p.rational(&Rational::from((2 * j as i64 + 3, 11))))
        .collect::<Vec<_>>();
    let reference = (0..n)
        .map(|j| {
            p.rational(
                &(&Rational::from((2 * j as i64 + 3, 11)) + &Rational::from((1, 10i64.pow(18)))),
            )
        })
        .collect::<Vec<_>>();
    let targets: Vec<Vec<Vec<Atom>>> = vec![
        // Negative, zero and positive valuations, and a zero weight.
        vec![vec![
            Atom::num(1) / z.pow(3),
            Atom::num(1) / (&z - Atom::num(2)),
            z.clone(),
            Atom::new(),
            Atom::num(1) / &z + Atom::num(3),
        ]],
        // Several targets share one refined basis.
        vec![
            vec![Atom::num(1); 5],
            vec![
                z.pow(2),
                Atom::num(1) / z.pow(2),
                Atom::new(),
                z.clone(),
                Atom::num(1),
            ],
        ],
        // Weights vanishing faster than any column diverges.
        vec![vec![z.pow(6); 5]],
    ];
    let mut orders = Vec::new();
    let mut projected = 0;
    for weights in &targets {
        let order = limit_projection_order(&full, weights, eps(), eta(), maximum);
        orders.push(order);
        let short = prepared.evaluate(p, &values, order, &context)?;
        assert_eq!(short.columns.len(), n);
        for (a, b) in short.columns.iter().zip(&full.columns) {
            assert_eq!(a.exponent, b.exponent);
            assert!(a.coefficients.len() > order);
            for (k, (x, y)) in a
                .coefficients
                .iter()
                .zip(&b.coefficients)
                .enumerate()
                .take(order + 1)
            {
                assert_eq!(x.len(), y.len(), "order {k}");
                for (u, v) in x.iter().zip(y) {
                    assert!(
                        u.iter().zip(v).all(|(s, t)| bit_identical(s, t)),
                        "order {k}"
                    );
                }
            }
        }
        for target in weights {
            let project = |basis: &FrobeniusBasis| {
                project_limit_terms(
                    basis,
                    &constants,
                    Some(&reference),
                    target,
                    eps(),
                    eta(),
                    &values,
                    30,
                    None,
                )
            };
            let (long, truncated) = (project(&full), project(&short));
            projected += usize::from(long.is_ok());
            assert!(same_projection(&long, &truncated));
        }
        // As the refinement of a coarser basis: the same verdicts.
        let coarse_p = Precision::decimal(40)?;
        let coarse_values = ahash::HashMap::from_iter([(
            Atom::var(eps()),
            coarse_p.rational(&Rational::from((1, 7))),
        )]);
        let coarse = prepared.evaluate(coarse_p, &coarse_values, maximum, &context)?;
        let fine_order = limit_projection_order(&coarse, weights, eps(), eta(), maximum);
        assert_eq!(fine_order, order);
        let fine_full = prepared.evaluate(p, &values, maximum, &context)?;
        let fine_short = prepared.evaluate(p, &values, fine_order, &context)?;
        let coarse_constants = constants
            .iter()
            .map(|c| coarse_p.round(c))
            .collect::<Vec<_>>();
        for target in weights {
            let project = |fine: &FrobeniusBasis| {
                let refine = |_: u32| -> Result<&FrobeniusBasis> { Ok(fine) };
                project_limit_terms(
                    &coarse,
                    &coarse_constants,
                    Some(&coarse_constants),
                    target,
                    eps(),
                    eta(),
                    &coarse_values,
                    35,
                    Some(&refine),
                )
            };
            assert!(same_projection(&project(&fine_full), &project(&fine_short)));
        }
    }
    // The deepest read index of the first target set (weight 1/eta^3 on a
    // negative exponent) is a few orders; the vanishing weights read none.
    assert!((1..10).contains(&orders[0]), "{orders:?}");
    assert_eq!(orders[2], 0);
    assert!(projected >= 2, "{projected}");
    Ok(())
}
