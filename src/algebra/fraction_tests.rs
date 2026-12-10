//! Products and basis changes on normalized fractions must return exactly
//! the atoms of the same operations on normalized atoms, printed form
//! included, and every entry outside the fraction domain must keep the
//! operations on atoms.
use super::*;
use crate::{DifferentialSystem, Result};
use crate::algebra::{matmul, matmul_on_atoms, rational_change_basis};

struct Stream(u64);
impl Stream {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0 >> 33
    }
    fn int(&mut self, low: i64, high: i64) -> i64 {
        low + (self.next() % (high - low + 1) as u64) as i64
    }
}

/// A rational function of `x` (a constant without one), normalized or as
/// written.
fn function(s: &mut Stream, x: Option<&Atom>) -> Atom {
    let Some(x) = x else {
        return Atom::num((s.int(-9, 9), s.int(1, 6)));
    };
    let mut numerator = Atom::new();
    for degree in 0..=s.int(0, 3) {
        numerator = numerator + Atom::num((s.int(-9, 9), s.int(1, 6))) * x.clone().pow(degree);
    }
    let roots = [(0, 1), (1, 1), (-2, 1), (3, 2), (1, 3), (-5, 7)];
    let mut denominator = Atom::num(1);
    for _ in 0..s.int(0, 3) {
        let root = roots[s.int(0, 5) as usize];
        denominator = denominator * (x - Atom::num(root)).pow(s.int(1, 2));
    }
    if s.int(0, 4) == 0 {
        denominator = denominator * (x * x + Atom::num(1));
    }
    let value = numerator / denominator;
    if s.int(0, 1) == 0 {
        value.together().cancel()
    } else {
        value
    }
}

fn matrix(s: &mut Stream, x: Option<&Atom>, rows: usize, columns: usize, zeros: i64) -> Vec<Vec<Atom>> {
    (0..rows)
        .map(|_| {
            (0..columns)
                .map(|_| {
                    if s.int(0, 9) < zeros {
                        Atom::new()
                    } else {
                        function(s, x)
                    }
                })
                .collect()
        })
        .collect()
}

fn assert_identical(actual: &[Vec<Atom>], expected: &[Vec<Atom>], label: &str) {
    assert_eq!(actual.len(), expected.len(), "{label}");
    for (i, (a, e)) in actual.iter().zip(expected).enumerate() {
        assert_eq!(a.len(), e.len(), "{label}");
        for (j, (a, e)) in a.iter().zip(e).enumerate() {
            assert_eq!(a, e, "{label}: entry ({i}, {j})");
            assert_eq!(a.to_string(), e.to_string(), "{label}: entry ({i}, {j})");
        }
    }
}

fn in_domain(matrices: &[&[Vec<Atom>]]) -> bool {
    Fractions::of(matrices)
        .is_some_and(|domain| matrices.iter().all(|m| domain.read_matrix(m).is_some()))
}

#[test]
fn fraction_products_equal_products_on_atoms() {
    let x = Atom::var(symbol!("fraction_tests::x"));
    let mut s = Stream(17);
    let mut products = 0;
    for trial in 0..60 {
        let symbol = (trial % 5 != 0).then_some(&x);
        let (n, m, k) = (
            s.int(1, 6) as usize,
            s.int(1, 6) as usize,
            s.int(1, 6) as usize,
        );
        let (zeros_a, zeros_b) = (s.int(0, 8), s.int(0, 8));
        let a = matrix(&mut s, symbol, n, m, zeros_a);
        let b = matrix(&mut s, symbol, m, k, zeros_b);
        assert!(in_domain(&[&a, &b]), "trial {trial}");
        assert_identical(&matmul(&a, &b), &matmul_on_atoms(&a, &b), &format!("trial {trial}"));
        products += n * k;
    }
    assert!(products > 400);
    // Cancellation to an exact zero, and a constant times a function.
    let a = vec![vec![x.clone(), Atom::num(1)], vec![Atom::num((2, 3)), Atom::new()]];
    let b = vec![vec![Atom::num(1)], vec![-x.clone()]];
    assert!(in_domain(&[&a, &b]));
    let product = matmul(&a, &b);
    assert!(product[0][0].is_zero());
    assert_identical(&product, &matmul_on_atoms(&a, &b), "cancellation");
}

#[test]
fn other_entries_keep_the_products_on_atoms() {
    let x = Atom::var(symbol!("fraction_tests::x"));
    let y = Atom::var(symbol!("fraction_tests::y"));
    let plain = vec![vec![Atom::num(1), &x / (&x - Atom::num(1))], vec![Atom::new(), x.clone()]];
    for other in [
        &x * &y,
        y.clone(),
        parse!("log(fraction_tests::x)"),
        parse!("fraction_tests::x^(1/2)"),
        parse!("1/2 + 3*𝑖"),
        parse!("fraction_tests::x + 𝑖"),
        parse!("2^(1/2)"),
    ] {
        let mut a = plain.clone();
        a[1][0] = other.clone();
        assert!(!in_domain(&[&a, &plain]), "{other}");
        assert_identical(&matmul(&a, &plain), &matmul_on_atoms(&a, &plain), &other.to_string());
    }
}

fn identity(n: usize) -> Vec<Vec<Atom>> {
    (0..n)
        .map(|i| (0..n).map(|j| Atom::num(i64::from(i == j))).collect())
        .collect()
}

/// Bases of the kinds the normalisation uses: a balance `I - P + P/x` with a
/// rational projector `P`, a diagonal power shearing, a constant similarity,
/// and a unipotent rational gauge.
fn bases(s: &mut Stream, x: &Atom, n: usize) -> Vec<Vec<Vec<Atom>>> {
    let mut bases = Vec::new();
    // Projector onto the first r columns of a unipotent constant basis.
    let mut jordan = identity(n);
    for i in 0..n {
        for j in i + 1..n {
            if s.int(0, 2) > 0 {
                jordan[i][j] = Atom::num((s.int(-4, 4), s.int(1, 3)));
            }
        }
    }
    let inverse = crate::algebra::inverse(&jordan).unwrap();
    let r = s.int(1, n as i64 - 1) as usize;
    let projector = (0..n)
        .map(|i| {
            (0..n)
                .map(|j| {
                    (0..r)
                        .fold(Atom::new(), |sum, k| sum + &jordan[i][k] * &inverse[k][j])
                        .together()
                        .cancel()
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    bases.push(
        (0..n)
            .map(|i| {
                (0..n)
                    .map(|j| {
                        (Atom::num(i64::from(i == j)) - &projector[i][j] + &projector[i][j] / x)
                            .together()
                            .cancel()
                    })
                    .collect()
            })
            .collect(),
    );
    bases.push(
        (0..n)
            .map(|i| {
                (0..n)
                    .map(|j| {
                        if i == j {
                            x.clone().pow(s.int(0, 3))
                        } else {
                            Atom::new()
                        }
                    })
                    .collect()
            })
            .collect(),
    );
    bases.push(jordan);
    let mut gauge = identity(n);
    for i in 0..n {
        for j in 0..i {
            if s.int(0, 1) == 0 {
                gauge[i][j] = function(s, Some(x));
            }
        }
    }
    bases.push(gauge);
    bases
}

#[test]
fn rational_basis_changes_equal_those_on_atoms() -> Result<()> {
    let variable = symbol!("fraction_tests::x");
    let x = Atom::var(variable);
    let mut s = Stream(29);
    let mut changes = 0;
    for trial in 0..12 {
        let n = s.int(2, 6) as usize;
        let zeros = s.int(0, 6);
        let system = DifferentialSystem {
            variable,
            matrix: matrix(&mut s, Some(&x), n, n, zeros),
        };
        for (kind, basis) in bases(&mut s, &x, n).into_iter().enumerate() {
            let label = format!("trial {trial}, basis {kind}");
            assert!(rational_change_basis(&system.matrix, &basis, variable).is_some(), "{label}");
            let fast = system.change_basis(&basis)?;
            let atoms = system.change_basis_on_atoms(&basis)?;
            assert_identical(&fast.matrix, &atoms.matrix, &label);
            changes += 1;
        }
    }
    assert_eq!(changes, 48);
    Ok(())
}

#[test]
fn other_basis_changes_keep_the_atoms() -> Result<()> {
    let variable = symbol!("fraction_tests::x");
    let x = Atom::var(variable);
    let y = Atom::var(symbol!("fraction_tests::y"));
    let system = DifferentialSystem {
        variable,
        matrix: vec![
            vec![&x / (&x - Atom::num(1)), Atom::num(1)],
            vec![Atom::new(), Atom::num((1, 2)) / &x],
        ],
    };
    // Another symbol (even alone: the derivative is in x), a function, and
    // a complex coefficient: the operations on atoms.
    for other in [y.clone(), &x * &y, parse!("log(fraction_tests::x)"), parse!("𝑖*fraction_tests::x")] {
        let basis = vec![vec![Atom::num(1), other.clone()], vec![Atom::new(), Atom::num(1)]];
        assert!(rational_change_basis(&system.matrix, &basis, variable).is_none(), "{other}");
        assert_identical(
            &system.change_basis(&basis)?.matrix,
            &system.change_basis_on_atoms(&basis)?.matrix,
            &other.to_string(),
        );
    }
    // A singular basis reports the error of the operations on atoms.
    let singular = vec![vec![x.clone(), Atom::num(1)], vec![x.clone(), Atom::num(1)]];
    assert!(rational_change_basis(&system.matrix, &singular, variable).is_none());
    assert_eq!(
        system.change_basis(&singular).unwrap_err().to_string(),
        system.change_basis_on_atoms(&singular).unwrap_err().to_string()
    );
    Ok(())
}
