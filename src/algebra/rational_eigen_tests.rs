//! The typed eigenvalues, kernels and Jordan chains of rational matrices
//! against the atom path they replace.
use super::*;
use crate::algebra::Fractions;

/// A deterministic generator (64-bit LCG) for reproducible matrices.
pub(crate) struct Lcg(pub(crate) u64);

impl Lcg {
    pub(crate) fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0 >> 33
    }
    pub(crate) fn int(&mut self, low: i64, high: i64) -> i64 {
        low + (self.next() % (high - low + 1) as u64) as i64
    }
    pub(crate) fn chance(&mut self, numerator: u64, denominator: u64) -> bool {
        self.next() % denominator < numerator
    }
}

fn q(n: i64, d: i64) -> Rational {
    Rational::from((n, d))
}

/// Jordan blocks: (eigenvalue, block size).
pub(crate) fn jordan(blocks: &[(Rational, usize)]) -> QMatrix {
    let n = blocks.iter().map(|b| b.1).sum();
    let mut a = vec![vec![Rational::zero(); n]; n];
    let mut at = 0;
    for (lambda, size) in blocks {
        for i in 0..*size {
            a[at + i][at + i] = lambda.clone();
            if i + 1 < *size {
                a[at + i][at + i + 1] = Rational::one();
            }
        }
        at += size;
    }
    a
}

/// A unimodular integer matrix (unit lower times unit upper triangular, each
/// with `density` of its off-diagonal entries filled) and its inverse.
pub(crate) fn unimodular(n: usize, rng: &mut Lcg, density: (u64, u64)) -> (QMatrix, QMatrix) {
    let mut lower = vec![vec![Rational::zero(); n]; n];
    let mut upper = vec![vec![Rational::zero(); n]; n];
    for i in 0..n {
        lower[i][i] = Rational::one();
        upper[i][i] = Rational::one();
        for j in 0..n {
            if i != j && rng.chance(density.0, density.1) {
                let value = Rational::from(rng.int(-3, 3));
                if i > j {
                    lower[i][j] = value;
                } else {
                    upper[i][j] = value;
                }
            }
        }
    }
    let p = matmul(&lower, &upper);
    let inverse = Fractions::of(&[&write(&p)])
        .and_then(|domain| domain.inverse(domain.read_matrix(&write(&p))?))
        .map(|inverse| read(&Fractions::write_matrix(&inverse)).unwrap())
        .unwrap();
    (p, inverse)
}

/// `p j p^-1`: a rational matrix with the Jordan structure of `j`.
pub(crate) fn conjugate(j: &[Vec<Rational>], rng: &mut Lcg, density: (u64, u64)) -> QMatrix {
    let (p, inverse) = unimodular(j.len(), rng, density);
    matmul(&matmul(&p, j), &inverse)
}

fn atoms_of(roots: Vec<(Rational, usize)>) -> Vec<(Atom, usize)> {
    let mut roots = roots
        .into_iter()
        .map(|(root, m)| (Atom::num(root), m))
        .collect::<Vec<_>>();
    roots.sort();
    roots
}

fn reference(a: &[Vec<Rational>]) -> Result<Vec<(Atom, usize)>> {
    let mut roots = super::super::eigenvalues_on_atoms(&write(a))?;
    roots.sort();
    Ok(roots)
}

fn same_eigenvalues(a: &[Vec<Rational>]) {
    let typed = eigenvalues(a).map(atoms_of);
    let atoms = reference(a);
    match (typed, atoms) {
        (Ok(typed), Ok(atoms)) => assert_eq!(typed, atoms),
        (Err(typed), Err(atoms)) => assert_eq!(format!("{typed:?}"), format!("{atoms:?}")),
        (typed, atoms) => panic!("typed {typed:?} differs from atoms {atoms:?}"),
    }
}

#[test]
fn characteristic_polynomial_of_small_matrices() {
    // det(λI - [[1,2],[3,4]]) = λ² - 5λ - 2.
    let a = vec![vec![q(1, 1), q(2, 1)], vec![q(3, 1), q(4, 1)]];
    assert_eq!(
        characteristic_polynomial(&a),
        vec![q(-2, 1), q(-5, 1), q(1, 1)]
    );
    assert_eq!(characteristic_polynomial(&[]), vec![q(1, 1)]);
    // A zero subdiagonal entry needs a row swap in the Hessenberg reduction.
    let a = vec![
        vec![q(1, 2), q(0, 1), q(1, 1)],
        vec![q(0, 1), q(2, 1), q(0, 1)],
        vec![q(3, 1), q(0, 1), q(-1, 3)],
    ];
    same_eigenvalues(&a);
}

#[test]
fn typed_eigenvalues_match_atoms_on_jordan_structures() {
    let mut rng = Lcg(7);
    let cases: Vec<Vec<(Rational, usize)>> = vec![
        // Distinct rational eigenvalues.
        vec![(q(1, 2), 1), (q(-3, 1), 1), (q(5, 7), 1), (q(0, 1), 1)],
        // A defective block and a repeated semisimple eigenvalue.
        vec![(q(-2, 3), 3), (q(-2, 3), 1), (q(1, 1), 2), (q(1, 1), 1)],
        // Integer-spaced resonances, as epsilon-free residues have them.
        vec![(q(0, 1), 2), (q(1, 1), 1), (q(2, 1), 2), (q(-1, 1), 1), (q(3, 1), 3)],
        // epsilon-shifted roots at a rational sample.
        vec![(q(-1, 50000), 2), (q(1, 25000), 1), (q(-2, 1), 2), (q(3, 100000), 1)],
    ];
    for blocks in cases {
        for density in [(1, 2), (1, 6)] {
            same_eigenvalues(&conjugate(&jordan(&blocks), &mut rng, density));
        }
    }
}

#[test]
fn typed_eigenvalues_reject_irrational_factors_like_atoms() {
    let mut rng = Lcg(11);
    // [[0, 2], [1, 0]] has eigenvalues ±√2; next to rational blocks.
    let mut a = jordan(&[(q(1, 3), 2), (q(0, 1), 2)]);
    a[2][2] = q(0, 1);
    a[2][3] = q(2, 1);
    a[3][2] = q(1, 1);
    a[3][3] = q(0, 1);
    let a = conjugate(&a, &mut rng, (1, 3));
    assert!(matches!(eigenvalues(&a), Err(Error::Unsupported(_))));
    same_eigenvalues(&a);
}

#[test]
fn typed_eigenvalues_match_atoms_on_random_rational_matrices() {
    let mut rng = Lcg(3);
    for n in 1..=6 {
        for _ in 0..4 {
            let a = (0..n)
                .map(|_| {
                    (0..n)
                        .map(|_| {
                            if rng.chance(1, 2) {
                                q(rng.int(-9, 9), rng.int(1, 5))
                            } else {
                                q(0, 1)
                            }
                        })
                        .collect()
                })
                .collect::<Vec<_>>();
            same_eigenvalues(&a);
        }
    }
}

#[test]
fn typed_eigenvalues_match_atoms_on_large_sparse_structured_matrices() {
    let mut rng = Lcg(19);
    for n in [20usize, 30] {
        let mut blocks = Vec::new();
        let mut size = 0;
        while size < n {
            let block = (rng.int(1, 3) as usize).min(n - size);
            blocks.push((q(rng.int(-4, 4), rng.int(1, 3)), block));
            size += block;
        }
        same_eigenvalues(&conjugate(&jordan(&blocks), &mut rng, (1, 12)));
    }
}

#[test]
fn typed_eigenvalues_of_fifty_dimensional_residue() {
    // The atom determinant is too slow for a routine test at this size; the
    // roots are known by construction.
    let mut rng = Lcg(23);
    let mut blocks = Vec::new();
    let mut size = 0;
    while size < 50 {
        let block = (rng.int(1, 4) as usize).min(50 - size);
        blocks.push((q(rng.int(-6, 6), rng.int(1, 2)), block));
        size += block;
    }
    let a = conjugate(&jordan(&blocks), &mut rng, (1, 10));
    let mut expected = std::collections::BTreeMap::<Rational, usize>::new();
    for (lambda, size) in &blocks {
        *expected.entry(lambda.clone()).or_default() += size;
    }
    assert_eq!(
        eigenvalues(&a).unwrap(),
        expected.into_iter().collect::<Vec<_>>()
    );
}

#[test]
fn typed_kernels_and_products_match_atoms() {
    let mut rng = Lcg(29);
    for n in [3usize, 8, 15] {
        let blocks = (0..n).map(|i| (q((i % 3) as i64, 1), 1)).collect::<Vec<_>>();
        let mut a = conjugate(&jordan(&blocks), &mut rng, (1, 4));
        for row in a.iter_mut() {
            row[0] = q(0, 1);
        }
        assert_eq!(write(&nullspace(a.clone())), super::super::nullspace(write(&a)));
        let (rows, pivots) = rref(a.clone());
        assert_eq!((write(&rows), pivots), super::super::rref(write(&a)));
        assert_eq!(
            write(&matmul(&a, &a)),
            super::super::matmul_on_atoms(&write(&a), &write(&a))
        );
    }
}
