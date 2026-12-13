//! Exact eigenvalues, kernels and products of rational number matrices.
//!
//! At a fixed regulator sample the residue of a Fuchsian system is a matrix
//! of rational numbers. Its characteristic polynomial is computed here by a
//! Hessenberg similarity over `Q` (O(n³) rational operations), cleared to a
//! primitive integer polynomial and factored over `Z`; the atom path builds
//! the determinant of `λI - A` over rational functions of a fresh symbol and
//! factors that atom. Both give the polynomial `det(λI - A)` exactly and the
//! factorization over `Q` is unique, so the rational roots and their
//! multiplicities are the same, and so is the error for an irreducible
//! factor of degree above one. Kernels come from the reduced row echelon
//! form, which is unique: [`nullspace`] returns the vectors
//! [`super::nullspace`] writes as atoms.
use crate::{Error, Result};
use std::sync::Arc;
use symbolica::prelude::*;

pub(crate) type QMatrix = Vec<Vec<Rational>>;

/// The rational numbers of `a`, if every entry is a real rational number.
pub(crate) fn read(a: &[Vec<Atom>]) -> Option<QMatrix> {
    super::rational_entries(a)
}

/// The atoms of `a`, each [`Atom::num`] of its value (zero is the atom zero).
pub(crate) fn write(a: &[Vec<Rational>]) -> Vec<Vec<Atom>> {
    a.iter().map(|row| write_vector(row)).collect()
}

pub(crate) fn write_vector(v: &[Rational]) -> Vec<Atom> {
    v.iter().map(|q| Atom::num(q.clone())).collect()
}

/// `det(λI - a)` as its coefficients, constant term first (monic, degree
/// `n`). Hessenberg reduction by elementary similarities, then the
/// recurrence of the leading principal minors (Cohen, Algorithm 2.2.9).
pub(crate) fn characteristic_polynomial(a: &[Vec<Rational>]) -> Vec<Rational> {
    let n = a.len();
    let mut h = a.to_vec();
    for m in 1..n.saturating_sub(1) {
        let Some(i) = (m..n).find(|&i| !h[i][m - 1].is_zero()) else {
            continue;
        };
        if i != m {
            h.swap(i, m);
            for row in h.iter_mut() {
                row.swap(i, m);
            }
        }
        let pivot = h[m][m - 1].clone();
        for i in m + 1..n {
            if h[i][m - 1].is_zero() {
                continue;
            }
            let u = &h[i][m - 1] / &pivot;
            // Row i -= u row m, then column m += u column i: a similarity.
            let (upper, lower) = h.split_at_mut(i);
            for (target, source) in lower[0].iter_mut().zip(&upper[m]) {
                if !source.is_zero() {
                    *target = &*target - &(&u * source);
                }
            }
            for row in h.iter_mut() {
                if !row[i].is_zero() {
                    row[m] = &row[m] + &(&u * &row[i]);
                }
            }
        }
    }
    // p_k is the characteristic polynomial of the leading k x k block.
    let mut p: Vec<Vec<Rational>> = vec![vec![Rational::one()]];
    for k in 1..=n {
        let previous = &p[k - 1];
        let mut next = vec![Rational::zero(); k + 1];
        for (d, c) in previous.iter().enumerate() {
            if c.is_zero() {
                continue;
            }
            next[d + 1] = &next[d + 1] + c;
            next[d] = &next[d] - &(c * &h[k - 1][k - 1]);
        }
        let mut t = Rational::one();
        for i in 1..k {
            t = &t * &h[k - i][k - i - 1];
            if t.is_zero() {
                break;
            }
            let scale = &t * &h[k - i - 1][k - 1];
            if scale.is_zero() {
                continue;
            }
            for (d, c) in p[k - i - 1].iter().enumerate() {
                if !c.is_zero() {
                    next[d] = &next[d] - &(&scale * c);
                }
            }
        }
        p.push(next);
    }
    p.pop().expect("p_0 at least")
}

/// The rational roots of `det(λI - a)` with their algebraic multiplicities,
/// in increasing order; the errors of [`super::eigenvalues`] otherwise.
pub(crate) fn eigenvalues(a: &[Vec<Rational>]) -> Result<Vec<(Rational, usize)>> {
    let n = a.len();
    let coefficients = characteristic_polynomial(a);
    let common = coefficients
        .iter()
        .fold(Integer::one(), |l, c| l.lcm(&c.denominator()));
    let variable = Arc::new(vec![PolyVariable::Symbol(symbol!(
        "symbolica_amflow::indicial_lambda"
    ))]);
    let mut polynomial =
        symbolica::poly::polynomial::MultivariatePolynomial::<IntegerRing, u32>::new(
            &Z,
            Some(n + 1),
            variable,
        );
    for (degree, c) in coefficients.iter().enumerate() {
        if !c.is_zero() {
            let value = &(c * &Rational::from(common.clone())).numerator();
            polynomial.append_monomial(value.clone(), &[degree as u32]);
        }
    }
    let mut roots = Vec::new();
    for (factor, multiplicity) in polynomial.factor() {
        match factor.degree(0) {
            0 => {}
            1 => {
                let coefficient = |e: u32| {
                    factor
                        .coefficients
                        .iter()
                        .zip(factor.exponents_iter())
                        .find(|(_, exponents)| exponents[0] == e)
                        .map_or_else(Rational::zero, |(c, _)| Rational::from(c.clone()))
                };
                let root = -(&coefficient(0) / &coefficient(1));
                roots.push((root, multiplicity));
            }
            _ => {
                return Err(Error::Unsupported(
                    "indicial polynomial has non-rational eigenvalues".into(),
                ));
            }
        }
    }
    if roots.iter().map(|(_, m)| *m).sum::<usize>() != n {
        return Err(Error::Numerical("incomplete indicial factorization".into()));
    }
    roots.sort_by(|a, b| a.0.cmp(&b.0));
    Ok(roots)
}

/// The reduced row echelon form of `a` and its pivot columns, as
/// [`super::rref`] computes them on rational numbers.
pub(crate) fn rref(a: QMatrix) -> (QMatrix, Vec<usize>) {
    if a.is_empty() || a[0].is_empty() {
        return (a, vec![]);
    }
    let columns = a[0].len();
    let mut matrix = symbolica::tensors::matrix::Matrix::from_nested_vec(a, Q)
        .expect("internal rectangular matrix");
    matrix.row_reduce(columns as u32);
    let rows = matrix
        .into_vec()
        .chunks(columns)
        .map(|r| r.to_vec())
        .collect::<Vec<_>>();
    let pivots = rows
        .iter()
        .filter_map(|row| row.iter().position(|v| !v.is_zero()))
        .collect();
    (rows, pivots)
}

/// The kernel basis [`super::nullspace`] gives for the atoms of `a`.
pub(crate) fn nullspace(a: QMatrix) -> QMatrix {
    if a.is_empty() {
        return Vec::new();
    }
    let cols = a[0].len();
    let (a, pivots) = rref(a);
    (0..cols)
        .filter(|j| !pivots.contains(j))
        .map(|j| {
            let mut v = vec![Rational::zero(); cols];
            v[j] = Rational::one();
            for (i, &pivot) in pivots.iter().enumerate() {
                v[pivot] = -a[i][j].clone();
            }
            v
        })
        .collect()
}

/// The exact product, skipping exact zeros.
pub(crate) fn matmul(a: &[Vec<Rational>], b: &[Vec<Rational>]) -> QMatrix {
    let columns = b.first().map_or(0, Vec::len);
    a.iter()
        .map(|row| {
            let mut out = vec![Rational::zero(); columns];
            for (left, right) in row.iter().zip(b) {
                if left.is_zero() {
                    continue;
                }
                for (sum, value) in out.iter_mut().zip(right) {
                    if !value.is_zero() {
                        *sum = &*sum + &(left * value);
                    }
                }
            }
            out
        })
        .collect()
}

/// `a v`, skipping exact zeros.
pub(crate) fn apply(a: &[Vec<Rational>], v: &[Rational]) -> Vec<Rational> {
    a.iter()
        .map(|row| {
            row.iter()
                .zip(v)
                .filter(|(l, r)| !l.is_zero() && !r.is_zero())
                .fold(Rational::zero(), |sum, (l, r)| &sum + &(l * r))
        })
        .collect()
}

#[cfg(test)]
#[path = "rational_eigen_tests.rs"]
pub(crate) mod tests;
