#![allow(clippy::needless_range_loop)] // Matrix row/column indexing mirrors the recurrence equations.
//! Exact linear algebra for indicial equations and rational basis changes.
use crate::{Error, Result};
use symbolica::prelude::*;

mod fractions;
pub(crate) mod rational_eigen;
pub(crate) use fractions::{Fraction, Fractions};

fn exact_atom_field() -> symbolica::domains::atom::AtomField {
    symbolica::domains::atom::AtomField {
        statistical_zero_test: false,
        cancel_check_on_division: true,
        custom_normalization: Some(Box::new(|a: AtomView<'_>, out: &mut Atom| {
            *out = a.together().cancel();
            true
        })),
    }
}

/// The rational numbers of `a`, if every entry is a real rational number.
fn rational_entries(a: &[Vec<Atom>]) -> Option<Vec<Vec<Rational>>> {
    a.iter()
        .map(|row| {
            row.iter()
                .map(|v| Rational::try_from(v.as_view()).ok())
                .collect()
        })
        .collect()
}

pub(crate) fn rref(a: Vec<Vec<Atom>>) -> (Vec<Vec<Atom>>, Vec<usize>) {
    if a.is_empty() || a[0].is_empty() {
        return (a, vec![]);
    }
    let columns = a[0].len();
    // On rational numbers every step of the elimination on atoms is the
    // exact rational operation (each result normalizes to its number), so
    // the same elimination on rationals takes the same pivots and swaps and
    // ends with the same numbers.
    let rows = if let Some(numbers) = rational_entries(&a) {
        let mut matrix = symbolica::tensors::matrix::Matrix::from_nested_vec(numbers, Q)
            .expect("internal rectangular matrix");
        matrix.row_reduce(columns as u32);
        matrix
            .into_vec()
            .chunks(columns)
            .map(|r| r.iter().map(|v| Atom::num(v.clone())).collect())
            .collect::<Vec<_>>()
    } else {
        rref_on_atoms(a).0
    };
    let pivots = rows
        .iter()
        .filter_map(|row| row.iter().position(|v| !v.is_zero()))
        .collect();
    (rows, pivots)
}

/// [`rref`] with every operation on normalized atoms.
pub(crate) fn rref_on_atoms(a: Vec<Vec<Atom>>) -> (Vec<Vec<Atom>>, Vec<usize>) {
    if a.is_empty() || a[0].is_empty() {
        return (a, vec![]);
    }
    let columns = a[0].len();
    let mut matrix = symbolica::tensors::matrix::Matrix::from_nested_vec(a, exact_atom_field())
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

pub(crate) fn nullspace(a: Vec<Vec<Atom>>) -> Vec<Vec<Atom>> {
    if a.is_empty() {
        return Vec::new();
    }
    let cols = a[0].len();
    let (a, pivots) = rref(a);
    (0..cols)
        .filter(|j| !pivots.contains(j))
        .map(|j| {
            let mut v = vec![Atom::new(); cols];
            v[j] = Atom::num(1);
            for (i, &pivot) in pivots.iter().enumerate() {
                v[pivot] = -a[i][j].clone();
            }
            v
        })
        .collect()
}

/// Representation choice only: structural exact zeros never use a tolerance.
fn structurally_sparse(matrix: &[Vec<Atom>]) -> bool {
    let entries = matrix.iter().map(Vec::len).sum::<usize>();
    let nonzero = matrix.iter().flatten().filter(|a| !a.is_zero()).count();
    nonzero <= entries / 4
}

pub(crate) fn matmul(a: &[Vec<Atom>], b: &[Vec<Atom>]) -> Vec<Vec<Atom>> {
    if a.is_empty() {
        return Vec::new();
    }
    let columns = b[0].len();
    if columns == 0 {
        return vec![Vec::new(); a.len()];
    }
    // Every result below is normalized: for rational functions of one
    // symbol, the same atoms come from normalized fractions. Shapes that do
    // not multiply are left to the atom product, which rejects them.
    let conformable =
        a.iter().all(|row| row.len() == b.len()) && b.iter().all(|row| row.len() == columns);
    if let Some(product) = Fractions::of(&[a, b]).filter(|_| conformable).and_then(|domain| {
        let (a, b) = (domain.read_matrix(a)?, domain.read_matrix(b)?);
        Some(Fractions::write_matrix(&domain.matmul(&a, &b)))
    }) {
        return product;
    }
    matmul_on_atoms(a, b)
}

/// [`matmul`] with every operation on normalized atoms.
pub(crate) fn matmul_on_atoms(a: &[Vec<Atom>], b: &[Vec<Atom>]) -> Vec<Vec<Atom>> {
    if a.is_empty() {
        return Vec::new();
    }
    let columns = b[0].len();
    if columns == 0 {
        return vec![Vec::new(); a.len()];
    }
    let left = symbolica::tensors::matrix::Matrix::from_nested_vec(a.to_vec(), exact_atom_field())
        .expect("internal rectangular matrix");
    let right = symbolica::tensors::matrix::Matrix::from_nested_vec(b.to_vec(), exact_atom_field())
        .expect("internal rectangular matrix");
    let product = if structurally_sparse(a) || structurally_sparse(b) {
        // Reuse Symbolica's exact sparse multiplication when at least one
        // input has at most one quarter structurally nonzero entries.
        (&left.to_sparse() * &right.to_sparse()).to_dense()
    } else {
        &left * &right
    };
    product
        .into_vec()
        .chunks(columns)
        .map(|row| row.iter().map(|a| a.together().cancel()).collect())
        .collect()
}

/// `T^-1 (A T - dT/dx)`, the connection `A` in the basis `T`, as
/// `matmul(inverse(T), (A T - dT/dx).together().cancel())` normalizes it,
/// when every entry is a rational function of `x` with rational
/// coefficients; otherwise None. A `T` that is exactly singular is the
/// error of [`inverse`] for its normalized entries: the fractions decide
/// it, where atoms as written can hide a zero pivot.
pub(crate) fn rational_change_basis(
    a: &[Vec<Atom>],
    t: &[Vec<Atom>],
    x: Symbol,
) -> Option<Result<Vec<Vec<Atom>>>> {
    let domain = Fractions::of_symbol(&[a, t], x)?;
    let (a, t) = (domain.read_matrix(a)?, domain.read_matrix(t)?);
    let Some(inverse) = domain.inverse(t.clone()) else {
        return Some(Err(match self::inverse(&Fractions::write_matrix(&t)) {
            Err(error) => error,
            Ok(_) => Error::Numerical(
                "rational matrix inverse: the basis transformation is singular".into(),
            ),
        }));
    };
    let mut product = domain.matmul(&a, &t);
    for (row, basis) in product.iter_mut().zip(&t) {
        for (value, entry) in row.iter_mut().zip(basis) {
            if !entry.is_constant() {
                *value = domain.sub(value, &domain.derivative(entry));
            }
        }
    }
    Some(Ok(Fractions::write_matrix(&domain.matmul(&inverse, &product))))
}

/// The order of `a` at `x = 0`, the trailing exponent of its Laurent
/// series, when `a` is a nonzero rational function of `x` with rational
/// coefficients; otherwise None.
pub(crate) fn rational_valuation(a: &Atom, x: Symbol) -> Option<i64> {
    let domain = Fractions::of_entry(a, x)?;
    Fractions::order_at_zero(&domain.read(a)?)
}

pub(crate) fn determinant(a: Vec<Vec<Atom>>) -> Atom {
    if a.is_empty() {
        return Atom::num(1);
    }
    // The result is normalized: for rational functions of one symbol, the
    // same atom comes from the normalized fraction.
    if let Some(value) = Fractions::of(&[&a[..]])
        .and_then(|domain| domain.determinant(domain.read_matrix(&a)?))
    {
        return Fractions::write(&value);
    }
    determinant_on_atoms(a)
}

/// [`determinant`] with every operation on normalized atoms.
pub(crate) fn determinant_on_atoms(a: Vec<Vec<Atom>>) -> Atom {
    if a.is_empty() {
        return Atom::num(1);
    }
    symbolica::tensors::matrix::Matrix::from_nested_vec(a, exact_atom_field())
        .expect("internal square matrix")
        .det()
        .expect("internal square matrix")
        .together()
        .cancel()
}

pub(crate) fn inverse(a: &[Vec<Atom>]) -> Result<Vec<Vec<Atom>>> {
    let n = a.len();
    if n == 0 || a.iter().any(|r| r.len() != n) {
        return Err(Error::InvalidInput(
            "inverse needs a nonempty square matrix".into(),
        ));
    }
    let matrix =
        symbolica::tensors::matrix::Matrix::from_nested_vec(a.to_vec(), exact_atom_field())
            .map_err(|e| Error::InvalidInput(e.to_string()))?;
    let inverse = matrix
        .inv()
        .map_err(|e| Error::Numerical(format!("rational matrix inverse: {e}")))?;
    Ok(inverse.into_vec().chunks(n).map(|r| r.to_vec()).collect())
}

/// Rational eigenvalues with algebraic multiplicities, computed exactly.
/// A matrix of rational numbers takes the typed characteristic polynomial
/// of [`rational_eigen`]: the same roots, multiplicities and errors.
pub(crate) fn eigenvalues(residue: &[Vec<Atom>]) -> Result<Vec<(Atom, usize)>> {
    if let Some(numbers) = rational_eigen::read(residue) {
        return Ok(rational_eigen::eigenvalues(&numbers)?
            .into_iter()
            .map(|(root, multiplicity)| (Atom::num(root), multiplicity))
            .collect());
    }
    eigenvalues_on_atoms(residue)
}

/// [`eigenvalues`] from the factored determinant of `λI - A` on atoms.
pub(crate) fn eigenvalues_on_atoms(residue: &[Vec<Atom>]) -> Result<Vec<(Atom, usize)>> {
    let lambda = symbol!("symbolica_amflow::indicial_lambda");
    let x = Atom::var(lambda);
    let mut matrix = residue
        .iter()
        .map(|r| r.iter().map(|a| -a.clone()).collect::<Vec<_>>())
        .collect::<Vec<_>>();
    for (i, row) in matrix.iter_mut().enumerate() {
        row[i] = &row[i] + &x;
    }
    let characteristic = determinant(matrix).factor();
    let factors = if let AtomView::Mul(m) = characteristic.as_view() {
        m.iter().map(|a| a.to_owned()).collect::<Vec<_>>()
    } else {
        vec![characteristic]
    };
    let mut result = Vec::new();
    for factor in factors {
        let (factor, multiplicity) = if let AtomView::Pow(v) = factor.as_view() {
            let (base, power) = v.get_base_exp();
            (
                base.to_owned(),
                power
                    .to_string()
                    .parse::<i64>()
                    .map_err(|_| Error::Unsupported("noninteger characteristic factor".into()))?,
            )
        } else {
            (factor, 1)
        };
        let mut a = Atom::new();
        let mut b = Atom::new();
        let mut has_variable = false;
        for (monomial, c) in
            crate::coefficient::exact_coefficient_list(&factor, std::slice::from_ref(&x))?
        {
            if monomial.is_one() {
                b += c;
            } else if monomial == x {
                a += c;
                has_variable = true;
            } else {
                return Err(Error::Unsupported(
                    "indicial polynomial has non-rational eigenvalues".into(),
                ));
            }
        }
        if has_variable {
            if multiplicity <= 0 {
                return Err(Error::Numerical(
                    "invalid characteristic multiplicity".into(),
                ));
            }
            result.push(((-b / a).together().cancel(), multiplicity as usize));
        }
    }
    if result.iter().map(|(_, m)| *m).sum::<usize>() != residue.len() {
        return Err(Error::Numerical("incomplete indicial factorization".into()));
    }
    Ok(result)
}

#[cfg(test)]
#[path = "algebra_matmul_tests.rs"]
mod representation_tests;
