//! The balances of [`super::fuchsian_on_fractions`] on rational numbers.
//!
//! The leading and subleading Laurent coefficients of a system over `Q(x)`
//! are matrices of rational numbers, and so are its Jordan chains, their
//! basis, its inverse and every projector built from them. The functions
//! here are the atom functions of [`super`] (`nilpotent_chains`,
//! `square_zero_chains`, `chain_projector`, `projector_l0`,
//! `refined_projector`) step by step, on [`Rational`]: each rank and kernel
//! comes from a reduced row echelon form, which is unique, and each product
//! is exact, so every decision and every value is the one the atom path
//! takes, without converting an atom per operation. Errors are the atom
//! path's.
use crate::algebra::rational_eigen::{self as q, QMatrix};
use crate::algebra::Fraction;
use crate::{Error, Result};
use symbolica::prelude::*;

pub(super) type Chains = Vec<Vec<Vec<Rational>>>;

fn identity(n: usize) -> QMatrix {
    (0..n)
        .map(|i| (0..n).map(|j| Rational::from(i64::from(i == j))).collect())
        .collect()
}

fn is_zero(a: &[Vec<Rational>]) -> bool {
    a.iter().flatten().all(Rational::is_zero)
}

/// The coefficient of `x^k` of `f`, as [`super::laurent`] gives its atom.
pub(super) fn laurent(f: &Fraction, k: i64) -> Rational {
    Rational::try_from(super::laurent(f, k).as_view()).expect("a rational coefficient")
}

pub(super) fn coefficients(fractions: &[Vec<Fraction>], k: i64) -> QMatrix {
    fractions
        .iter()
        .map(|row| row.iter().map(|f| laurent(f, k)).collect())
        .collect()
}

/// [`super::leading_of`] on rational numbers.
pub(super) fn leading(fractions: &[Vec<Fraction>]) -> (i64, QMatrix) {
    let n = fractions.len();
    let order = fractions.iter().flatten().map(super::order_of).min().unwrap();
    if order >= -1 {
        return (order, identity(n));
    }
    (order, coefficients(fractions, order))
}

pub(super) fn rank(a: &[Vec<Rational>]) -> usize {
    q::rref(a.to_vec()).1.len()
}

/// [`super::square_zero_chains`] on rational numbers.
fn square_zero_chains(a: &[Vec<Rational>]) -> Chains {
    let n = a.len();
    let mut chains = Vec::new();
    for j in q::rref(a.to_vec()).1 {
        let image = a.iter().map(|row| row[j].clone()).collect();
        let coordinate = (0..n).map(|i| Rational::from(i64::from(i == j))).collect();
        chains.push(vec![image, coordinate]);
    }
    let kernel = q::nullspace(a.to_vec());
    let occupied = 2 * chains.len();
    let vectors = chains.iter().flatten().chain(&kernel).collect::<Vec<_>>();
    let columns = (0..n)
        .map(|i| vectors.iter().map(|v| v[i].clone()).collect())
        .collect();
    for column in q::rref(columns).1.into_iter().skip(occupied) {
        chains.push(vec![kernel[column - occupied].clone()]);
    }
    chains
}

/// [`super::nilpotent_chains`] on rational numbers.
pub(super) fn nilpotent_chains(a: &[Vec<Rational>]) -> Result<Chains> {
    let n = a.len();
    if n == 0 {
        return Ok(Vec::new());
    }
    let mut powers = vec![identity(n)];
    let mut nilpotency_index = None;
    for k in 1..=n {
        powers.push(q::matmul(&powers[k - 1], a));
        if is_zero(&powers[k]) {
            nilpotency_index = Some(k);
            break;
        }
    }
    let Some(nilpotency_index) = nilpotency_index else {
        return Err(Error::Unsupported(
            "irreducible irregular singularity has nonnilpotent leading matrix".into(),
        ));
    };
    // Every entry is a real rational number, which the atom path checks
    // before it takes the square-zero chains.
    if nilpotency_index == 2 {
        return Ok(square_zero_chains(&powers[1]));
    }
    let mut basis: QMatrix = Vec::new();
    let mut chains = Vec::new();
    for length in (1..=nilpotency_index).rev() {
        for vector in q::nullspace(powers[length].clone()) {
            let chain = (0..length)
                .rev()
                .map(|k| q::apply(&powers[k], &vector))
                .collect::<Vec<_>>();
            let mut trial = basis.clone();
            trial.extend(chain.iter().cloned());
            if rank(&trial) == basis.len() + length {
                basis = trial;
                chains.push(chain);
                if basis.len() == n {
                    return Ok(chains);
                }
            }
        }
    }
    if basis.len() != n {
        return Err(Error::Numerical(
            "nilpotent Jordan chains do not span the system".into(),
        ));
    }
    Ok(chains)
}

/// [`super::jordan_of`] on rational numbers.
pub(super) fn jordan_of(chains: &Chains, n: usize) -> (QMatrix, Vec<usize>) {
    let vectors = chains.iter().flatten().collect::<Vec<_>>();
    let jordan = (0..n)
        .map(|i| vectors.iter().map(|v| v[i].clone()).collect())
        .collect::<QMatrix>();
    let mut offset = 0;
    let starts = chains
        .iter()
        .map(|c| {
            let start = offset;
            offset += c.len();
            start
        })
        .collect();
    (jordan, starts)
}

/// The exact inverse by Gauss-Jordan elimination over `Q`; a singular
/// matrix takes [`super::inverse`] of its atoms for the error.
pub(super) fn inverse(a: &[Vec<Rational>]) -> Result<QMatrix> {
    let n = a.len();
    let augmented = a
        .iter()
        .enumerate()
        .map(|(i, row)| {
            row.iter()
                .cloned()
                .chain((0..n).map(|j| Rational::from(i64::from(i == j))))
                .collect()
        })
        .collect::<QMatrix>();
    if n > 0 && a.iter().all(|row| row.len() == n) {
        let (rows, pivots) = q::rref(augmented);
        if pivots.len() == n && pivots.iter().enumerate().all(|(i, &p)| p == i) {
            return Ok(rows.into_iter().map(|row| row[n..].to_vec()).collect());
        }
    }
    super::inverse(&q::write(a)).map(|inverse| q::read(&inverse).expect("rational inverse"))
}

/// [`super::chain_projector`] on rational numbers.
pub(super) fn chain_projector(
    jordan: &[Vec<Rational>],
    inverse: &[Vec<Rational>],
    starts: &[usize],
    mask: usize,
) -> QMatrix {
    let n = jordan.len();
    let chosen = starts
        .iter()
        .enumerate()
        .filter_map(|(k, &j)| (mask & (1 << k) != 0).then_some(j))
        .collect::<Vec<_>>();
    (0..n)
        .map(|i| {
            (0..n)
                .map(|j| {
                    chosen.iter().fold(Rational::zero(), |s, &k| {
                        &s + &(&jordan[i][k] * &inverse[k][j])
                    })
                })
                .collect()
        })
        .collect()
}

/// [`super::refined_projector`] on rational numbers.
pub(super) fn refined_projector(chains: &Chains, subleading: &[Vec<Rational>]) -> Result<QMatrix> {
    let n = subleading.len();
    let m = chains.len();
    let lengths = chains.iter().map(Vec::len).collect::<Vec<_>>();
    let r = lengths.iter().filter(|&&length| length > 1).count();
    let (jordan, starts) = jordan_of(chains, n);
    let inverse = self::inverse(&jordan)?;
    // projector_l0: selected inverse rows, the subleading matrix and the
    // first chain vectors.
    let left = chains
        .iter()
        .zip(&starts)
        .map(|(chain, &start)| inverse[start + chain.len() - 1].clone())
        .collect::<Vec<_>>();
    let right = (0..n)
        .map(|i| chains.iter().map(|chain| chain[0][i].clone()).collect())
        .collect::<QMatrix>();
    let mut l0 = q::matmul(&q::matmul(&left, subleading), &right);
    let mut delta = vec![vec![Rational::zero(); m]; m];
    let mut selected = Vec::new();
    loop {
        let rows = (0..m).filter(|i| !selected.contains(i)).collect::<Vec<_>>();
        let mut choice = None;
        for &column in &rows {
            let prefix = rows
                .iter()
                .map(|&i| l0[i][..=column].to_vec())
                .collect::<Vec<_>>();
            if let Some(vector) = q::nullspace(prefix)
                .into_iter()
                .find(|v| !v[column].is_zero())
            {
                choice = Some((column, vector));
                break;
            }
        }
        let Some((column, vector)) = choice else {
            return Err(Error::Unsupported(
                "Moser projector has no dependent column; singularity may be irreducibly irregular"
                    .into(),
            ));
        };
        let mut right = identity(m);
        let mut left = identity(m);
        let mut d0 = vec![vec![Rational::zero(); m]; m];
        for j in 0..column {
            d0[j][column] = &vector[j] / &vector[column];
            right[j][column] = d0[j][column].clone();
            if lengths[j] == lengths[column] {
                left[j][column] = -d0[j][column].clone();
            }
        }
        l0 = q::matmul(&q::matmul(&left, &l0), &right);
        let product = q::matmul(&delta, &d0);
        for i in 0..m {
            for j in 0..m {
                delta[i][j] = &(&delta[i][j] + &d0[i][j]) + &product[i][j];
            }
        }
        selected.push(column);
        if column < r {
            break;
        }
        if selected.len() == m {
            return Err(Error::Unsupported(
                "Moser projector contains no nontrivial Jordan chain".into(),
            ));
        }
    }
    let mut mixing = identity(n);
    for i in 0..m {
        for j in i + 1..m {
            for k in 0..lengths[j] {
                mixing[starts[i] + k][starts[j] + k] = delta[i][j].clone();
            }
        }
    }
    let basis = q::matmul(&jordan, &mixing);
    let inverse = self::inverse(&basis)?;
    Ok((0..n)
        .map(|i| {
            (0..n)
                .map(|j| {
                    selected.iter().fold(Rational::zero(), |sum, &k| {
                        &sum + &(&basis[i][starts[k]] * &inverse[starts[k]][j])
                    })
                })
                .collect()
        })
        .collect())
}

/// The largest size in decimal digits of the rational numbers `values`, for traces.
#[cfg_attr(not(test), allow(dead_code))]
pub(super) fn bits<'a>(values: impl Iterator<Item = &'a Rational>) -> u64 {
    values
        .map(|q| (q.numerator().to_string().len() + q.denominator().to_string().len()) as u64)
        .max()
        .unwrap_or(0)
}

/// Sizes of the fractions `a` and of their leading coefficient, for traces.
#[cfg_attr(not(test), allow(dead_code))]
pub(super) fn sizes(a: &[Vec<Fraction>], leading: &[Vec<Rational>]) -> String {
    let (mut degree, mut terms, mut coefficient) = (0usize, 0usize, 0u64);
    for f in a.iter().flatten() {
        for p in [&f.numerator, &f.denominator] {
            degree = degree.max(p.degree(0) as usize);
            terms += p.nterms();
            for c in &p.coefficients {
                coefficient = coefficient.max(c.to_string().len() as u64);
            }
        }
    }
    format!(
        "fraction degree {degree}, {terms} terms, {coefficient} coefficient digits, leading {} digits",
        bits(leading.iter().flatten())
    )
}
