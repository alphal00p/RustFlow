//! The source defect of a matched, truncated Frobenius solution.
//!
//! A truncated series can agree with a longer truncation and still miss the
//! solution: a gap series has no terms between the retained order and a
//! large omitted power, so comparing truncations sees nothing. The exact
//! source rows `D_i(z) theta y_i = sum_j M_ij(z) y_j` (`theta = z d/dz`, in
//! the expansion's local coordinate) see every omitted power. For the
//! matched solution `y = sum_c const_c z^lambda_c sum_{k,l} a_{c,k,l} z^k
//! log(z)^l`, the defect `rho = D theta y - M y` is, per exponent class, a
//! polynomial in `z` and `log z`: its powers beyond the retained order are
//! exactly the omitted ones, computed from the top coefficients alone.
//!
//! The check bounds, per row, the defect at the matching point by its
//! evaluated value plus a no-cancellation majorant of every omitted power,
//! `|z^lambda| sum |rho_{m,l}| |z|^m |log z|^l`, which also bounds it on the
//! whole circle `|z| = |z_*|`. It must stay below the tolerance times the
//! scale of the row's terms, `|D|(|z|) (|theta y| + |y|) + sum_j |M_ij|(|z|)
//! |y_j|`, all as majorants.
use super::{C, Error, FrobeniusBasis, Precision, Result};
use crate::ode::PolynomialRow;
use symbolica::domains::float::Float;
use symbolica::prelude::*;

/// Polynomial rows `D_i(z) theta y_i = sum_j M_ij(z) y_j` in the local
/// coordinate `z` of an expansion, coefficients lowest degree first.
#[derive(Clone, Debug)]
pub(crate) struct DefectRows {
    derivative: Vec<Vec<C>>,
    entries: Vec<Vec<(usize, Vec<C>)>>,
}

impl DefectRows {
    /// Rows of `D(x) y' = N(x) y` about `x = 0`: `D theta y = x N y`.
    pub(crate) fn at_origin(p: Precision, rows: &[PolynomialRow]) -> Self {
        Self {
            derivative: rows.iter().map(|r| r.denominator.clone()).collect(),
            entries: rows
                .iter()
                .map(|r| {
                    r.entries
                        .iter()
                        .map(|(j, n)| {
                            let mut shifted = vec![p.zero()];
                            shifted.extend(n.iter().cloned());
                            (*j, shifted)
                        })
                        .collect()
                })
                .collect(),
        }
    }

    /// Rows of `D(x) y' = N(x) y` about `x = infinity` in `u = 1/x`:
    /// with `delta` the row's degree, `-u^delta D(1/u) theta_u y =
    /// u^(delta-1) N(1/u) y`.
    pub(crate) fn at_infinity(p: Precision, rows: &[PolynomialRow]) -> Self {
        let mut derivative = Vec::with_capacity(rows.len());
        let mut entries = Vec::with_capacity(rows.len());
        for row in rows {
            let delta = row
                .entries
                .iter()
                .map(|(_, n)| n.len())
                .max()
                .unwrap_or(0)
                .max(row.denominator.len().saturating_sub(1));
            let mut d = vec![p.zero(); delta + 1];
            for (s, c) in row.denominator.iter().enumerate() {
                d[delta - s] = p.sub(&p.zero(), c);
            }
            derivative.push(d);
            entries.push(
                row.entries
                    .iter()
                    .map(|(j, n)| {
                        let mut m = vec![p.zero(); delta];
                        for (s, c) in n.iter().enumerate() {
                            m[delta - 1 - s] = c.clone();
                        }
                        (*j, m)
                    })
                    .collect(),
            );
        }
        Self {
            derivative,
            entries,
        }
    }

    fn rows(&self) -> usize {
        self.derivative.len()
    }
}

fn horner(p: Precision, coefficients: &[C], z: &C) -> C {
    coefficients
        .iter()
        .rev()
        .fold(p.zero(), |v, c| p.add(&p.mul(&v, z), c))
}

fn majorant(p: Precision, coefficients: &[C], r: &Float) -> Float {
    coefficients
        .iter()
        .rev()
        .fold(p.real(0), |v, c| v * r + p.norm(c))
}

/// One exponent class of the matched solution: `sum_c const_c a_c` as
/// `[power][log][component]`, and the same for `theta`.
struct Class {
    lambda: C,
    values: Vec<Vec<Vec<C>>>,
    theta: Vec<Vec<Vec<C>>>,
}

fn classes(
    basis: &FrobeniusBasis,
    parameters: &ahash::HashMap<Atom, C>,
    constants: &[C],
) -> Result<Vec<Class>> {
    let p = basis.precision;
    let n = basis.columns.len();
    let mut out: Vec<(Atom, Class)> = Vec::new();
    for (column, constant) in basis.columns.iter().zip(constants) {
        if *constant == p.zero() {
            continue;
        }
        let index = match out.iter().position(|(e, _)| *e == column.exponent) {
            Some(index) => index,
            None => {
                out.push((
                    column.exponent.clone(),
                    Class {
                        lambda: p.eval(&column.exponent, parameters)?,
                        values: Vec::new(),
                        theta: Vec::new(),
                    },
                ));
                out.len() - 1
            }
        };
        let values = &mut out[index].1.values;
        if values.len() < column.coefficients.len() {
            values.resize_with(column.coefficients.len(), Vec::new);
        }
        for (k, logs) in column.coefficients.iter().enumerate() {
            if values[k].len() < logs.len() {
                values[k].resize_with(logs.len(), || vec![p.zero(); n]);
            }
            for (l, row) in logs.iter().enumerate() {
                for (i, a) in row.iter().enumerate() {
                    values[k][l][i] = p.add(&values[k][l][i], &p.mul(constant, a));
                }
            }
        }
    }
    Ok(out
        .into_iter()
        .map(|(_, mut class)| {
            // theta(z^(lambda+k) log^l) = (lambda+k) z^.. log^l + l z^.. log^(l-1).
            class.theta = class
                .values
                .iter()
                .enumerate()
                .map(|(k, logs)| {
                    let shift = p.add(&class.lambda, &p.i(k as i64));
                    (0..logs.len())
                        .map(|l| {
                            (0..n)
                                .map(|i| {
                                    let mut v = p.mul(&shift, &logs[l][i]);
                                    if let Some(next) = logs.get(l + 1) {
                                        v = p.add(&v, &p.scale(&next[i], (l + 1) as i64, 1));
                                    }
                                    v
                                })
                                .collect()
                        })
                        .collect()
                })
                .collect();
            class
        })
        .collect())
}

/// `log10` of the largest per-row ratio of the matched solution's source
/// defect at `z` to `tolerance` times the row's term scale; at most zero
/// passes.
pub(crate) fn defect_deficit(
    rows: &DefectRows,
    basis: &FrobeniusBasis,
    parameters: &ahash::HashMap<Atom, C>,
    constants: &[C],
    z: &C,
    tolerance: &Float,
) -> Result<f64> {
    let p = basis.precision;
    let n = basis.columns.len();
    if rows.rows() != n || constants.len() != n {
        return Err(Error::InvalidInput("source defect dimensions".into()));
    }
    if !p.finite(z) || *z == p.zero() {
        return Err(Error::InvalidInput(
            "source defect at a nonzero matching point".into(),
        ));
    }
    let log = p.log(z);
    let r = p.norm(z);
    let lr = p.norm(&log);
    let classes = classes(basis, parameters, constants)?;
    let mut y = vec![p.zero(); n];
    let mut theta = vec![p.zero(); n];
    let mut y_major = vec![p.real(0); n];
    let mut theta_major = vec![p.real(0); n];
    let mut omitted = vec![p.real(0); n];
    for class in &classes {
        let prefactor = p.exp(&p.mul(&class.lambda, &log));
        let weight = p.norm(&prefactor);
        // Point values and majorants of y and theta y.
        let mut zk = p.i(1);
        let mut rk = p.real(1);
        for (k, logs) in class.values.iter().enumerate() {
            let mut ll = p.i(1);
            let mut lrl = p.real(1);
            for l in 0..logs.len() {
                let factor = p.mul(&zk, &ll);
                let size = rk.clone() * &lrl;
                for i in 0..n {
                    y[i] = p.add(&y[i], &p.mul(&p.mul(&prefactor, &factor), &logs[l][i]));
                    theta[i] = p.add(
                        &theta[i],
                        &p.mul(&p.mul(&prefactor, &factor), &class.theta[k][l][i]),
                    );
                    y_major[i] += size.clone() * p.norm(&logs[l][i]) * &weight;
                    theta_major[i] += size.clone() * p.norm(&class.theta[k][l][i]) * &weight;
                }
                ll = p.mul(&ll, &log);
                lrl *= &lr;
            }
            zk = p.mul(&zk, z);
            rk *= &r;
        }
        // Omitted powers m > K, from the top coefficients only.
        let top = class.values.len();
        let logs = class.values.iter().map(Vec::len).max().unwrap_or(0);
        let get = |a: &Vec<Vec<Vec<C>>>, k: usize, l: usize, i: usize| -> Option<C> {
            a.get(k)
                .and_then(|logs| logs.get(l))
                .map(|row| row[i].clone())
        };
        for i in 0..n {
            let width = rows.entries[i]
                .iter()
                .map(|(_, m)| m.len())
                .chain(std::iter::once(rows.derivative[i].len()))
                .max()
                .unwrap_or(0);
            let mut size = weight.clone();
            for _ in 0..top {
                size *= &r;
            }
            for m in top..top + width.saturating_sub(1) {
                let mut lrl = p.real(1);
                for l in 0..logs {
                    let mut rho = p.zero();
                    for (s, d) in rows.derivative[i].iter().enumerate() {
                        if s <= m
                            && let Some(b) = get(&class.theta, m - s, l, i)
                        {
                            rho = p.add(&rho, &p.mul(d, &b));
                        }
                    }
                    for (j, entry) in &rows.entries[i] {
                        for (s, c) in entry.iter().enumerate() {
                            if s <= m
                                && let Some(a) = get(&class.values, m - s, l, *j)
                            {
                                rho = p.sub(&rho, &p.mul(c, &a));
                            }
                        }
                    }
                    omitted[i] += p.norm(&rho) * &size * &lrl;
                    lrl *= &lr;
                }
                size *= &r;
            }
        }
    }
    let mut worst = f64::NEG_INFINITY;
    for i in 0..n {
        let mut residual = p.mul(&horner(p, &rows.derivative[i], z), &theta[i]);
        let mut scale =
            majorant(p, &rows.derivative[i], &r) * (theta_major[i].clone() + &y_major[i]);
        for (j, entry) in &rows.entries[i] {
            residual = p.sub(&residual, &p.mul(&horner(p, entry, z), &y[*j]));
            scale += majorant(p, entry, &r) * &y_major[*j];
        }
        let defect = p.norm(&residual) + &omitted[i];
        if defect == p.real(0) {
            continue;
        }
        let ratio = (defect / (tolerance.clone() * scale)).to_f64();
        worst = worst.max(if ratio.is_finite() && ratio > 0.0 {
            ratio.log10()
        } else {
            f64::INFINITY
        });
    }
    Ok(worst)
}
