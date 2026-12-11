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
//! `|z^lambda| sum |rho_{m,l}| |z|^m |log z|^l`. The majorant uses the
//! whole-circle bounds `|z^lambda| <= |z|^Re(lambda) e^(pi |Im lambda|)` and
//! `|log z| <= |ln |z|| + pi`, so it bounds the omitted powers anywhere on
//! `|z| = |z_*|`.
//!
//! The defect must stay below the tolerance times the solution's own scale
//! in that row, `|D_i(z)| max_j max(|y_j(z)|, |theta y_j(z)|)`: the size of
//! `D_i theta y_i` a solution of this size has. It is never measured against
//! the uncancelled terms `|M_ij| |y_j|`, which a cancelling coupling such as
//! `H z (b - c)` with `H = 10^60` would inflate until an omitted unit term
//! looked negligible. A row that fails only because its evaluated residual
//! is within the rounding of those terms, with its omitted powers in
//! tolerance, asks for more arithmetic precision instead.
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

    pub(crate) fn rows(&self) -> usize {
        self.derivative.len()
    }

    /// The number of highest orders of a solution its omitted powers read:
    /// the widest row's length less one.
    pub(crate) fn top_orders(&self) -> usize {
        self.derivative
            .iter()
            .map(Vec::len)
            .chain(self.entries.iter().flatten().map(|(_, m)| m.len()))
            .max()
            .unwrap_or(0)
            .saturating_sub(1)
    }

    /// [`Self::top_orders`] of [`Self::at_origin`] for `rows`.
    pub(crate) fn top_orders_at_origin(rows: &[PolynomialRow]) -> usize {
        rows.iter()
            .flat_map(|r| {
                r.entries
                    .iter()
                    .map(|(_, n)| n.len() + 1)
                    .chain(std::iter::once(r.denominator.len()))
            })
            .max()
            .unwrap_or(0)
            .saturating_sub(1)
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

/// `log10(numerator / denominator)` evaluated in MPFR, so a ratio far
/// outside the `f64` range (`10^-600`, say) keeps its sign instead of
/// rounding to zero or infinity: `-inf` for a zero numerator, `+inf` for a
/// zero or nonfinite denominator. Its sign agrees with the MPFR comparison
/// of the operands.
pub(crate) fn log10_ratio(numerator: &Float, denominator: &Float) -> f64 {
    let zero = Float::with_val(numerator.prec().max(53), 0);
    if *numerator == zero {
        return f64::NEG_INFINITY;
    }
    if !denominator.is_finite() || *denominator == zero || !numerator.is_finite() {
        return f64::INFINITY;
    }
    let bits = numerator.prec().max(denominator.prec()).max(64);
    let ratio = numerator.clone() / denominator.clone();
    let digits = (ratio.log() / Float::with_val(bits, 10).log()).to_f64();
    // Keep the sign of the exact comparison where `log10` rounds to zero.
    if numerator > denominator {
        digits.max(f64::MIN_POSITIVE)
    } else {
        digits.min(0.0)
    }
}

/// `x` enlarged past the rounding of a few operations at `p`, so a
/// majorant built from nearest-rounded MPFR values stays an upper bound.
fn round_up(p: Precision, x: Float) -> Float {
    let epsilon = p.powi(&p.i(2), 8 - i64::from(p.bits)).re;
    x * (p.real(1) + epsilon)
}

/// `log10` of the largest per-row ratio of the matched solution's source
/// defect at `z` to `tolerance` times the row's solution scale; at most
/// zero passes. A failure caused only by the rounding of the evaluated
/// residual is `Error::InsufficientPrecision`.
pub(crate) fn defect_deficit(
    rows: &DefectRows,
    basis: &FrobeniusBasis,
    parameters: &ahash::HashMap<Atom, C>,
    constants: &[C],
    z: &C,
    tolerance: &Float,
) -> Result<f64> {
    Ok(defect_report(rows, basis, parameters, constants, z, tolerance)?.deficit()?)
}

/// Per-row parts of a source-defect check.
#[derive(Clone, Debug)]
pub(crate) struct DefectRow {
    /// `|D theta y - M y|` evaluated at the point.
    pub(crate) residual: Float,
    /// Whole-circle majorant of the omitted powers.
    pub(crate) omitted: Float,
    /// `tolerance |D_i(z)| max_j max(|y_j|, |theta y_j|)`.
    pub(crate) budget: Float,
    /// Rounding bound of the evaluated residual: the unit roundoff times
    /// the operation count times the row's uncancelled term majorant.
    pub(crate) noise: Float,
}

/// A source-defect check at one point.
#[derive(Clone, Debug)]
pub(crate) struct DefectReport {
    pub(crate) bits: u32,
    pub(crate) rows: Vec<DefectRow>,
}

impl DefectReport {
    /// `log10` of the largest `(residual + omitted) / budget`, compared in
    /// MPFR; or `InsufficientPrecision` if every failing row has its
    /// omitted powers within budget and a residual the rounding explains.
    pub(crate) fn deficit(&self) -> Result<f64> {
        let mut worst = f64::NEG_INFINITY;
        let mut limited = true;
        let mut needed = 0f64;
        for row in &self.rows {
            let defect = row.residual.clone() + &row.omitted;
            let deficit = log10_ratio(&defect, &row.budget);
            worst = worst.max(deficit);
            if defect <= row.budget {
                continue;
            }
            if row.omitted <= row.budget && row.residual <= row.noise {
                needed = needed.max(log10_ratio(&row.noise, &row.budget));
            } else {
                limited = false;
            }
        }
        if worst > 0.0 && limited {
            let digits = needed.max(0.0) + 8.0;
            let extra = (digits * std::f64::consts::LOG2_10).ceil();
            let extra = if extra.is_finite() && extra < f64::from(u32::MAX) {
                extra as u32
            } else {
                u32::MAX
            };
            return Err(Error::InsufficientPrecision {
                minimum_bits: self.bits.saturating_add(extra.max(64)),
                context: format!(
                    "the matched source defect is within rounding of its cancelling terms, {worst:.1} digits above the solution's tolerance"
                ),
            });
        }
        Ok(worst)
    }
}

/// The parts of [`defect_deficit`] row by row.
pub(crate) fn defect_report(
    rows: &DefectRows,
    basis: &FrobeniusBasis,
    parameters: &ahash::HashMap<Atom, C>,
    constants: &[C],
    z: &C,
    tolerance: &Float,
) -> Result<DefectReport> {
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
    let lr = circle_log_bound(p, &r);
    let classes = classes(basis, parameters, constants)?;
    let mut y = vec![p.zero(); n];
    let mut theta = vec![p.zero(); n];
    let mut y_major = vec![p.real(0); n];
    let mut theta_major = vec![p.real(0); n];
    let mut omitted = vec![p.real(0); n];
    let mut operations = 0usize;
    for class in &classes {
        let prefactor = p.exp(&p.mul(&class.lambda, &log));
        let weight = circle_power_bound(p, &class.lambda, &r);
        // Point values and majorants of y and theta y.
        let mut zk = p.i(1);
        let mut rk = p.real(1);
        for (k, logs) in class.values.iter().enumerate() {
            let mut ll = p.i(1);
            let mut lrl = p.real(1);
            for l in 0..logs.len() {
                operations += 1;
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
        let top = class.values.len();
        let logs = class.values.iter().map(Vec::len).max().unwrap_or(0);
        omitted_powers(
            p,
            rows,
            &class.values,
            &class.theta,
            0,
            top,
            logs,
            &weight,
            &r,
            &lr,
            &mut omitted,
        );
    }
    Ok(defect_rows(
        p,
        rows,
        z,
        &r,
        &y,
        &theta,
        &y_major,
        &theta_major,
        omitted,
        operations,
        tolerance,
    ))
}

/// `|log z| <= |ln r| + pi` anywhere on the circle `|z| = r`, rounded up.
pub(crate) fn circle_log_bound(p: Precision, r: &Float) -> Float {
    let pi = p.log(&p.i(-1)).im.norm();
    round_up(p, p.norm(&p.log(&C::new(r.clone(), p.real(0)))) + &pi)
}

/// `|z^lambda| <= r^Re(lambda) e^(pi |Im lambda|)` on the circle `|z| = r`,
/// rounded up.
pub(crate) fn circle_power_bound(p: Precision, lambda: &C, r: &Float) -> Float {
    let pi = p.log(&p.i(-1)).im.norm();
    round_up(
        p,
        p.norm(&p.exp(&C::new(
            lambda.re.clone() * p.log(&C::new(r.clone(), p.real(0))).re
                + lambda.im.clone().norm() * &pi,
            p.real(0),
        ))),
    )
}

/// The whole-circle majorant of the omitted powers `m > top` of one
/// exponent class, added row by row to `omitted`. `values` and `theta`
/// hold the class's orders `start..top`; the rows read orders down to
/// `top - top_orders` only, which `start` must not exceed.
#[allow(clippy::too_many_arguments)]
pub(crate) fn omitted_powers(
    p: Precision,
    rows: &DefectRows,
    values: &[Vec<Vec<C>>],
    theta: &[Vec<Vec<C>>],
    start: usize,
    top: usize,
    logs: usize,
    weight: &Float,
    r: &Float,
    lr: &Float,
    omitted: &mut [Float],
) {
    let n = omitted.len();
    let get = |a: &[Vec<Vec<C>>], k: usize, l: usize, i: usize| -> Option<C> {
        debug_assert!(k >= start, "an omitted power reads below the kept orders");
        a.get(k.checked_sub(start)?)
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
            size *= r;
        }
        for m in top..top + width.saturating_sub(1) {
            let mut lrl = p.real(1);
            for l in 0..logs {
                let mut rho = p.zero();
                for (s, d) in rows.derivative[i].iter().enumerate() {
                    if s <= m
                        && let Some(b) = get(theta, m - s, l, i)
                    {
                        rho = p.add(&rho, &p.mul(d, &b));
                    }
                }
                for (j, entry) in &rows.entries[i] {
                    for (s, c) in entry.iter().enumerate() {
                        if s <= m
                            && let Some(a) = get(values, m - s, l, *j)
                        {
                            rho = p.sub(&rho, &p.mul(c, &a));
                        }
                    }
                }
                omitted[i] += p.norm(&rho) * &size * &lrl;
                lrl *= lr;
            }
            size *= r;
        }
    }
}

/// The rows of a defect report from the evaluated solution `y`, its
/// `theta`, their majorants and the omitted powers.
#[allow(clippy::too_many_arguments)]
pub(crate) fn defect_rows(
    p: Precision,
    rows: &DefectRows,
    z: &C,
    r: &Float,
    y: &[C],
    theta: &[C],
    y_major: &[Float],
    theta_major: &[Float],
    omitted: Vec<Float>,
    operations: usize,
    tolerance: &Float,
) -> DefectReport {
    let n = y.len();
    // The solution's own scale: the largest component of y or theta y.
    let mut solution = p.real(0);
    for v in y.iter().chain(theta) {
        let size = p.norm(v);
        if size > solution {
            solution = size;
        }
    }
    let width = rows
        .derivative
        .iter()
        .map(Vec::len)
        .chain(rows.entries.iter().flatten().map(|(_, m)| m.len()))
        .max()
        .unwrap_or(0);
    // Unit roundoff times a generous operation count of one residual.
    let roundoff =
        p.powi(&p.i(2), 1 - i64::from(p.bits)).re * p.real((operations + width + n + 8) as i64);
    let mut out = Vec::with_capacity(n);
    for (i, omitted) in omitted.into_iter().enumerate() {
        let derivative = horner(p, &rows.derivative[i], z);
        let mut residual = p.mul(&derivative, &theta[i]);
        let mut terms =
            majorant(p, &rows.derivative[i], r) * (theta_major[i].clone() + &y_major[i]);
        for (j, entry) in &rows.entries[i] {
            residual = p.sub(&residual, &p.mul(&horner(p, entry, z), &y[*j]));
            terms += majorant(p, entry, r) * &y_major[*j];
        }
        out.push(DefectRow {
            residual: p.norm(&residual),
            omitted,
            budget: tolerance.clone() * p.norm(&derivative) * &solution,
            noise: roundoff.clone() * terms,
        });
    }
    DefectReport {
        bits: p.bits,
        rows: out,
    }
}

/// One exponent class of a streamed solution: the class's highest orders
/// `start..` combined with the constants as [`classes`] combines them, the
/// logarithm count of the whole class, its operation count in
/// [`defect_report`], and the first of its parts.
pub(crate) struct WindowClass {
    pub(crate) first: usize,
    pub(crate) start: usize,
    pub(crate) values: Vec<Vec<Vec<C>>>,
    pub(crate) theta: Vec<Vec<Vec<C>>>,
    pub(crate) logs: usize,
    pub(crate) operations: usize,
}

/// The classes of the nonzero-constant columns `parts`, each given as
/// `(column, constant, lambda, logarithms per order, highest orders)`,
/// for columns of `length` orders.
pub(crate) fn streamed_classes(
    p: Precision,
    n: usize,
    exponents: &[Atom],
    parts: &[(usize, &C, &C, &Vec<usize>, &std::collections::VecDeque<Vec<Vec<C>>>)],
    length: usize,
) -> Vec<WindowClass> {
    let mut out: Vec<(&Atom, &C, Vec<usize>, WindowClass)> = Vec::new();
    for (index, (column, constant, lambda, logs, top)) in parts.iter().enumerate() {
        let exponent = &exponents[*column];
        let class = match out.iter().position(|(e, ..)| *e == exponent) {
            Some(class) => class,
            None => {
                out.push((
                    exponent,
                    *lambda,
                    vec![0; length],
                    WindowClass {
                        first: index,
                        start: length.saturating_sub(top.len()),
                        values: vec![Vec::new(); top.len()],
                        theta: Vec::new(),
                        logs: 0,
                        operations: 0,
                    },
                ));
                out.len() - 1
            }
        };
        let (_, _, counts, class) = &mut out[class];
        for (count, &logs) in counts.iter_mut().zip(logs.iter()) {
            *count = (*count).max(logs);
        }
        for (values, rows) in class.values.iter_mut().zip(top.iter()) {
            if values.len() < rows.len() {
                values.resize_with(rows.len(), || vec![p.zero(); n]);
            }
            for (l, row) in rows.iter().enumerate() {
                for (i, a) in row.iter().enumerate() {
                    values[l][i] = p.add(&values[l][i], &p.mul(constant, a));
                }
            }
        }
    }
    out.into_iter()
        .map(|(_, lambda, counts, mut class)| {
            class.logs = counts.iter().copied().max().unwrap_or(0);
            class.operations = counts.iter().sum();
            class.theta = class
                .values
                .iter()
                .enumerate()
                .map(|(offset, logs)| {
                    let shift = p.add(lambda, &p.i((class.start + offset) as i64));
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
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::DifferentialSystem;

    fn atom(text: &str) -> Atom {
        Atom::parse(
            &text.replace("eta", "defect_tests::eta"),
            "defect_tests",
            Default::default(),
        )
        .unwrap()
    }

    /// `theta a = 8 H z (b - c) + K (8 z)^K b`, `theta b = theta c = 0` with
    /// `H = 10^60` and `K = 128`: for `a(0) = b = c = 1` the solution is
    /// `a = 1 + (8 z)^128`, a unit omitted term at `z = 1/8` that orders 80
    /// and 96 both truncate to `a = 1`. The uncancelled coupling terms
    /// `|8 H z| (|b| + |c|) = 2 H` would make it look like 10^-59 of the
    /// row; against the solution's own scale it is 22 digits beyond a
    /// 10^-20 tolerance, at `eta = 0` and at `eta = infinity` alike.
    #[test]
    fn a_cancelling_coupling_never_hides_an_omitted_unit_term() -> Result<()> {
        let p = Precision::decimal(120)?;
        let eta = symbol!("defect_tests::eta");
        let eps = symbol!("defect_tests::eps");
        let parameters =
            ahash::HashMap::from_iter([(Atom::var(eps), p.rational(&Rational::from((1, 160000))))]);
        let context = crate::RunContext::default();
        let zero = || vec![atom("0"), atom("0"), atom("0")];
        // At eta = 0, a' = 8 H (b - c) + K 8^K eta^(K-1) b.
        let origin = DifferentialSystem {
            variable: eta,
            matrix: vec![
                vec![
                    atom("0"),
                    atom("8*10^60 + 128*8^128*eta^127"),
                    atom("-8*10^60"),
                ],
                zero(),
                zero(),
            ],
        };
        // In u = 1/eta (theta_u = -theta_eta) the same row:
        // a' = -8 H (b - c) / eta^2 - K 8^K b / eta^(K+1).
        let infinity = DifferentialSystem {
            variable: eta,
            matrix: vec![
                vec![
                    atom("0"),
                    atom("-8*10^60/eta^2 - 128*8^128/eta^129"),
                    atom("8*10^60/eta^2"),
                ],
                zero(),
                zero(),
            ],
        };
        let ones = [p.i(1), p.i(1), p.i(1)];
        let tolerance = p.tolerance(20);
        let z = C::new(p.real(1) / 8, p.real(0));
        let origin_rows =
            DefectRows::at_origin(p, &origin.compile(p, &parameters)?.polynomial_rows);
        let infinity_rows =
            DefectRows::at_infinity(p, &infinity.compile(p, &parameters)?.polynomial_rows);
        let origin_prepared = origin.prepare_frobenius(&context)?;
        let infinity_prepared = infinity
            .invert_variable(symbol!("defect_tests::u"))
            .prepare_frobenius(&context)?;
        for order in [80, 96] {
            for (rows, prepared) in [
                (&origin_rows, &origin_prepared),
                (&infinity_rows, &infinity_prepared),
            ] {
                let basis = prepared.evaluate(p, &parameters, order, &context)?;
                // The truncated solution is a = b = c = 1 at z.
                let constants = basis.match_values(&z, &ones, &parameters)?;
                let report = defect_report(rows, &basis, &parameters, &constants, &z, &tolerance)?;
                let row = &report.rows[0];
                // The residual is the omitted K (8z)^K = 128 ...
                assert!(row.residual > p.real(100), "{row:?}");
                assert!(row.omitted > p.real(100), "{row:?}");
                // ... against a budget of the solution's own size.
                assert!(row.budget < tolerance.clone() * 2, "{row:?}");
                // Not a precision limit: an accuracy failure by 22 digits.
                let deficit = report.deficit()?;
                assert!(deficit > 21.0, "order {order}: {deficit}");
                assert_eq!(
                    defect_deficit(rows, &basis, &parameters, &constants, &z, &tolerance)?,
                    deficit
                );
            }
        }
        Ok(())
    }

    /// The omitted-power majorant holds on the whole circle `|z| = r`: for a
    /// complex exponent `lambda = i` it uses `|z^i| <= e^pi` and for a log
    /// power `|log z| <= |ln r| + pi`, even at a positive real point where
    /// `|z^i| = 1` and `|log z| = |ln r|`.
    #[test]
    fn the_omitted_majorant_bounds_the_whole_circle() -> Result<()> {
        let p = Precision::decimal(60)?;
        let k = 4usize;
        // theta y = (i + z^K) y: rho_K = -a_0 for a truncation below K.
        let mut entry = vec![p.zero(); k + 1];
        entry[0] = p.complex(0, 1);
        entry[k] = p.i(1);
        let rows = DefectRows {
            derivative: vec![vec![p.i(1)]],
            entries: vec![vec![(0, entry)]],
        };
        // y = z^i (1 + log z), truncated at order 2: both log powers have
        // the omitted power K, each of size 1.
        let basis = FrobeniusBasis {
            precision: p,
            columns: vec![super::super::FrobeniusColumn {
                exponent: Atom::parse("𝑖", "defect_tests", Default::default()).unwrap(),
                coefficients: vec![
                    vec![vec![p.i(1)], vec![p.i(1)]],
                    vec![vec![p.zero()], vec![p.zero()]],
                ],
            }],
        };
        let parameters = ahash::HashMap::default();
        let r = p.real(1) / 2;
        let ln_r = p.norm(&p.log(&C::new(r.clone(), p.real(0))));
        let pi = p.log(&p.i(-1)).im;
        let e_pi = p.exp(&C::new(pi.clone(), p.real(0))).re;
        // The bound for both log powers at radius r.
        let whole = e_pi.clone()
            * p.powi(&C::new(r.clone(), p.real(0)), k as i64).re
            * (p.real(1) + ln_r.clone() + &pi);
        for z in [
            C::new(r.clone(), p.real(0)),
            C::new(-r.clone(), p.real(0)),
            C::new(p.real(0), r.clone()),
        ] {
            let report =
                defect_report(&rows, &basis, &parameters, &[p.i(1)], &z, &p.tolerance(20))?;
            let omitted = &report.rows[0].omitted;
            assert!(
                *omitted >= whole.clone() * (p.real(1) - p.tolerance(40)),
                "{omitted} < {whole}"
            );
            assert!(
                *omitted <= whole.clone() * (p.real(1) + p.tolerance(10)),
                "{omitted} > {whole}"
            );
        }
        // At the positive real point the point values alone are e^pi times
        // smaller in z^i and miss pi in |log z|.
        let point = p.powi(&C::new(r.clone(), p.real(0)), k as i64).re * (p.real(1) + ln_r);
        assert!(whole > point * 23);
        Ok(())
    }

    /// A defect ratio far below the `f64` range passes; it neither
    /// underflows to zero nor is mapped to an infinite deficit.
    #[test]
    fn a_tiny_positive_defect_ratio_passes() -> Result<()> {
        let p = Precision::decimal(40)?;
        let tiny = p.tolerance(600);
        assert_eq!(tiny.to_f64(), 0.0);
        let report = DefectReport {
            bits: p.bits,
            rows: vec![DefectRow {
                residual: tiny.clone(),
                omitted: p.real(0),
                budget: p.real(1),
                noise: p.real(0),
            }],
        };
        let deficit = report.deficit()?;
        assert!(
            deficit <= 0.0 && (deficit + 600.0).abs() < 1e-6,
            "{deficit}"
        );
        assert!((log10_ratio(&p.real(1), &tiny) - 600.0).abs() < 1e-6);
        assert_eq!(log10_ratio(&p.real(0), &tiny), f64::NEG_INFINITY);
        assert_eq!(log10_ratio(&tiny, &p.real(0)), f64::INFINITY);
        // A ratio of exactly one rounds to zero digits and passes; one ulp
        // above fails with a positive deficit.
        assert!(log10_ratio(&p.real(1), &p.real(1)) <= 0.0);
        let above = p.real(1) + p.tolerance(40);
        assert!(log10_ratio(&above, &p.real(1)) > 0.0);
        Ok(())
    }

    /// A failure explained only by the rounding of cancelling terms, with
    /// the omitted powers in tolerance, asks for more precision; one with
    /// an omitted power beyond tolerance does not.
    #[test]
    fn a_rounding_limited_defect_asks_for_precision() -> Result<()> {
        let p = Precision::decimal(40)?;
        let row = |residual: i64, omitted: i64, noise: i64| DefectRow {
            residual: p.real(residual),
            omitted: p.real(omitted),
            budget: p.real(1),
            noise: p.real(noise),
        };
        let report = |rows| DefectReport { bits: p.bits, rows };
        assert!(matches!(
            report(vec![row(5, 0, 1000)]).deficit(),
            Err(Error::InsufficientPrecision { minimum_bits, .. }) if minimum_bits > p.bits + 30
        ));
        let genuine = report(vec![row(5, 0, 1000), row(5, 5, 1000)]).deficit()?;
        assert!(genuine > 0.9, "{genuine}");
        let unexplained = report(vec![row(5, 0, 2)]).deficit()?;
        assert!(unexplained > 0.0);
        assert!(report(vec![row(0, 1, 1000)]).deficit()? <= 0.0);
        Ok(())
    }
}
