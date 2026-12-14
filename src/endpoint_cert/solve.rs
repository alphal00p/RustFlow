//! Verified linear solve `M c = v` over enclosed complex data (`must_fix #2`).
//!
//! For an approximate inverse `R` and an approximate solution `c~` (both
//! arbitrary, e.g. from `f64`, converted exactly to dyadics), and every
//! `M` and `v` inside their boxes:
//!
//! ```text
//! c~ - c = (I - R M)(c~ - c) + R (M c~ - v)
//! ||c~ - c|| <= ||R (M c~ - v)|| / (1 - q)    if ||I - R M|| <= q < 1
//! ```
//!
//! The norm is the induced infinity norm with complex entries bounded by
//! `|re| + |im|` (an upper bound of the modulus). `q` and the residual norm are
//! computed with directed-rounding boxes (every product and partial sum is a
//! [`CBall`] operation), `1 - q` is formed exactly from the upward `q` (so it
//! is a downward bound), and the quotient is rounded up. If `q >= 1`, or any
//! input is unbounded, the solve fails closed: no bound is reported.

use crate::endpoint_cert::arith::ArithError;
use crate::endpoint_cert::ball::{CBall, Dyadic, Mag};

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SolveError {
    Dimension(&'static str),
    /// `||I - R M||` is not provably below one.
    NotContracting {
        q_upper: Mag,
    },
    /// An enclosure of `M`, `v` or the residual is unbounded.
    Unbounded(&'static str),
    /// The approximate inverse could not be formed (singular midpoint).
    NoApproximateInverse,
    Arith(ArithError),
}
impl From<ArithError> for SolveError {
    fn from(e: ArithError) -> Self {
        Self::Arith(e)
    }
}

#[derive(Clone, Debug)]
pub struct VerifiedSolution {
    /// Enclosures `c~_j +- bound` (modulus bound, inflated on both components).
    pub c: Vec<CBall>,
    pub q_upper: Mag,
    pub residual_upper: Mag,
    pub error_bound: Mag,
}

type C64 = (f64, f64);

fn cmul(a: C64, b: C64) -> C64 {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
}
fn cdiv(a: C64, b: C64) -> C64 {
    let d = b.0 * b.0 + b.1 * b.1;
    ((a.0 * b.0 + a.1 * b.1) / d, (a.1 * b.0 - a.0 * b.1) / d)
}

/// Non-rigorous approximate inverse of the midpoint matrix (complex
/// Gauss-Jordan with partial pivoting in `f64`). Only its *use* is verified.
pub fn approximate_inverse_f64(m: &[Vec<CBall>]) -> Option<Vec<Vec<C64>>> {
    let n = m.len();
    let mut a: Vec<Vec<C64>> = m
        .iter()
        .map(|row| {
            row.iter()
                .map(|z| (z.re.mid.to_f64_display(), z.im.mid.to_f64_display()))
                .collect()
        })
        .collect();
    let mut inv: Vec<Vec<C64>> = (0..n)
        .map(|i| (0..n).map(|j| (f64::from(u8::from(i == j)), 0.0)).collect())
        .collect();
    for c in 0..n {
        let p = (c..n).max_by(|&i, &j| {
            let (x, y) = (a[i][c].0.hypot(a[i][c].1), a[j][c].0.hypot(a[j][c].1));
            x.partial_cmp(&y).unwrap_or(std::cmp::Ordering::Equal)
        })?;
        let piv = a[p][c];
        let size = piv.0.hypot(piv.1);
        if size.is_nan() || size <= 0.0 {
            return None;
        }
        a.swap(c, p);
        inv.swap(c, p);
        for j in 0..n {
            a[c][j] = cdiv(a[c][j], piv);
            inv[c][j] = cdiv(inv[c][j], piv);
        }
        for i in 0..n {
            if i == c {
                continue;
            }
            let f = a[i][c];
            for j in 0..n {
                let (ac, ic) = (a[c][j], inv[c][j]);
                let t = cmul(f, ac);
                a[i][j] = (a[i][j].0 - t.0, a[i][j].1 - t.1);
                let t = cmul(f, ic);
                inv[i][j] = (inv[i][j].0 - t.0, inv[i][j].1 - t.1);
            }
        }
    }
    if inv
        .iter()
        .flatten()
        .any(|z| !z.0.is_finite() || !z.1.is_finite())
    {
        return None;
    }
    Some(inv)
}

fn to_boxes(r: &[Vec<C64>]) -> Result<Vec<Vec<CBall>>, SolveError> {
    r.iter()
        .map(|row| {
            row.iter()
                .map(|z| CBall::from_f64(z.0, z.1).map_err(SolveError::from))
                .collect()
        })
        .collect()
}

fn norm_inf_upper(rows: &[Vec<CBall>]) -> Result<Mag, SolveError> {
    let mut q = Mag::zero();
    for row in rows {
        let mut s = Mag::zero();
        for z in row {
            s = s.add(&z.abs_upper_sum()?)?;
        }
        q = q.max(&s);
        if q.is_infinite() {
            return Ok(q);
        }
    }
    Ok(q)
}

/// Verified solve with a supplied approximate inverse `r` and estimate `c_est`.
#[allow(clippy::needless_range_loop)] // matrix products read clearest with indices
pub fn verified_solve(
    m: &[Vec<CBall>],
    v: &[CBall],
    r: &[Vec<C64>],
    c_est: &[C64],
    p: u32,
) -> Result<VerifiedSolution, SolveError> {
    let n = m.len();
    if n == 0 || v.len() != n || c_est.len() != n || r.len() != n {
        return Err(SolveError::Dimension("square system with matching vectors"));
    }
    if m.iter().any(|row| row.len() != n) || r.iter().any(|row| row.len() != n) {
        return Err(SolveError::Dimension("square matrices"));
    }
    if m.iter().flatten().chain(v).any(|z| !z.is_bounded()) {
        return Err(SolveError::Unbounded("matrix or right-hand side"));
    }
    let rb = to_boxes(r)?;
    let cb: Vec<CBall> = c_est
        .iter()
        .map(|z| CBall::from_f64(z.0, z.1))
        .collect::<Result<_, _>>()
        .map_err(SolveError::from)?;
    // E = I - R M, every product and partial sum boxed.
    let mut e = vec![vec![CBall::zero(); n]; n];
    for i in 0..n {
        for k in 0..n {
            let mut acc = CBall::zero();
            for j in 0..n {
                acc = acc.add(&rb[i][j].mul(&m[j][k], p)?, p)?;
            }
            let delta = CBall::real(crate::endpoint_cert::ball::Ball::exact(Dyadic::from_i64(
                i64::from(u8::from(i == k)),
            )));
            e[i][k] = delta.sub(&acc, p)?;
        }
    }
    let q_upper = norm_inf_upper(&e)?;
    if !q_upper.lt_one() {
        return Err(SolveError::NotContracting { q_upper });
    }
    // Residual R (M c~ - v).
    let mut t = Vec::with_capacity(n);
    for j in 0..n {
        let mut acc = CBall::zero();
        for k in 0..n {
            acc = acc.add(&m[j][k].mul(&cb[k], p)?, p)?;
        }
        t.push(acc.sub(&v[j], p)?);
    }
    let mut res = Vec::with_capacity(n);
    for row in &rb {
        let mut acc = CBall::zero();
        for (rij, tj) in row.iter().zip(&t) {
            acc = acc.add(&rij.mul(tj, p)?, p)?;
        }
        res.push(acc);
    }
    let mut residual_upper = Mag::zero();
    for z in &res {
        residual_upper = residual_upper.max(&z.abs_upper_sum()?);
    }
    if residual_upper.is_infinite() {
        return Err(SolveError::Unbounded("residual"));
    }
    // 1 - q exactly (q is an upward dyadic bound, so this is a downward bound of 1 - ||E||).
    let q = q_upper.finite().expect("q < 1 is finite");
    let one_minus_q = Dyadic::from_i64(1).sub(q)?;
    let error_bound = residual_upper.div_up(&one_minus_q)?;
    let c = cb
        .iter()
        .map(|z| z.inflate(&error_bound))
        .collect::<Result<Vec<_>, _>>()?;
    Ok(VerifiedSolution {
        c,
        q_upper,
        residual_upper,
        error_bound,
    })
}

/// Convenience: approximate inverse and estimate in `f64`, then verify.
pub fn solve(m: &[Vec<CBall>], v: &[CBall], p: u32) -> Result<VerifiedSolution, SolveError> {
    // Shape first: the f64 inverse indexes m[i][c] and must never see a ragged matrix.
    let n = m.len();
    if n == 0 || v.len() != n {
        return Err(SolveError::Dimension("square system with matching vectors"));
    }
    if m.iter().any(|row| row.len() != n) {
        return Err(SolveError::Dimension("square matrices"));
    }
    if m.iter().flatten().chain(v).any(|z| !z.is_bounded()) {
        return Err(SolveError::Unbounded("matrix or right-hand side"));
    }
    let r = approximate_inverse_f64(m).ok_or(SolveError::NoApproximateInverse)?;
    let vm: Vec<C64> = v
        .iter()
        .map(|z| (z.re.mid.to_f64_display(), z.im.mid.to_f64_display()))
        .collect();
    let c_est: Vec<C64> = r
        .iter()
        .map(|row| {
            row.iter().zip(&vm).fold((0.0, 0.0), |acc, (a, b)| {
                let t = cmul(*a, *b);
                (acc.0 + t.0, acc.1 + t.1)
            })
        })
        .collect();
    verified_solve(m, v, &r, &c_est, p)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::endpoint_cert::rational::GaussRat;

    fn one() -> CBall {
        CBall::from_gauss(&GaussRat::one(), 64).unwrap()
    }

    #[test]
    fn solve_rejects_empty_and_ragged_matrices_without_panicking() {
        let dim =
            |r: Result<VerifiedSolution, SolveError>| matches!(r, Err(SolveError::Dimension(_)));
        assert!(dim(solve(&[], &[], 64)));
        assert!(dim(solve(&[vec![]], &[one()], 64)));
        let ragged = vec![vec![one(), one()], vec![one()]];
        assert!(dim(solve(&ragged, &[one(), one()], 64)));
        let wide = vec![vec![one(), one()]];
        assert!(dim(solve(&wide, &[one()], 64)));
        assert!(dim(solve(&[vec![one()]], &[one(), one()], 64)));
        // A well-formed 1x1 system still solves.
        assert!(solve(&[vec![one()]], &[one()], 64).is_ok());
    }
}
