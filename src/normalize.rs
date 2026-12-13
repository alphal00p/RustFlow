//! Bounded exact rational Fuchsian normalization by nilpotent balances.
//!
//! When every entry of the system is a rational function of its variable
//! with rational coefficients, the whole normalization runs on the entries'
//! normalized fractions: the Laurent coefficients are read from them, the
//! changes of basis and the transformation's products stay fractions from
//! one balance to the next, and atoms are written once, for the result.
//! Every written atom is the normalized atom of its value, as the operations
//! on atoms give it (see [`crate::algebra`]'s fractions), and every decision
//! reads the same values, so the normalization and its transformation are
//! unchanged. The inverses of number matrices are taken on fractions too.
use crate::algebra::{Fraction, Fractions};
use crate::{DifferentialSystem, Error, Result, RunContext, algebra};
use symbolica::prelude::*;

#[cfg(test)]
#[path = "normalize_tests.rs"]
mod nilpotent_candidate_tests;

#[cfg(test)]
#[path = "normalize_fraction_tests.rs"]
mod fraction_tests;

#[cfg(test)]
#[path = "normalize_block_tests.rs"]
pub(crate) mod block_tests;

#[cfg(test)]
#[path = "normalize_review_x_tests.rs"]
mod review_x_tests;

#[path = "normalize_typed.rs"]
mod typed;

/// Test builds print the time of each normalization step when
/// `RUSTFLOW_NORMALIZE_TRACE` is set (the Frobenius preparation bench).
#[cfg(test)]
fn trace(label: impl FnOnce() -> String, since: std::time::Instant) {
    if std::env::var_os("RUSTFLOW_NORMALIZE_TRACE").is_some() {
        eprintln!("    normalize {:9.3}s {}", since.elapsed().as_secs_f64(), label());
    }
}
#[cfg(not(test))]
fn trace(_: impl FnOnce() -> String, _: ()) {}
#[cfg(test)]
fn now() -> std::time::Instant {
    std::time::Instant::now()
}
#[cfg(not(test))]
fn now() {}

fn identity(n: usize) -> Vec<Vec<Atom>> {
    (0..n)
        .map(|i| (0..n).map(|j| Atom::num(i64::from(i == j))).collect())
        .collect()
}
/// The entries of `system` as fractions of its variable, if every entry is a
/// rational function of it with rational coefficients and no nonzero atom is
/// the zero function; otherwise None, and the atoms decide.
pub(crate) fn fractions(system: &DifferentialSystem) -> Option<Vec<Vec<Fraction>>> {
    let domain = Fractions::of_symbol(&[&system.matrix], system.variable)?;
    let matrix = domain.read_matrix(&system.matrix)?;
    system
        .matrix
        .iter()
        .flatten()
        .zip(matrix.iter().flatten())
        .all(|(atom, fraction)| atom.is_zero() == fraction.is_zero())
        .then_some(matrix)
}

/// The order at zero of `f`, as [`crate::frobenius::valuation`] gives it for
/// its atom.
pub(crate) fn order_of(f: &Fraction) -> i64 {
    Fractions::order_at_zero(f).unwrap_or(i64::MAX / 4)
}

/// The coefficient of `x^k` in the Laurent series of `f` at zero, the atom
/// `f.series(x, 0, k + 1).coefficient(k).unwrap_or_default()` of its atom:
/// with `f = x^v n(x) / d(x)`, `n(0) d(0) != 0`, the series of `n / d` by
/// exact long division, zero below `v`.
pub(crate) fn laurent(f: &Fraction, k: i64) -> Atom {
    type Poly = symbolica::poly::polynomial::MultivariatePolynomial<IntegerRing, u32>;
    let terms = |p: &Poly| {
        p.coefficients
            .iter()
            .zip(p.exponents_iter())
            .map(|(c, e)| (e.first().map_or(0, |&e| i64::from(e)), Rational::from(c)))
            .collect::<Vec<_>>()
    };
    let (numerator, denominator) = (terms(&f.numerator), terms(&f.denominator));
    let (Some(&(low, _)), Some(&(base, _))) = (numerator.first(), denominator.first()) else {
        return Atom::new();
    };
    if k < low - base {
        return Atom::new();
    }
    let steps = (k - (low - base)) as usize;
    let coefficient = |terms: &[(i64, Rational)], power: i64| {
        terms
            .iter()
            .find(|(e, _)| *e == power)
            .map_or_else(|| Rational::from(0), |(_, c)| c.clone())
    };
    let lead = coefficient(&denominator, base);
    let mut series: Vec<Rational> = Vec::with_capacity(steps + 1);
    for i in 0..=steps {
        let mut value = coefficient(&numerator, low + i as i64);
        for j in 1..=i {
            value = value - &(coefficient(&denominator, base + j as i64) * &series[i - j]);
        }
        series.push(value / &lead);
    }
    let value = series.pop().expect("one step at least");
    if value.is_zero() { Atom::new() } else { Atom::num(value) }
}

/// [`leading`] read from the fractions of the entries.
fn leading_of(fractions: &[Vec<Fraction>]) -> (i64, Vec<Vec<Atom>>) {
    let n = fractions.len();
    let order = fractions.iter().flatten().map(order_of).min().unwrap();
    if order >= -1 {
        return (order, identity(n));
    }
    (order, coefficients_of(fractions, order))
}

/// The Laurent coefficients of order `k` of the entries.
fn coefficients_of(fractions: &[Vec<Fraction>], k: i64) -> Vec<Vec<Atom>> {
    fractions
        .iter()
        .map(|row| row.iter().map(|f| laurent(f, k)).collect())
        .collect()
}

/// [`algebra::inverse`] of a matrix of rational functions of at most one
/// symbol with rational coefficients, inverted on fractions: the same
/// normalized atoms. A matrix the fractions find singular, or outside their
/// domain, takes the atom inverse and its error.
fn inverse(a: &[Vec<Atom>]) -> Result<Vec<Vec<Atom>>> {
    let square = !a.is_empty() && a.iter().all(|row| row.len() == a.len());
    if square
        && let Some(domain) = Fractions::of(&[a])
        && let Some(matrix) = domain.read_matrix(a)
        && let Some(inverse) = domain.inverse(matrix)
    {
        return Ok(Fractions::write_matrix(&inverse));
    }
    algebra::inverse(a)
}

fn leading(system: &DifferentialSystem) -> Result<(i64, Vec<Vec<Atom>>)> {
    if let Some(fractions) = fractions(system) {
        return Ok(leading_of(&fractions));
    }
    leading_on_atoms(system)
}

/// [`leading`] from the atoms' valuations and series.
fn leading_on_atoms(system: &DifferentialSystem) -> Result<(i64, Vec<Vec<Atom>>)> {
    let order = system
        .matrix
        .iter()
        .flatten()
        .map(|a| crate::frobenius::valuation(a, system.variable))
        .collect::<Result<Vec<_>>>()?
        .into_iter()
        .min()
        .unwrap();
    if order >= -1 {
        return Ok((order, identity(system.matrix.len())));
    }
    let matrix = system
        .matrix
        .iter()
        .map(|r| {
            r.iter()
                .map(|a| {
                    Ok(a.series(system.variable, 0, order + 1)
                        .map_err(|e| Error::Unsupported(e.to_string()))?
                        .coefficient(Rational::from(order))
                        .unwrap_or_default())
                })
                .collect::<Result<_>>()
        })
        .collect::<Result<_>>()?;
    Ok((order, matrix))
}

/// Preserve the greedy chain order for an exact rational matrix with N² = 0.
fn square_zero_chains(a: &[Vec<Atom>]) -> Vec<Vec<Vec<Atom>>> {
    let n = a.len();
    let mut chains = Vec::new();
    // The length-two candidates are [N e_j, e_j] in column order. They
    // increase rank by two exactly when the image columns are independent:
    // applying N to a relation isolates the coefficients of the e_j.
    for j in algebra::rref(a.to_vec()).1 {
        let image = a.iter().map(|row| row[j].clone()).collect();
        let coordinate = (0..n).map(|i| Atom::num(i64::from(i == j))).collect();
        chains.push(vec![image, coordinate]);
    }
    // These pairs are already independent. The remaining (length-one)
    // choices are the kernel vectors that increase the rank of each prefix.
    // Pivot columns of a single reduction select those same prefixes.
    let kernel = algebra::nullspace(a.to_vec());
    let occupied = 2 * chains.len();
    let vectors = chains.iter().flatten().chain(&kernel).collect::<Vec<_>>();
    let columns = (0..n)
        .map(|i| vectors.iter().map(|v| v[i].clone()).collect())
        .collect();
    for column in algebra::rref(columns).1.into_iter().skip(occupied) {
        chains.push(vec![kernel[column - occupied].clone()]);
    }
    chains
}

/// Jordan chains ordered by decreasing length, with each chain starting in ker N.
fn nilpotent_chains(a: &[Vec<Atom>]) -> Result<Vec<Vec<Vec<Atom>>>> {
    let n = a.len();
    if n == 0 {
        return Ok(Vec::new());
    }
    let mut powers = vec![identity(n)];
    let mut nilpotency_index = None;
    for k in 1..=n {
        powers.push(algebra::matmul(&powers[k - 1], a));
        if powers[k].iter().flatten().all(Atom::is_zero) {
            // This is an exact coefficient-field certificate, never a numerical
            // threshold. Every higher power is zero as well.
            nilpotency_index = Some(k);
            break;
        }
    }
    let Some(nilpotency_index) = nilpotency_index else {
        return Err(Error::Unsupported(
            "irreducible irregular singularity has nonnilpotent leading matrix".into(),
        ));
    };
    if nilpotency_index == 2
        && a.iter().flatten().all(|entry| {
            matches!(entry.as_view(), AtomView::Num(n)
                if matches!(n.get_coeff_view().to_owned(),
                    symbolica::coefficient::Coefficient::Complex(c) if c.im.is_zero()))
        })
    {
        return Ok(square_zero_chains(&powers[1]));
    }
    let mut basis = Vec::new();
    let mut chains = Vec::new();
    // A longer candidate starts with a zero vector, so the original rank test
    // always rejects it. Keep the order of every potentially accepted candidate.
    for length in (1..=nilpotency_index).rev() {
        for vector in algebra::nullspace(powers[length].clone()) {
            let chain = (0..length)
                .rev()
                .map(|k| {
                    (0..n)
                        .map(|i| {
                            (0..n)
                                .fold(Atom::new(), |s, j| s + &powers[k][i][j] * &vector[j])
                                .together()
                                .cancel()
                        })
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>();
            let mut trial = basis.clone();
            trial.extend(chain.iter().cloned());
            if algebra::rref(trial.clone()).1.len() == basis.len() + length {
                basis = trial;
                chains.push(chain);
                if basis.len() == n {
                    // No later positive-length candidate can increase rank past n.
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

/// Contract the selected inverse rows, subleading matrix and first chain vectors
/// with the existing native matrix owner. Their order is the Jordan-chain order.
fn projector_l0(
    chains: &[Vec<Vec<Atom>>],
    subleading: &[Vec<Atom>],
    inverse: &[Vec<Atom>],
    starts: &[usize],
) -> Vec<Vec<Atom>> {
    let left = chains
        .iter()
        .zip(starts)
        .map(|(chain, &start)| inverse[start + chain.len() - 1].clone())
        .collect::<Vec<_>>();
    let right = (0..subleading.len())
        .map(|i| chains.iter().map(|chain| chain[0][i].clone()).collect())
        .collect::<Vec<Vec<_>>>();
    algebra::matmul(&algebra::matmul(&left, subleading), &right)
}

/// AMFlow's ReduceL0/FindProjector algorithm: mix equal-position Jordan
/// vectors until a balance can remove one nilpotent chain. All ranks and
/// nullspaces are computed in the exact rational-function coefficient field.
fn refined_projector(
    chains: &[Vec<Vec<Atom>>],
    subleading: &[Vec<Atom>],
) -> Result<Vec<Vec<Atom>>> {
    let n = subleading.len();
    let m = chains.len();
    let lengths = chains.iter().map(Vec::len).collect::<Vec<_>>();
    let r = lengths.iter().filter(|&&length| length > 1).count();
    let vectors = chains.iter().flatten().collect::<Vec<_>>();
    let jordan = (0..n)
        .map(|i| vectors.iter().map(|v| v[i].clone()).collect())
        .collect::<Vec<Vec<_>>>();
    let inverse = self::inverse(&jordan)?;
    let mut offset = 0;
    let starts = lengths
        .iter()
        .map(|&length| {
            let start = offset;
            offset += length;
            start
        })
        .collect::<Vec<_>>();
    let mut l0 = projector_l0(chains, subleading, &inverse, &starts);
    let mut delta = vec![vec![Atom::new(); m]; m];
    let mut selected = Vec::new();
    loop {
        let rows = (0..m).filter(|i| !selected.contains(i)).collect::<Vec<_>>();
        let mut choice = None;
        for &column in &rows {
            let prefix = rows
                .iter()
                .map(|&i| l0[i][..=column].to_vec())
                .collect::<Vec<_>>();
            let null = algebra::nullspace(prefix);
            if let Some(vector) = null.into_iter().find(|v| !v[column].is_zero()) {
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
        let mut d0 = vec![vec![Atom::new(); m]; m];
        for j in 0..column {
            d0[j][column] = (&vector[j] / &vector[column]).together().cancel();
            right[j][column] = d0[j][column].clone();
            if lengths[j] == lengths[column] {
                left[j][column] = -d0[j][column].clone();
            }
        }
        l0 = algebra::matmul(&algebra::matmul(&left, &l0), &right);
        let product = algebra::matmul(&delta, &d0);
        for i in 0..m {
            for j in 0..m {
                delta[i][j] = (&delta[i][j] + &d0[i][j] + &product[i][j])
                    .together()
                    .cancel();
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
    let basis = algebra::matmul(&jordan, &mixing);
    let inverse = self::inverse(&basis)?;
    Ok((0..n)
        .map(|i| {
            (0..n)
                .map(|j| {
                    selected
                        .iter()
                        .fold(Atom::new(), |sum, &k| {
                            sum + &basis[i][starts[k]] * &inverse[starts[k]][j]
                        })
                        .together()
                        .cancel()
                })
                .collect()
        })
        .collect())
}

/// `diag(x^shifts)`, the transformation of a diagonal shearing.
fn diagonal_of(shifts: &[i64], x: &Atom) -> Vec<Vec<Atom>> {
    let n = shifts.len();
    (0..n)
        .map(|i| {
            (0..n)
                .map(|j| if i == j { x.clone().pow(shifts[i]) } else { Atom::new() })
                .collect()
        })
        .collect()
}

/// The Jordan basis of `chains` (their vectors as columns, in chain order)
/// and the column at which each chain starts.
fn jordan_of(chains: &[Vec<Vec<Atom>>], n: usize) -> (Vec<Vec<Atom>>, Vec<usize>) {
    let vectors = chains.iter().flatten().collect::<Vec<_>>();
    let jordan = (0..n)
        .map(|i| vectors.iter().map(|v| v[i].clone()).collect())
        .collect::<Vec<Vec<_>>>();
    let mut offset = 0;
    let starts = chains
        .iter()
        .map(|c| {
            let start = offset;
            offset += c.len();
            start
        })
        .collect::<Vec<_>>();
    (jordan, starts)
}

/// The number of Jordan-chain subset masks to search, one past the last.
/// Large systems go directly to projector refinement instead of
/// enumerating exponentially many Jordan-chain subsets.
fn chain_subsets<T>(chains: &[T]) -> usize {
    1usize
        .checked_shl(chains.len() as u32)
        .filter(|&n| n <= 1024)
        .unwrap_or(1)
}

/// The projector `J E J^-1` onto the first vectors of the chains in `mask`.
fn chain_projector(
    jordan: &[Vec<Atom>],
    inverse: &[Vec<Atom>],
    starts: &[usize],
    mask: usize,
) -> Vec<Vec<Atom>> {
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
                    chosen
                        .iter()
                        .fold(Atom::new(), |s, &k| s + &jordan[i][k] * &inverse[k][j])
                        .together()
                        .cancel()
                })
                .collect()
        })
        .collect()
}

/// The balance `I - P + P / x` of the projector `P`.
fn balance_of(projector: &[Vec<Atom>], x: &Atom) -> Vec<Vec<Atom>> {
    let n = projector.len();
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
        .collect()
}

/// The connection `T^-1 (A T - dT/dx)` on fractions, computed as
/// [`algebra::rational_change_basis`] computes it before writing its atoms;
/// `None` if `T` is singular.
fn change_on_fractions(
    domain: &Fractions,
    a: &[Vec<Fraction>],
    t: &[Vec<Fraction>],
) -> Option<Vec<Vec<Fraction>>> {
    let inverse = domain.inverse(t.to_vec())?;
    let mut product = domain.matmul(a, t);
    for (row, basis) in product.iter_mut().zip(t) {
        for (value, entry) in row.iter_mut().zip(basis) {
            if !entry.is_constant() {
                *value = domain.sub(value, &domain.derivative(entry));
            }
        }
    }
    Some(domain.matmul(&inverse, &product))
}

/// [`DifferentialSystem::diagonal_fuchsian_form`] on fractions: the
/// shearing `diag(x^shifts)` and the system it gives, or `None` where that
/// fails. The orders are those its valuations read (an entry's order at zero
/// is that of its fraction).
fn diagonal_on_fractions(
    domain: &Fractions,
    a: &[Vec<Fraction>],
    x: &Atom,
) -> Option<(Vec<Vec<Fraction>>, Vec<Vec<Fraction>>)> {
    let orders = a
        .iter()
        .map(|row| row.iter().map(|f| (!f.is_zero()).then(|| order_of(f))).collect())
        .collect::<Vec<Vec<_>>>();
    let mut shifts = crate::integer_shearing::integer_potentials(&orders, 1, 10000, None).ok()?;
    let minimum = *shifts.iter().min()?;
    for s in &mut shifts {
        *s -= minimum;
    }
    if shifts.iter().any(|&s| s > 10000) {
        return None;
    }
    let diagonal = domain.read_matrix(&diagonal_of(&shifts, x))?;
    let normal = shear_on_fractions(domain, a, &shifts, x)?;
    Some((normal, diagonal))
}

/// The connection of `a` in the basis `diag(x^shifts)`, which
/// [`change_on_fractions`] gives: `a[i][j] x^(s_j - s_i)`, less `s_i / x`
/// on the diagonal. The same values, without the inverse and the products.
fn shear_on_fractions(
    domain: &Fractions,
    a: &[Vec<Fraction>],
    shifts: &[i64],
    x: &Atom,
) -> Option<Vec<Vec<Fraction>>> {
    if shifts.iter().all(|&s| s == 0) {
        return Some(a.to_vec());
    }
    let mut powers = std::collections::BTreeMap::new();
    let mut power = |e: i64| -> Option<Fraction> {
        if let Some(f) = powers.get(&e) {
            return Some(Fraction::clone(f));
        }
        let f = domain.read(&x.clone().pow(e))?;
        powers.insert(e, f.clone());
        Some(f)
    };
    let mut normal = Vec::with_capacity(a.len());
    for (i, row) in a.iter().enumerate() {
        let mut out = Vec::with_capacity(row.len());
        for (j, f) in row.iter().enumerate() {
            let mut value = if f.is_zero() || shifts[i] == shifts[j] {
                f.clone()
            } else {
                domain.mul(f, &power(shifts[j] - shifts[i])?)
            };
            if i == j && shifts[i] != 0 {
                let pole = domain.read(&(Atom::num(shifts[i]) / x))?;
                value = domain.sub(&value, &pole);
            }
            out.push(value);
        }
        normal.push(out);
    }
    Some(normal)
}

/// A projector `P = U V` of rational numbers with `V U = I` (so `P² = P`),
/// held as constant fractions: `U` is n x r, `V` is r x n.
struct LowRank {
    u: Vec<Vec<Fraction>>,
    v: Vec<Vec<Fraction>>,
}

/// The rank factorization of the projector `p`: `V` the nonzero rows of its
/// reduced echelon form and `U` its pivot columns, so `P = U V` exactly.
/// `None` unless `p` has rational entries and `V U = I`, which holds exactly
/// when `P` is idempotent.
fn low_rank(domain: &Fractions, p: &[Vec<Rational>]) -> Option<LowRank> {
    use algebra::rational_eigen as q;
    let numbers = p.to_vec();
    let (rows, pivots) = q::rref(numbers.clone());
    let r = pivots.len();
    let v = rows[..r].to_vec();
    let u = numbers
        .iter()
        .map(|row| pivots.iter().map(|&j| row[j].clone()).collect::<Vec<_>>())
        .collect::<Vec<_>>();
    let vu = q::matmul(&v, &u);
    let identity = vu.iter().enumerate().all(|(i, row)| {
        row.iter()
            .enumerate()
            .all(|(j, value)| *value == Rational::from(i64::from(i == j)))
    });
    if !identity {
        return None;
    }
    Some(LowRank {
        u: domain.read_matrix(&q::write(&u))?,
        v: domain.read_matrix(&q::write(&v))?,
    })
}

/// A balance and how it was applied.
enum Balance {
    /// `I - P + P / x` for the projector `P`, by its closed form.
    Projector(LowRank),
    /// A general change of basis.
    Dense(Vec<Vec<Fraction>>),
}

/// The fractions of `x`, `1/x`, `x - 1`, `1/x - 1` and `2 - x - 1/x`.
struct BalanceConstants {
    inverse: Fraction,
    left: Fraction,
    right: Fraction,
    both: Fraction,
}

impl BalanceConstants {
    fn new(domain: &Fractions, x: &Atom) -> Option<Self> {
        let one = Atom::num(1);
        let inverse = x.clone().pow(-1);
        Some(Self {
            inverse: domain.read(&inverse)?,
            left: domain.read(&(x - &one))?,
            right: domain.read(&(&inverse - &one))?,
            both: domain.read(&(Atom::num(2) - x - &inverse))?,
        })
    }
}

/// `sum_k a[k] b[k]` over the nonzero terms.
fn dot<'a>(
    domain: &Fractions,
    terms: impl Iterator<Item = (&'a Fraction, &'a Fraction)>,
) -> Fraction {
    let mut sum = domain.zero();
    for (a, b) in terms {
        if !a.is_zero() && !b.is_zero() {
            domain.add_mul_assign(&mut sum, a, b);
        }
    }
    sum
}

/// The connection of `a` in the basis of the balance `B = I - P + P / x`:
/// `B^-1 (A B - B')` with `B^-1 = I - P + x P` (as `P² = P`) and
/// `B' = -P / x²`, which is
/// `A + (x - 1) P A + (1/x - 1) A P + (2 - x - 1/x) P A P + P / x`.
/// With `P = U V` of rank `r` this takes O(r n²) operations on the entries
/// instead of the inverse and two products of [`change_on_fractions`]; the
/// value, and so its normalized fraction, is the same.
fn balance_on_fractions(
    domain: &Fractions,
    constants: &BalanceConstants,
    a: &[Vec<Fraction>],
    p: &LowRank,
) -> Vec<Vec<Fraction>> {
    let n = a.len();
    let r = p.v.len();
    let va = (0..r)
        .map(|k| {
            (0..n)
                .map(|j| dot(domain, (0..n).map(|i| (&p.v[k][i], &a[i][j]))))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let au = (0..n)
        .map(|i| {
            (0..r)
                .map(|k| dot(domain, (0..n).map(|j| (&a[i][j], &p.u[j][k]))))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let vau = (0..r)
        .map(|k| {
            (0..r)
                .map(|l| dot(domain, (0..n).map(|i| (&p.v[k][i], &au[i][l]))))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    // U (V A U) V's left factor, U (V A U), is n x r.
    let uvau = (0..n)
        .map(|i| {
            (0..r)
                .map(|l| dot(domain, (0..r).map(|k| (&p.u[i][k], &vau[k][l]))))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    (0..n)
        .map(|i| {
            (0..n)
                .map(|j| {
                    let pa = dot(domain, (0..r).map(|k| (&p.u[i][k], &va[k][j])));
                    let ap = dot(domain, (0..r).map(|k| (&au[i][k], &p.v[k][j])));
                    let pap = dot(domain, (0..r).map(|k| (&uvau[i][k], &p.v[k][j])));
                    let pij = dot(domain, (0..r).map(|k| (&p.u[i][k], &p.v[k][j])));
                    let mut value = a[i][j].clone();
                    for (c, term) in [
                        (&constants.left, &pa),
                        (&constants.right, &ap),
                        (&constants.both, &pap),
                        (&constants.inverse, &pij),
                    ] {
                        if !term.is_zero() {
                            domain.add_mul_assign(&mut value, c, term);
                        }
                    }
                    value
                })
                .collect()
        })
        .collect()
}

/// `T B` for the balance `B`: `T + (1/x - 1) (T U) V` for a projector.
fn transform(
    domain: &Fractions,
    constants: &BalanceConstants,
    t: &[Vec<Fraction>],
    balance: &Balance,
) -> Vec<Vec<Fraction>> {
    let p = match balance {
        Balance::Dense(b) => return domain.matmul(t, b),
        Balance::Projector(p) => p,
    };
    let n = t.len();
    let r = p.v.len();
    let tu = (0..n)
        .map(|i| {
            (0..r)
                .map(|k| dot(domain, (0..n).map(|j| (&t[i][j], &p.u[j][k]))))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    (0..n)
        .map(|i| {
            (0..t[i].len())
                .map(|j| {
                    let tp = dot(domain, (0..r).map(|k| (&tu[i][k], &p.v[k][j])));
                    let mut value = t[i][j].clone();
                    if !tp.is_zero() {
                        domain.add_mul_assign(&mut value, &constants.right, &tp);
                    }
                    value
                })
                .collect()
        })
        .collect()
}

/// The balance `I - P + P / x` of the projector `P` applied to `a`: by its
/// closed form when `P` is a rational projector, otherwise as a general
/// change of basis; `None` if that change is singular.
fn balanced(
    domain: &Fractions,
    constants: &BalanceConstants,
    a: &[Vec<Fraction>],
    projector: &[Vec<Rational>],
    x: &Atom,
) -> Option<(Vec<Vec<Fraction>>, Balance)> {
    #[cfg(test)]
    let closed = !DENSE_BALANCES.with(|flag| flag.get());
    #[cfg(not(test))]
    let closed = true;
    if closed && let Some(p) = low_rank(domain, projector) {
        return Some((balance_on_fractions(domain, constants, a, &p), Balance::Projector(p)));
    }
    let projector = algebra::rational_eigen::write(projector);
    let balance = domain.read_matrix(&balance_of(&projector, x))?;
    let candidate = change_on_fractions(domain, a, &balance)?;
    Some((candidate, Balance::Dense(balance)))
}

#[cfg(test)]
thread_local! {
    /// Whether balances on this thread take the general change of basis:
    /// the reference of the tests that compare the two.
    pub(crate) static DENSE_BALANCES: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// The whole-matrix Moser normalization of the system whose entries are
/// the fractions `a`, kept as fractions from one balance to the next: the
/// normal system and its transformation, as fractions (atoms are written
/// once, for the result of [`fuchsian_on_fractions`]). The atom loop already
/// changed basis on these fractions and wrote each intermediate system and
/// transformation as the normalized atoms of their values, which depend
/// only on the values; every order, rank, chain, projector and balance is
/// read from the same values, so the decisions, the result and its
/// transformation are the same. `None` if a balance leaves the fractions or
/// a change of basis is singular (neither happens: balances are rational
/// numbers and their quotients by the variable, and invertible); the atom
/// loop then normalizes from the start. `diagonal_tried`: the caller found
/// no diagonal shearing of `a`, so the first iteration does not look again.
fn moser_on_fractions(
    domain: &Fractions,
    x: &Atom,
    mut a: Vec<Vec<Fraction>>,
    max_balances: usize,
    diagonal_tried: bool,
    check: &dyn Fn() -> Result<()>,
) -> Option<Result<(Vec<Vec<Fraction>>, Vec<Vec<Fraction>>)>> {
    macro_rules! attempt {
        ($result:expr) => {
            match $result {
                Ok(value) => value,
                Err(error) => return Some(Err(error)),
            }
        };
    }
    let domain = domain;
    let n = a.len();
    let mut transformation = domain.read_matrix(&identity(n))?;
    let constants = BalanceConstants::new(domain, x)?;
    for iteration in 0..=max_balances {
        attempt!(check());
        let t = now();
        if (iteration > 0 || !diagonal_tried)
            && let Some((normal, diagonal)) = diagonal_on_fractions(domain, &a, x)
        {
            return Some(Ok((normal, domain.matmul(&transformation, &diagonal))));
        }
        trace(|| format!("iteration {iteration}: diagonal attempt failed"), t);
        if iteration == max_balances {
            break;
        }
        let (order, coefficient) = typed::leading(&a);
        trace(|| format!("iteration {iteration}: leading order {order}, {}", typed::sizes(&a, &coefficient)), t);
        let rank = typed::rank(&coefficient);
        trace(|| format!("iteration {iteration}: rank {rank}"), t);
        if kernel_balances()
            && let Some((next, balance, new_rank)) =
                kernel_balance(domain, &constants, &a, &coefficient, order, rank)
        {
            attempt!(check());
            transformation = transform(domain, &constants, &transformation, &balance);
            a = next;
            trace(
                || format!("iteration {iteration}: kernel balance, rank {rank} -> {new_rank}"),
                t,
            );
            continue;
        }
        let chains = attempt!(typed::nilpotent_chains(&coefficient));
        trace(|| format!("iteration {iteration}: chains, {} digits", typed::bits(chains.iter().flatten().flatten())), t);
        let (jordan, starts) = typed::jordan_of(&chains, n);
        let inverse = attempt!(typed::inverse(&jordan));
        trace(|| format!("iteration {iteration}: {} chains, rank {rank}, order {order}", chains.len()), t);
        let mut best = None;
        for mask in 1..chain_subsets(&chains) {
            attempt!(check());
            let projector = typed::chain_projector(&jordan, &inverse, &starts, mask);
            let (candidate, balance) = balanced(domain, &constants, &a, &projector, x)?;
            let (new_order, new_leading) = typed::leading(&candidate);
            let new_rank = if new_order >= -1 {
                0
            } else {
                typed::rank(&new_leading)
            };
            let score = (-new_order, new_rank);
            if score < (-order, rank) && best.as_ref().is_none_or(|(old, _, _)| score < *old) {
                best = Some((score, candidate, balance));
            }
        }
        trace(|| format!("iteration {iteration}: {} masks, found {}", chain_subsets(&chains) - 1, best.is_some()), t);
        if best.is_none() {
            let subleading = typed::coefficients(&a, order + 1);
            let projector = attempt!(typed::refined_projector(&chains, &subleading));
            let (candidate, balance) = balanced(domain, &constants, &a, &projector, x)?;
            let (new_order, new_leading) = typed::leading(&candidate);
            let new_rank = if new_order >= -1 {
                0
            } else {
                typed::rank(&new_leading)
            };
            if (-new_order, new_rank) < (-order, rank) {
                best = Some(((-new_order, new_rank), candidate, balance));
            }
        }
        let Some((_, next, balance)) = best else {
            return Some(Err(Error::Unsupported(
                "Moser projector did not reduce the singular rank".into(),
            )));
        };
        transformation = transform(domain, &constants, &transformation, &balance);
        a = next;
        trace(|| format!("iteration {iteration}: balanced"), t);
    }
    Some(Err(Error::Limit(
        "Fuchsian normalization balance budget exhausted".into(),
    )))
}

/// [`DifferentialSystem::fuchsian_form`] of a system whose entries are the
/// fractions `a` of `variable`. `max_balances` bounds the Moser balances of
/// each system that Moser's balances normalize: the whole matrix, or each
/// irregular diagonal block alone, so a system of `K` such blocks may take
/// up to `K * max_balances` balances in all; `None` gives each of them its
/// own [`balance_budget`]. A system a diagonal shearing makes Fuchsian
/// takes that shearing. Otherwise, when the graph of `a` (an edge `i -> j`
/// for every nonzero `a[i][j]`, `i != j`) has several strongly connected
/// components, the system is normalized block by block
/// ([`fuchsian_by_blocks`]): a Feynman-integral system is block triangular
/// by sector, and Moser balances of the whole matrix would mix its blocks.
/// A system of one component takes Moser's balances on the whole matrix
/// ([`moser_on_fractions`]), each step first trying a kernel balance
/// ([`kernel_balance`]): its normal form and transformation may differ from
/// those of the original whole-matrix balances (the tests' `WHOLE_MATRIX`
/// reference, which turns the kernel balances off), as another Fuchsian
/// form of the same system. `None` where [`moser_on_fractions`] returns
/// `None`.
fn fuchsian_on_fractions(
    variable: Symbol,
    a: Vec<Vec<Fraction>>,
    max_balances: Option<usize>,
    check: &dyn Fn() -> Result<()>,
) -> Option<Result<(DifferentialSystem, Vec<Vec<Atom>>)>> {
    let domain = Fractions::of_symbol(&[], variable)?;
    let x = Atom::var(variable);
    let t = now();
    let normalized = if let Some(found) = diagonal_on_fractions(&domain, &a, &x) {
        Ok(found)
    } else {
        let blocks = components(&a);
        trace(
            || {
                format!(
                    "{} blocks, largest {}",
                    blocks.len(),
                    blocks.iter().map(Vec::len).max().unwrap_or(0)
                )
            },
            t,
        );
        if blocks.len() > 1 && !whole_matrix() {
            fuchsian_by_blocks(&domain, &x, &a, &blocks, max_balances, check)?
        } else {
            let budget = max_balances.unwrap_or_else(|| balance_budget(&a, MINIMUM_BALANCES));
            moser_on_fractions(&domain, &x, a, budget, true, check)?
        }
    };
    Some(normalized.map(|(normal, transformation)| {
        (
            DifferentialSystem {
                variable,
                matrix: Fractions::write_matrix(&normal),
            },
            Fractions::write_matrix(&transformation),
        )
    }))
}

/// The strongly connected components of the graph of `a` (an edge `i -> j`
/// for every nonzero `a[i][j]`, `i != j`), each in increasing order, in
/// reverse topological order (Tarjan's): a nonzero `a[i][j]` has the
/// component of `j` no later than that of `i`, so `a` is block lower
/// triangular in this order.
pub(crate) fn components(a: &[Vec<Fraction>]) -> Vec<Vec<usize>> {
    let n = a.len();
    let successors = a
        .iter()
        .enumerate()
        .map(|(i, row)| {
            row.iter()
                .enumerate()
                .filter(|&(j, f)| j != i && !f.is_zero())
                .map(|(j, _)| j)
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let unvisited = usize::MAX;
    let (mut index, mut low) = (vec![unvisited; n], vec![0usize; n]);
    let mut on_stack = vec![false; n];
    let (mut stack, mut components) = (Vec::new(), Vec::new());
    let mut next = 0;
    for root in 0..n {
        if index[root] != unvisited {
            continue;
        }
        // Iterative depth-first search: (node, next successor position).
        let mut frames = vec![(root, 0usize)];
        index[root] = next;
        low[root] = next;
        next += 1;
        stack.push(root);
        on_stack[root] = true;
        while let Some(&mut (v, ref mut position)) = frames.last_mut() {
            if let Some(&w) = successors[v].get(*position) {
                *position += 1;
                if index[w] == unvisited {
                    index[w] = next;
                    low[w] = next;
                    next += 1;
                    stack.push(w);
                    on_stack[w] = true;
                    frames.push((w, 0));
                } else if on_stack[w] {
                    low[v] = low[v].min(index[w]);
                }
                continue;
            }
            frames.pop();
            if let Some(&(parent, _)) = frames.last() {
                low[parent] = low[parent].min(low[v]);
            }
            if low[v] == index[v] {
                let mut component = Vec::new();
                loop {
                    let w = stack.pop().expect("v is on the stack");
                    on_stack[w] = false;
                    component.push(w);
                    if w == v {
                        break;
                    }
                }
                component.sort_unstable();
                components.push(component);
            }
        }
    }
    components
}

/// How [`fuchsian_by_blocks`] removes the poles of order two and more left
/// in its off-diagonal blocks once its diagonal blocks are Fuchsian, a
/// choice of the tests and the preparation bench. Production takes the
/// shearing: on D2302's 62-master system (`e0b892c371bd`) it prepares the
/// end at zero in 2.2 s instead of 4.2 s, with a normal form of 1.13 MB
/// instead of 1.46 MB, and its basis evaluates as fast and as accurately
/// (`frobenius::block_preparation_tests`).
#[cfg(test)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum OffDiagonal {
    /// Unipotent block gauges `I + B / x^k` ([`sylvester_on_fractions`]),
    /// then a diagonal shearing of what resonances leave.
    Sylvester,
    /// A diagonal shearing of every remaining pole (the default).
    Shear,
}

#[cfg(test)]
thread_local! {
    /// The off-diagonal policy of block normalizations on this thread: the
    /// tests and the preparation bench compare them.
    pub(crate) static OFF_DIAGONAL: std::cell::Cell<OffDiagonal> =
        const { std::cell::Cell::new(OffDiagonal::Shear) };
}

#[cfg(test)]
thread_local! {
    /// Whether normalizations on this thread take the original whole-matrix
    /// balances: no blocks and no kernel balances ([`kernel_balance`]),
    /// even for a system of several blocks. The reference of the tests and
    /// the preparation bench.
    pub(crate) static WHOLE_MATRIX: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

fn kernel_balances() -> bool {
    !whole_matrix()
}

/// A Moser balance by a projector onto part of the kernel of the leading
/// coefficient `A0` (order `order <= -2`, rank `rank`) along a coordinate
/// complement, if one lowers the rank: the system after it and the balance.
///
/// With the reduced kernel basis `u_1..u_d` of `A0` (`u_k` is one at its
/// free index `f_k` and zero at the others), `P = sum_k u_k e_(f_k)^T` over
/// any subset of the `k` is a projector (`e_(f_j)^T u_k = delta_jk`) whose
/// image `A0` annihilates. The balance `I - P + P/x` then keeps the order
/// (the coefficient of `x^(order-1)`, `(I - P) A0 P`, vanishes) and its new
/// leading coefficient is `(I - P)(A0 + A1 P)`, with `A1` the coefficient
/// of `x^(order+1)`: every candidate is screened on rational numbers before
/// a balance is applied. The candidates are the whole kernel and each
/// `u_k` alone; the one of least new rank wins, if it is below `rank`.
///
/// Its entries are those of the kernel basis, where the chain projectors
/// `J E J^-1` of [`typed::chain_projector`] and [`typed::refined_projector`]
/// carry the inverse of the whole Jordan basis: on a 28-master block of
/// D2302 their coefficients grew by thousands of digits per balance. The
/// balance is applied and checked as any other: the result is the system's
/// change of basis by it whatever the choice, and only a lower (order,
/// rank) is accepted, so Moser's bound still holds.
fn kernel_balance(
    domain: &Fractions,
    constants: &BalanceConstants,
    a: &[Vec<Fraction>],
    leading: &[Vec<Rational>],
    order: i64,
    rank: usize,
) -> Option<(Vec<Vec<Fraction>>, Balance, usize)> {
    use algebra::rational_eigen as q;
    let n = a.len();
    let kernel = q::nullspace(leading.to_vec());
    if kernel.is_empty() || order >= -1 {
        return None;
    }
    // An index where `u_k` is one and every other vector zero, so
    // `e_(f_j)^T u_k = delta_jk`: its free index at least (no balance
    // otherwise).
    let free = (0..kernel.len())
        .map(|k| {
            (0..n).find(|&i| {
                kernel[k][i].is_one()
                    && kernel
                        .iter()
                        .enumerate()
                        .all(|(l, u)| l == k || u[i].is_zero())
            })
        })
        .collect::<Option<Vec<_>>>()?;
    let subleading = typed::coefficients(a, order + 1);
    // A1 u_k for every k, once.
    let images = kernel
        .iter()
        .map(|u| q::apply(&subleading, u))
        .collect::<Vec<_>>();
    let new_rank = |subset: &[usize]| -> usize {
        // (I - P)(A0 + A1 P): P M = sum_k u_k M[f_k, :].
        let mut m = leading.to_vec();
        for &k in subset {
            for i in 0..n {
                if !images[k][i].is_zero() {
                    m[i][free[k]] = &m[i][free[k]] + &images[k][i];
                }
            }
        }
        let rows = subset
            .iter()
            .map(|&k| m[free[k]].clone())
            .collect::<Vec<_>>();
        for (&k, row) in subset.iter().zip(&rows) {
            for i in 0..n {
                if kernel[k][i].is_zero() {
                    continue;
                }
                for j in 0..n {
                    if !row[j].is_zero() {
                        m[i][j] = &m[i][j] - &(&kernel[k][i] * &row[j]);
                    }
                }
            }
        }
        typed::rank(&m)
    };
    let all = (0..kernel.len()).collect::<Vec<_>>();
    let mut best: Option<(usize, Vec<usize>)> = None;
    for subset in std::iter::once(all.clone()).chain(all.iter().map(|&k| vec![k])) {
        let r = new_rank(&subset);
        if r < rank && best.as_ref().is_none_or(|(old, _)| r < *old) {
            best = Some((r, subset));
            if r == 0 {
                break;
            }
        }
    }
    let (r, subset) = best?;
    let u = (0..n)
        .map(|i| {
            subset
                .iter()
                .map(|&k| kernel[k][i].clone())
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let v = subset
        .iter()
        .map(|&k| {
            (0..n)
                .map(|j| Rational::from(i64::from(j == free[k])))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let p = LowRank {
        u: domain.read_matrix(&q::write(&u))?,
        v: domain.read_matrix(&q::write(&v))?,
    };
    let candidate = balance_on_fractions(domain, constants, a, &p);
    // Accept only what the screening promised: the same order and a lower
    // rank, or a higher order.
    let (new_order, new_leading) = typed::leading(&candidate);
    let checked = if new_order >= -1 {
        0
    } else {
        typed::rank(&new_leading)
    };
    ((-new_order, checked) < (-order, rank)).then_some((candidate, Balance::Projector(p), r))
}

fn whole_matrix() -> bool {
    #[cfg(test)]
    return WHOLE_MATRIX.with(std::cell::Cell::get);
    #[cfg(not(test))]
    false
}

#[cfg(test)]
fn off_diagonal() -> OffDiagonal {
    OFF_DIAGONAL.with(std::cell::Cell::get)
}

/// The rows `rows` and columns `columns` of `a`.
fn sub_matrix(a: &[Vec<Fraction>], rows: &[usize], columns: &[usize]) -> Vec<Vec<Fraction>> {
    rows.iter()
        .map(|&i| columns.iter().map(|&j| a[i][j].clone()).collect())
        .collect()
}

/// The normalization of a system whose graph has the strongly connected
/// components `blocks` ([`components`], so `a` is block lower triangular in
/// their order), with `T = T_D G S` for
/// * `T_D = diag(T_1, ..., T_K)`: each diagonal block `A_pp` whose pole has
///   order two or more is normalized alone by Moser's balances
///   ([`moser_on_fractions`], within `max_balances` or its own
///   [`balance_budget`]); a block `p` becomes Fuchsian, `T_p^-1 (A_pp T_p -
///   T_p')`, and an off-diagonal block `(p, q)` becomes `T_p^-1 A_pq T_q`.
///   A zero block stays zero, so the system stays block lower triangular
///   with the same blocks.
/// * `G`, only under the tests' [`OffDiagonal::Sylvester`]: unipotent
///   gauges `I + B x^-k` in off-diagonal blocks, which remove their poles
///   of order two and more without moving any exponent
///   ([`sylvester_on_fractions`]).
/// * `S = diag(x^s)`: a diagonal shearing of the off-diagonal poles of
///   order two and more (of those left by resonances under the gauges).
///   With Fuchsian diagonal blocks and an acyclic block graph it always
///   exists.
///
/// An error of a diagonal block (an irreducibly irregular block, an
/// exhausted budget) is the result.
fn fuchsian_by_blocks(
    domain: &Fractions,
    x: &Atom,
    a: &[Vec<Fraction>],
    blocks: &[Vec<usize>],
    max_balances: Option<usize>,
    check: &dyn Fn() -> Result<()>,
) -> Option<Result<(Vec<Vec<Fraction>>, Vec<Vec<Fraction>>)>> {
    macro_rules! attempt {
        ($result:expr) => {
            match $result {
                Ok(value) => value,
                Err(error) => return Some(Err(error)),
            }
        };
    }
    let n = a.len();
    let t = now();
    // Step A: the diagonal blocks, each with its transformation and inverse
    // (none when the block is Fuchsian already).
    let mut forms = Vec::with_capacity(blocks.len());
    for block in blocks {
        attempt!(check());
        let sub = sub_matrix(a, block, block);
        if sub.iter().flatten().all(|f| order_of(f) >= -1) {
            forms.push((sub, None));
            continue;
        }
        let budget = max_balances.unwrap_or_else(|| balance_budget(&sub, MINIMUM_BALANCES));
        let (normal, transformation) =
            attempt!(moser_on_fractions(domain, x, sub, budget, false, check)?);
        let inverse = domain.inverse(transformation.clone())?;
        forms.push((normal, Some((transformation, inverse))));
    }
    trace(
        || {
            format!(
                "normalized {} of {} diagonal blocks",
                forms.iter().filter(|(_, t)| t.is_some()).count(),
                blocks.len()
            )
        },
        t,
    );
    // Step B: the block-diagonal change of basis.
    let mut b = vec![vec![domain.zero(); n]; n];
    let mut transformation = vec![vec![domain.zero(); n]; n];
    for (p, rows) in blocks.iter().enumerate() {
        attempt!(check());
        let (normal, form) = &forms[p];
        for (k, &i) in rows.iter().enumerate() {
            for (l, &j) in rows.iter().enumerate() {
                b[i][j] = normal[k][l].clone();
                transformation[i][j] = match form {
                    Some((t, _)) => t[k][l].clone(),
                    None if i == j => domain.one(),
                    None => domain.zero(),
                };
            }
        }
        for (q, columns) in blocks.iter().enumerate() {
            if p == q
                || rows
                    .iter()
                    .all(|&i| columns.iter().all(|&j| a[i][j].is_zero()))
            {
                continue;
            }
            let mut block = sub_matrix(a, rows, columns);
            if let Some((_, inverse)) = form {
                block = domain.matmul(inverse, &block);
            }
            if let Some((t, _)) = &forms[q].1 {
                block = domain.matmul(&block, t);
            }
            for (k, &i) in rows.iter().enumerate() {
                for (l, &j) in columns.iter().enumerate() {
                    b[i][j] = std::mem::replace(&mut block[k][l], domain.zero());
                }
            }
        }
    }
    trace(|| "changed basis by the diagonal blocks".into(), t);
    // Step C: the off-diagonal poles.
    #[cfg(test)]
    if off_diagonal() == OffDiagonal::Sylvester {
        attempt!(sylvester_on_fractions(
            domain,
            x,
            &mut b,
            &mut transformation,
            blocks,
            check
        )?);
        trace(
            || "removed the off-diagonal poles by unipotent gauges".into(),
            t,
        );
    }
    attempt!(check());
    let (normal, diagonal) = diagonal_on_fractions(domain, &b, x)?;
    trace(
        || {
            let orders = diagonal
                .iter()
                .enumerate()
                .map(|(i, row)| order_of(&row[i]))
                .collect::<Vec<_>>();
            format!(
                "sheared the remaining poles, span {}",
                orders.iter().max().unwrap_or(&0) - orders.iter().min().unwrap_or(&0)
            )
        },
        t,
    );
    let transformation = if diagonal
        .iter()
        .enumerate()
        .all(|(i, row)| row[i] == domain.one())
    {
        transformation
    } else {
        domain.matmul(&transformation, &diagonal)
    };
    Some(Ok((normal, transformation)))
}

/// Remove the poles of order two and more of the off-diagonal blocks of the
/// block lower triangular `b` (blocks `blocks`, Fuchsian diagonal blocks)
/// by unipotent gauges, as far as no resonance stops them, updating `b` and
/// the transformation `t` (`T <- T G`).
///
/// A gauge `G = I + N`, `N = B x^-k` in block `(p, q)`, `p > q`, has
/// `G^-1 = I - N` and `N A N = 0` (`A_qp = 0`), so `G^-1 (A G - G')` is
/// `A + A N - N A + k B x^(-k-1)`: block `(p, q)` becomes
/// `A_pq + A_pp N - N A_qq + k B x^(-k-1)`, the blocks `(r, q)`, `r > p`,
/// take `A_rp N` and the blocks `(p, s)`, `s < q`, take `-N A_qs`. With
/// `A_pp = R_p / x + O(1)`, `A_qq = R_q / x + O(1)` and `C` the coefficient of
/// `x^(-k-1)` of `A_pq`, the coefficient of `x^(-k-1)` vanishes when
/// `(R_p + k) B - B R_q = -C`, a Sylvester equation with a unique rational
/// solution unless an eigenvalue of `R_q` less one of `R_p` is `k`. Each
/// gauge raises the order of `A_pq` by one; the other blocks it changes
/// are farther from the diagonal (`r - q`, `p - s > p - q`), so the blocks
/// are taken by increasing distance `p - q`. A resonant block keeps its
/// remaining poles for the diagonal shearing. No exponent moves.
#[cfg(test)]
fn sylvester_on_fractions(
    domain: &Fractions,
    x: &Atom,
    b: &mut [Vec<Fraction>],
    t: &mut [Vec<Fraction>],
    blocks: &[Vec<usize>],
    check: &dyn Fn() -> Result<()>,
) -> Option<Result<()>> {
    use algebra::rational_eigen as q;
    let residues = blocks
        .iter()
        .map(|block| typed::coefficients(&sub_matrix(b, block, block), -1))
        .collect::<Vec<_>>();
    let constant = |c: &Rational| domain.read(&Atom::num(c.clone()));
    for distance in 1..blocks.len() {
        for p in distance..blocks.len() {
            let qb = p - distance;
            let (rows, columns) = (&blocks[p], &blocks[qb]);
            loop {
                if let Err(error) = check() {
                    return Some(Err(error));
                }
                let order = rows
                    .iter()
                    .flat_map(|&i| columns.iter().map(move |&j| (i, j)))
                    .map(|(i, j)| order_of(&b[i][j]))
                    .min()
                    .unwrap_or(0);
                if order >= -1 {
                    break;
                }
                let k = -order - 1;
                let (mp, mq) = (rows.len(), columns.len());
                // (R_p + k) B - B R_q = -C, unknowns B[i][l] at i mq + l.
                let unknowns = mp * mq;
                let mut system = vec![vec![Rational::zero(); unknowns + 1]; unknowns];
                for i in 0..mp {
                    for l in 0..mq {
                        let row = &mut system[i * mq + l];
                        for j in 0..mp {
                            row[j * mq + l] = &row[j * mq + l] + &residues[p][i][j];
                        }
                        row[i * mq + l] = &row[i * mq + l] + &Rational::from(k);
                        for j in 0..mq {
                            row[i * mq + j] = &row[i * mq + j] - &residues[qb][j][l];
                        }
                        row[unknowns] = -typed::laurent(&b[rows[i]][columns[l]], order);
                    }
                }
                let (reduced, pivots) = q::rref(system);
                if pivots.len() != unknowns || pivots.iter().enumerate().any(|(i, &c)| c != i) {
                    // Resonant: the diagonal shearing takes the rest.
                    break;
                }
                let solution = (0..mp)
                    .map(|i| {
                        (0..mq)
                            .map(|l| reduced[i * mq + l][unknowns].clone())
                            .collect::<Vec<_>>()
                    })
                    .collect::<Vec<_>>();
                let power = domain.read(&x.clone().pow(-k))?;
                // N = B x^-k as fractions, and the update -N' = k B x^(-k-1).
                let mut gauge = Vec::with_capacity(mp);
                for row in &solution {
                    let mut out = Vec::with_capacity(mq);
                    for c in row {
                        out.push(if c.is_zero() {
                            domain.zero()
                        } else {
                            domain.mul(&constant(c)?, &power)
                        });
                    }
                    gauge.push(out);
                }
                let derivative = domain.read(&(Atom::num(k) / x.clone().pow(k + 1)))?;
                // Blocks (r, q), r >= p: A_rp N, from the unchanged column block p.
                for rb in p..blocks.len() {
                    for &i in &blocks[rb] {
                        if rows.iter().all(|&j| b[i][j].is_zero()) {
                            continue;
                        }
                        for (l, &c) in columns.iter().enumerate() {
                            let mut sum = domain.zero();
                            for (j, &r) in rows.iter().enumerate() {
                                if !b[i][r].is_zero() && !gauge[j][l].is_zero() {
                                    domain.add_mul_assign(&mut sum, &b[i][r], &gauge[j][l]);
                                }
                            }
                            if !sum.is_zero() {
                                b[i][c] = domain.add(&b[i][c], &sum);
                            }
                        }
                    }
                }
                // Blocks (p, s), s <= q: -N A_qs, from the row block q (its
                // block (q, q) is unchanged above, as A_qp = 0).
                for sb in 0..=qb {
                    for &c in &blocks[sb] {
                        if columns.iter().all(|&j| b[j][c].is_zero()) {
                            continue;
                        }
                        for (i, &r) in rows.iter().enumerate() {
                            let mut sum = domain.zero();
                            for (j, &m) in columns.iter().enumerate() {
                                if !gauge[i][j].is_zero() && !b[m][c].is_zero() {
                                    domain.add_mul_assign(&mut sum, &gauge[i][j], &b[m][c]);
                                }
                            }
                            if !sum.is_zero() {
                                b[r][c] = domain.sub(&b[r][c], &sum);
                            }
                        }
                    }
                }
                for (i, &r) in rows.iter().enumerate() {
                    for (l, &c) in columns.iter().enumerate() {
                        if !solution[i][l].is_zero() {
                            let term = domain.mul(&constant(&solution[i][l])?, &derivative);
                            b[r][c] = domain.add(&b[r][c], &term);
                        }
                    }
                }
                // T <- T G: column block q takes T[:, p] N.
                for row in t.iter_mut() {
                    if rows.iter().all(|&j| row[j].is_zero()) {
                        continue;
                    }
                    for (l, &c) in columns.iter().enumerate() {
                        let mut sum = domain.zero();
                        for (j, &r) in rows.iter().enumerate() {
                            if !row[r].is_zero() && !gauge[j][l].is_zero() {
                                domain.add_mul_assign(&mut sum, &row[r], &gauge[j][l]);
                            }
                        }
                        if !sum.is_zero() {
                            row[c] = domain.add(&row[c], &sum);
                        }
                    }
                }
            }
        }
    }
    Some(Ok(()))
}

impl DifferentialSystem {
    /// Return (Fuchsian system, T) with old_y=T*new_y. First attempt diagonal
    /// shearing, then exact nilpotent rank-reducing balances. A search that does
    /// not find a decreasing balance reports an unsupported normalization.
    /// `max_balances` is a budget per normalized system, as in
    /// [`Self::fuchsian_form_with_context`].
    pub fn fuchsian_form(&self, max_balances: usize) -> Result<(Self, Vec<Vec<Atom>>)> {
        self.fuchsian_form_with_context(Some(max_balances), &RunContext::default())
    }

    /// [`Self::fuchsian_form`] within at most `max_balances` balances, or
    /// within [`balance_budget`] of at least [`MINIMUM_BALANCES`] when
    /// `None`, checking `context`'s cancellation between steps. The entries
    /// are read as fractions once, for the budget and the normalization.
    ///
    /// The budget is not a total. A system of fractions normalized block by
    /// block ([`fuchsian_on_fractions`]) gives each irregular diagonal block
    /// `max_balances` balances of its own, or its own [`balance_budget`] when
    /// `None`, so `K` such blocks may take up to `K * max_balances` balances
    /// in all; the whole-matrix paths (one component, or the atom loop) take
    /// at most `max_balances`, or the budget of the whole system when `None`.
    pub(crate) fn fuchsian_form_with_context(
        &self,
        max_balances: Option<usize>,
        context: &RunContext,
    ) -> Result<(Self, Vec<Vec<Atom>>)> {
        self.validate()?;
        let check = || context.cancellation.check();
        let t = now();
        let read = fractions(self);
        trace(|| format!("read fractions: {}", read.is_some()), t);
        let budget = max_balances.unwrap_or_else(|| {
            read.as_deref().map_or(MINIMUM_BALANCES, |read| {
                balance_budget(read, MINIMUM_BALANCES)
            })
        });
        if let Some(read) = read
            && let Some(normalized) =
                fuchsian_on_fractions(self.variable, read, max_balances, &check)
        {
            trace(|| "normalized on fractions".into(), t);
            #[cfg(test)]
            fraction_tests::ON_FRACTIONS.with(|count| count.set(count.get() + 1));
            return normalized;
        }
        trace(|| "normalizing on atoms".into(), t);
        let n = self.matrix.len();
        let x = Atom::var(self.variable);
        let mut system = self.clone();
        let mut transformation = identity(n);
        let max_balances = budget;
        for iteration in 0..=max_balances {
            check()?;
            if let Ok((normal, shifts)) = system.diagonal_fuchsian_form() {
                return Ok((normal, algebra::matmul(&transformation, &diagonal_of(&shifts, &x))));
            }
            if iteration == max_balances {
                break;
            }
            // The fractions of the entries, read once for both coefficients.
            let read = fractions(&system);
            let (order, coefficient) = match &read {
                Some(read) => leading_of(read),
                None => leading_on_atoms(&system)?,
            };
            let rank = algebra::rref(coefficient.clone()).1.len();
            let chains = nilpotent_chains(&coefficient)?;
            let (jordan, starts) = jordan_of(&chains, n);
            let inverse = self::inverse(&jordan)?;
            let subsets = chain_subsets(&chains);
            let mut best = None;
            for mask in 1..subsets {
                check()?;
                let balance = balance_of(&chain_projector(&jordan, &inverse, &starts, mask), &x);
                let candidate = system.change_basis(&balance)?;
                let (new_order, new_leading) = leading(&candidate)?;
                let new_rank = if new_order >= -1 {
                    0
                } else {
                    algebra::rref(new_leading).1.len()
                };
                let score = (-new_order, new_rank);
                if score < (-order, rank) && best.as_ref().is_none_or(|(old, _, _)| score < *old) {
                    best = Some((score, candidate, balance));
                }
            }
            if best.is_none() {
                let subleading = match &read {
                    Some(read) => coefficients_of(read, order + 1),
                    None => system
                        .matrix
                        .iter()
                        .map(|row| {
                            row.iter()
                                .map(|a| {
                                    Ok(a.series(system.variable, 0, order + 2)
                                        .map_err(|e| Error::Unsupported(e.to_string()))?
                                        .coefficient(Rational::from(order + 1))
                                        .unwrap_or_default())
                                })
                                .collect::<Result<_>>()
                        })
                        .collect::<Result<Vec<_>>>()?,
                };
                let projector = refined_projector(&chains, &subleading)?;
                let balance = balance_of(&projector, &x);
                let candidate = system.change_basis(&balance)?;
                let (new_order, new_leading) = leading(&candidate)?;
                let new_rank = if new_order >= -1 {
                    0
                } else {
                    algebra::rref(new_leading).1.len()
                };
                if (-new_order, new_rank) < (-order, rank) {
                    best = Some(((-new_order, new_rank), candidate, balance));
                }
            }
            let Some((_, next, balance)) = best else {
                return Err(Error::Unsupported(
                    "Moser projector did not reduce the singular rank".into(),
                ));
            };
            transformation = algebra::matmul(&transformation, &balance);
            system = next;
        }
        Err(Error::Limit(
            "Fuchsian normalization balance budget exhausted".into(),
        ))
    }
}

/// The least balance budget of a preparation
/// ([`DifferentialSystem::fuchsian_form_with_context`] without a budget).
pub(crate) const MINIMUM_BALANCES: usize = 32;

/// The balances [`DifferentialSystem::fuchsian_form`] may need at most for
/// the system of the fractions `read`, for the preparation's budget. Each
/// balance it applies lowers the pair (pole order, rank of the leading
/// coefficient) lexicographically, and below order -1 that pair takes at
/// most `(n + 1)` values per order, so a system with a pole of order `p` at
/// zero takes at most `(p - 1)(n + 1)` balances. Never below `minimum`.
pub(crate) fn balance_budget(read: &[Vec<Fraction>], minimum: usize) -> usize {
    let order = read.iter().flatten().map(order_of).min().unwrap_or(0);
    let pole = usize::try_from(-order).unwrap_or(0);
    pole.saturating_sub(1)
        .saturating_mul(read.len() + 1)
        .max(minimum)
}
