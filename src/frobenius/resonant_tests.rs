//! Resonant solves on systems of rational numbers: the exact structures
//! against the reduced row echelon form, solves of singular systems with
//! large entries (where the former absolute tolerance `10^-(bits/4)` took a
//! residue of the rounding for a pivot) against exact solutions, undecided
//! tests that ask for more precision, and a multi-logarithm resonant system
//! whose bases keep their digits at every precision, normal and strict.
use super::block_preparation_tests::residual_digits;
use super::resonant::{EXACT_RESONANCES, ResonantStructure};
use super::*;
use crate::algebra::rational_eigen as q;

struct Stream(u64);
impl Stream {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0 >> 33
    }
    fn int(&mut self, range: i64) -> i64 {
        (self.next() % (2 * range as u64 + 1)) as i64 - range
    }
}

fn int(v: i64) -> Rational {
    Rational::from(v)
}

/// The exact inverse of a nonsingular rational matrix.
fn inverse(a: &[Vec<Rational>]) -> Vec<Vec<Rational>> {
    let n = a.len();
    let augmented = a
        .iter()
        .enumerate()
        .map(|(i, row)| {
            let mut row = row.clone();
            row.extend((0..n).map(|j| int(i64::from(i == j))));
            row
        })
        .collect();
    let (reduced, pivots) = q::rref(augmented);
    assert_eq!(&pivots[..n], &(0..n).collect::<Vec<_>>()[..], "nonsingular");
    reduced.into_iter().map(|row| row[n..].to_vec()).collect()
}

/// A random conjugation `T`, with `T^-1`: an integer matrix times the
/// shears `I + K E` with `K = 10^digits` that couple masters 0 to 2, 1 to 4
/// and 3 to 5, so conjugated matrices have entries up to about `K^2`
/// in every row and column, as the residues of sheared normal forms have.
fn conjugation(s: &mut Stream, n: usize, digits: u32) -> (Vec<Vec<Rational>>, Vec<Vec<Rational>>) {
    let random = loop {
        let t = (0..n)
            .map(|_| (0..n).map(|_| int(s.int(4))).collect::<Vec<_>>())
            .collect::<Vec<_>>();
        if q::nullspace(t.clone()).is_empty() {
            break t;
        }
    };
    let mut shear = (0..n)
        .map(|i| (0..n).map(|j| int(i64::from(i == j))).collect::<Vec<_>>())
        .collect::<Vec<_>>();
    let k = (0..digits).fold(int(1), |k, _| &k * &int(10));
    for (i, j) in [(0, 2), (1, 4), (3, 5)] {
        shear[i][j] = k.clone();
    }
    let t = q::matmul(&random, &shear);
    let inverse = inverse(&t);
    (t, inverse)
}

/// A residue with the exponents `-1/3` (a Jordan block of two), `2/3`,
/// `5/3` (a Jordan block of two) and `1/7`: resonances at orders 1 and 2
/// whose solves need logarithms, conjugated by `t`.
fn residue_of(t: &(Vec<Vec<Rational>>, Vec<Vec<Rational>>)) -> Vec<Vec<Rational>> {
    let third = |k: i64| Rational::from((k, 3));
    let n = 6;
    let mut d = vec![vec![int(0); n]; n];
    for (i, value) in [
        third(-1),
        third(-1),
        third(2),
        third(5),
        third(5),
        Rational::from((1, 7)),
    ]
    .into_iter()
    .enumerate()
    {
        d[i][i] = value;
    }
    d[0][1] = int(1);
    d[3][4] = int(1);
    q::matmul(&q::matmul(&t.0, &d), &t.1)
}

fn residue(s: &mut Stream, digits: u32) -> Vec<Vec<Rational>> {
    residue_of(&conjugation(s, 6, digits))
}
fn shifted(r: &[Vec<Rational>], shift: &Rational) -> Vec<Vec<Rational>> {
    r.iter()
        .enumerate()
        .map(|(i, row)| {
            row.iter()
                .enumerate()
                .map(|(j, v)| if i == j { shift - v } else { &int(0) - v })
                .collect()
        })
        .collect()
}

/// `S(m, count)`, exactly.
fn coupled(m: &[Vec<Rational>], count: usize) -> Vec<Vec<Rational>> {
    let n = m.len();
    let size = n * count;
    let mut s = vec![vec![int(0); size]; size];
    for l in 0..count {
        for i in 0..n {
            for j in 0..n {
                s[l * n + i][l * n + j] = m[i][j].clone();
            }
            if l + 1 < count {
                s[l * n + i][(l + 1) * n + i] = int(l as i64 + 1);
            }
        }
    }
    s
}

/// The solution of `s x = b` with the unknowns without a pivot zero, or
/// `None` when `b` is inconsistent: the reduced row echelon form of `[s b]`.
fn exact_solution(s: &[Vec<Rational>], b: &[Rational]) -> Option<Vec<Rational>> {
    let size = s.len();
    let augmented = s
        .iter()
        .zip(b)
        .map(|(row, v)| {
            let mut row = row.clone();
            row.push(v.clone());
            row
        })
        .collect();
    let (reduced, pivots) = q::rref(augmented);
    if pivots.contains(&size) {
        return None;
    }
    let mut x = vec![int(0); size];
    for (row, &j) in reduced.iter().zip(&pivots) {
        x[j] = row[size].clone();
    }
    Some(x)
}

fn rounded(p: Precision, a: &[Vec<Rational>]) -> Vec<Vec<C>> {
    a.iter()
        .map(|row| row.iter().map(|v| p.rational(v)).collect())
        .collect()
}

/// The resonant solve as it was before: Gauss-Jordan elimination with an
/// absolute pivot and consistency tolerance `10^-(bits/4)`, for contrast.
fn former(p: Precision, mut a: Vec<Vec<C>>, mut b: Vec<C>) -> Option<Vec<C>> {
    let n = b.len();
    let tol = p.tolerance(p.bits / 4);
    let (mut row, mut pivots) = (0, Vec::new());
    for col in 0..n {
        if row == n {
            break;
        }
        let pivot = (row..n)
            .max_by(|&i, &j| p.norm(&a[i][col]).partial_cmp(&p.norm(&a[j][col])).unwrap())
            .unwrap();
        if p.norm(&a[pivot][col]) < tol {
            continue;
        }
        a.swap(row, pivot);
        b.swap(row, pivot);
        let v = a[row][col].clone();
        for j in col..n {
            a[row][j] = p.div(&a[row][j], &v);
        }
        b[row] = p.div(&b[row], &v);
        for i in 0..n {
            if i != row && a[i][col] != p.zero() {
                let f = a[i][col].clone();
                for j in col..n {
                    a[i][j] = p.sub(&a[i][j], &p.mul(&f, &a[row][j]));
                }
                b[i] = p.sub(&b[i], &p.mul(&f, &b[row]));
            }
        }
        pivots.push(col);
        row += 1;
    }
    if b[row..].iter().any(|v| p.norm(v) > tol) {
        return None;
    }
    let mut x = vec![p.zero(); n];
    for (i, &j) in pivots.iter().enumerate() {
        x[j] = b[i].clone();
    }
    Some(x)
}

/// Digits of agreement of `x` with the exact `expected`, relative to the
/// largest magnitude of `expected`.
fn agreement(p: Precision, x: &[C], expected: &[Rational]) -> f64 {
    let scale = expected
        .iter()
        .map(|v| p.norm(&p.rational(v)))
        .fold(p.real(0), |m, v| if v > m { v } else { m });
    let error = x
        .iter()
        .zip(expected)
        .map(|(u, v)| p.norm(&p.sub(u, &p.rational(v))))
        .fold(p.real(0), |m, v| if v > m { v } else { m });
    if error == p.real(0) {
        return f64::from(p.bits) * std::f64::consts::LOG10_2;
    }
    -(error / scale).to_f64().log10()
}

#[test]
fn exact_structures_are_those_of_the_reduced_row_echelon_form() {
    let context = RunContext::default();
    let mut s = Stream(11);
    let mut deficient = 0;
    for trial in 0..12 {
        let r = residue(&mut s, (trial % 4) as u32 * 3);
        for shift in [
            Rational::from((2, 3)),
            Rational::from((5, 3)),
            Rational::from((1, 2)),
        ] {
            let m = shifted(&r, &shift);
            for count in 1..=3 {
                let s = coupled(&m, count);
                let structure = ResonantStructure::new(&m, count, &context).unwrap();
                let (_, pivots) = q::rref(s.clone());
                assert_eq!(
                    structure.pivots.iter().map(|p| p.0).collect::<Vec<_>>(),
                    pivots
                );
                assert_eq!(structure.pivots.len() + structure.null.len(), s.len());
                for w in &structure.null {
                    for j in 0..s.len() {
                        let sum = w.iter().fold(int(0), |t, (i, v)| &t + &(v * &s[*i][j]));
                        assert!(sum.is_zero(), "w S = 0");
                    }
                }
                let square = structure
                    .pivots
                    .iter()
                    .map(|&(_, i)| {
                        structure
                            .pivots
                            .iter()
                            .map(|&(j, _)| s[i][j].clone())
                            .collect()
                    })
                    .collect::<Vec<Vec<_>>>();
                assert!(
                    square.is_empty() || q::nullspace(square).is_empty(),
                    "nonsingular pivots"
                );
                deficient += usize::from(!structure.null.is_empty());
            }
        }
    }
    assert!(deficient >= 24, "{deficient}");
}

/// Singular resonant systems with entries up to `10^18`: the exact
/// structure solves every consistent right-hand side to the working
/// precision and rejects every inconsistent one; the majorant solve agrees
/// or asks for more precision. The former tolerance took residues of the
/// rounding for pivots on these same systems.
#[test]
fn large_singular_resonant_systems_are_solved_without_dividing_by_residues() {
    let context = RunContext::default();
    let mut s = Stream(5);
    let (mut solved, mut declined, mut majorant_solved, mut majorant_declined) = (0, 0, 0, 0);
    let (mut former_wrong, mut former_inconsistent, mut inconsistent) = (0, 0, 0);
    for digits in [40u32, 60, 65, 80, 95] {
        let p = Precision::decimal(digits).unwrap();
        for trial in 0..8 {
            let r = residue(&mut s, 6 + (trial % 2) as u32 * 3);
            for (shift, count) in [
                (Rational::from((2, 3)), 1),
                (Rational::from((5, 3)), 2),
                (Rational::from((5, 3)), 3),
            ] {
                let m = shifted(&r, &shift);
                let exact = coupled(&m, count);
                let structure = ResonantStructure::new(&m, count, &context).unwrap();
                let system = rounded(p, &exact);
                let shift_size = p.norm(&p.rational(&shift));
                // A consistent right-hand side: the image of a vector.
                let x0 = (0..exact.len())
                    .map(|_| Rational::from((s.int(50), 7)))
                    .collect::<Vec<_>>();
                let b = q::apply(&exact, &x0);
                let expected = exact_solution(&exact, &b).expect("consistent");
                let rhs = b.iter().map(|v| p.rational(v)).collect::<Vec<_>>();
                let label = format!("{digits} digits, trial {trial}, shift {shift}, count {count}");
                // Below 80 digits the most ill-conditioned square systems
                // (condition near `10^36`) may ask for more precision.
                match structure.solve(p, &system, &rhs, &shift_size, &context) {
                    Ok(x) => {
                        let digits_of = agreement(p, &x, &expected);
                        assert!(
                            digits_of > f64::from(digits) / 2.0 - 4.0,
                            "{label}: {digits_of:.1} digits"
                        );
                        solved += 1;
                    }
                    Err(Error::InsufficientPrecision { minimum_bits, .. }) if digits < 80 => {
                        assert!(minimum_bits > p.bits, "{label}");
                        declined += 1;
                        continue;
                    }
                    Err(other) => panic!("{label}: {other}"),
                }
                match solve_any(p, system.clone(), rhs.clone(), &shift_size, &context) {
                    Ok(y) => {
                        let digits_of = agreement(p, &y, &expected);
                        assert!(
                            digits_of > f64::from(digits) / 2.0 - 4.0,
                            "{label}: majorants, {digits_of:.1} digits"
                        );
                        majorant_solved += 1;
                    }
                    Err(Error::InsufficientPrecision { minimum_bits, .. }) => {
                        assert!(minimum_bits > p.bits, "{label}");
                        majorant_declined += 1;
                    }
                    Err(other) => panic!("{label}: majorants: {other}"),
                }
                // The former rule: a silently wrong solution, or a consistent
                // system taken for inconsistent.
                match former(p, system.clone(), rhs.clone()) {
                    Some(y) if agreement(p, &y, &expected) > f64::from(digits) / 2.0 - 4.0 => {}
                    Some(_) => former_wrong += 1,
                    None => former_inconsistent += 1,
                }
                // An inconsistent right-hand side, when the system is singular.
                if !structure.null.is_empty() {
                    // `w b` becomes about `sum_j |w_j b_j|`: a value at any precision.
                    let mut b = b.clone();
                    let w = &structure.null[0];
                    let scale = w.iter().fold(int(1), |t, (j, v)| &t + &(v * &b[*j]).abs());
                    let (i, wi) = w[0].clone();
                    b[i] = &b[i] + &(&scale / &wi.abs());
                    let rhs = b.iter().map(|v| p.rational(v)).collect::<Vec<_>>();
                    assert!(
                        matches!(
                            structure.solve(p, &system, &rhs, &shift_size, &context),
                            Err(Error::Numerical(_))
                        ),
                        "{label}: inconsistent"
                    );
                    inconsistent += 1;
                }
            }
        }
    }
    eprintln!(
        "{solved} solved, {declined} declined; majorants solved {majorant_solved}, declined {majorant_declined}; \
         former tolerance silently wrong {former_wrong}, inconsistent {former_inconsistent}; {inconsistent} inconsistent rejected"
    );
    assert!(
        former_wrong >= 5,
        "the systems reach the former failure: {former_wrong}"
    );
    assert!(
        solved >= 100 && majorant_solved >= 20 && inconsistent >= 100,
        "{solved} {majorant_solved} {inconsistent}"
    );
}

/// A test the rounding does not decide asks for more precision, which
/// decides it: a pivot `2^(-bits/3)` of a matrix of unit scale, and a
/// consistency remainder `2^(-bits/3)` of unit terms.
#[test]
fn undecided_zero_tests_ask_for_more_precision_which_decides_them() {
    let context = RunContext::default();
    for bits in [128u32, 216, 333] {
        let p = Precision { bits };
        let small = p.powi(&p.i(2), -i64::from(bits / 3));
        let one = p.real(1);
        // A pivot: `S = [small]` with shift 1, majorant `1 + small`.
        let undecided = solve_any(p, vec![vec![small.clone()]], vec![p.i(1)], &one, &context);
        let Err(Error::InsufficientPrecision { minimum_bits, .. }) = undecided else {
            panic!("{bits} bits: {undecided:?}");
        };
        let q_ = Precision { bits: minimum_bits };
        let small_q = q_.powi(&q_.i(2), -i64::from(bits / 3));
        let x = solve_any(
            q_,
            vec![vec![small_q.clone()]],
            vec![q_.i(1)],
            &q_.real(1),
            &context,
        )
        .unwrap();
        assert_eq!(
            x[0],
            q_.div(&q_.i(1), &small_q),
            "{bits} bits: decided at {minimum_bits}"
        );
        // A remainder: `M = [[1, 1], [1, 1]]`, `b = (1, 1 + small)`.
        let m = vec![vec![int(1), int(1)], vec![int(1), int(1)]];
        let structure = ResonantStructure::new(&m, 1, &context).unwrap();
        let system = |p: Precision| rounded(p, &m);
        let rhs = |p: Precision, e: i64| vec![p.i(1), p.add(&p.i(1), &p.powi(&p.i(2), -e))];
        let third = i64::from(bits / 3);
        let undecided = structure.solve(p, &system(p), &rhs(p, third), &p.real(0), &context);
        let Err(Error::InsufficientPrecision { minimum_bits, .. }) = undecided else {
            panic!("{bits} bits: {undecided:?}");
        };
        let q_ = Precision { bits: minimum_bits };
        assert!(matches!(
            structure.solve(q_, &system(q_), &rhs(q_, third), &q_.real(0), &context),
            Err(Error::Numerical(_))
        ));
        // Below the zero bound the remainder is a residue: consistent.
        let tiny = i64::from(bits) * 9 / 10;
        let x = structure
            .solve(p, &system(p), &rhs(p, tiny), &p.real(0), &context)
            .unwrap();
        assert_eq!(x, vec![p.i(1), p.zero()]);
    }
}

/// `y' = (R / x + C / (1 - x)) y`, `T`-conjugated with entries up to about
/// `10^16` ([`conjugation`]): every evaluation at 60 to 200 digits, normal
/// and strict, solves the system to the working precision less a fixed
/// loss, or asks for more precision; never a basis with fewer digits.
#[test]
fn a_large_multi_logarithm_resonant_system_keeps_its_digits_at_every_precision() -> Result<()> {
    let x = symbol!("frobenius_resonant::x");
    let xa = Atom::var(x);
    let mut s = Stream(29);
    let t = conjugation(&mut s, 6, 8);
    let r = residue_of(&t);
    // The regular part conjugated alike: the system is `T A T^-1` of a system
    // with small entries, so its series converge as fast.
    let c0 = (0..6)
        .map(|_| (0..6).map(|_| int(s.int(3))).collect::<Vec<_>>())
        .collect::<Vec<_>>();
    let c = q::matmul(&q::matmul(&t.0, &c0), &t.1);
    let system = DifferentialSystem {
        variable: x,
        matrix: (0..6)
            .map(|i| {
                (0..6)
                    .map(|j| {
                        (Atom::num(r[i][j].clone()) / &xa
                            + Atom::num(c[i][j].clone()) / (Atom::num(1) - &xa))
                            .together()
                            .cancel()
                    })
                    .collect()
            })
            .collect(),
    };
    let context = RunContext::default();
    let prepared = system.prepare_frobenius(&context)?;
    let values = ahash::HashMap::default();
    let mut logs = 0;
    let mut declined = 0;
    for digits in [60u32, 65, 70, 80, 90, 95, 120, 200] {
        let p = Precision::decimal(digits)?;
        let z = p.rational(&Rational::from((1, 100_000)));
        for exact in [true, false] {
            for strict in [false, true] {
                let label = format!("{digits} digits, exact {exact}, strict {strict}");
                let previous = EXACT_RESONANCES.with(|flag| flag.replace(exact));
                let basis = if strict {
                    prepared.evaluate_endpoint(p, &values, 50, &context)
                } else {
                    prepared.evaluate(p, &values, 50, &context)
                };
                EXACT_RESONANCES.with(|flag| flag.set(previous));
                let basis = match basis {
                    Ok(basis) => basis,
                    Err(Error::InsufficientPrecision { minimum_bits, .. }) => {
                        eprintln!("{label}: asks for {minimum_bits} bits");
                        // The exact structures decide from 70 digits on, the majorants
                        // (conservative on this condition near `10^32`) from 120.
                        assert!(
                            minimum_bits > p.bits && digits < if exact { 70 } else { 120 },
                            "{label}"
                        );
                        declined += 1;
                        continue;
                    }
                    Err(other) => panic!("{label}: {other}"),
                };
                logs = logs.max(
                    basis
                        .columns
                        .iter()
                        .flat_map(|c| &c.coefficients)
                        .map(Vec::len)
                        .max()
                        .unwrap(),
                );
                let residual = residual_digits(&system, &basis, &z)?;
                eprintln!("{label}: residual {residual:.1} digits");
                assert!(
                    residual > f64::from(digits) - 25.0,
                    "{label}: residual {residual:.1} digits"
                );
            }
        }
    }
    assert!(logs >= 3, "the resonant solves add logarithms: {logs}");
    eprintln!("declined without exact structures: {declined}");
    Ok(())
}
