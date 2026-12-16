//! Resonant solves on systems of rational numbers: the exact structures
//! against the reduced row echelon form, solves of singular systems with
//! large entries (where the former absolute tolerance `10^-(bits/4)` took a
//! residue of the rounding for a pivot) against exact solutions, undecided
//! tests that ask for more precision, and a multi-logarithm resonant system
//! whose bases keep their digits at every precision, normal and strict.
use super::block_preparation_tests::residual_digits;
use super::resonant::{EXACT_RESONANCES, ResonantStructure, low, solve_any_with_scales};
use super::*;
use crate::algebra::rational_eigen as q;

pub(super) struct Stream(pub(super) u64);
impl Stream {
    pub(super) fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0 >> 33
    }
    pub(super) fn int(&mut self, range: i64) -> i64 {
        (self.next() % (2 * range as u64 + 1)) as i64 - range
    }
}

pub(super) fn int(v: i64) -> Rational {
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
pub(super) fn conjugation(s: &mut Stream, n: usize, digits: u32) -> (Vec<Vec<Rational>>, Vec<Vec<Rational>>) {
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
pub(super) fn residue_of(t: &(Vec<Vec<Rational>>, Vec<Vec<Rational>>)) -> Vec<Vec<Rational>> {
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

pub(super) fn residue(s: &mut Stream, digits: u32) -> Vec<Vec<Rational>> {
    residue_of(&conjugation(s, 6, digits))
}
pub(super) fn shifted(r: &[Vec<Rational>], shift: &Rational) -> Vec<Vec<Rational>> {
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
pub(super) fn coupled(m: &[Vec<Rational>], count: usize) -> Vec<Vec<Rational>> {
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
pub(super) fn exact_solution(s: &[Vec<Rational>], b: &[Rational]) -> Option<Vec<Rational>> {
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

pub(super) fn rounded(p: Precision, a: &[Vec<Rational>]) -> Vec<Vec<C>> {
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
pub(super) fn agreement(p: Precision, x: &[C], expected: &[Rational]) -> f64 {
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
                    Err(Error::InsufficientPrecision { minimum_bits, context }) => {
                        eprintln!("{label}: asks for {minimum_bits} bits ({context})");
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

// ---------------------------------------------------------------------------
// Review Y adversarial tests.
// ---------------------------------------------------------------------------

/// Review Y: the majorant solve gives every right-hand-side row the scale
/// `||b||_inf`. A row whose own entries are exact and of unit size, but whose
/// neighbour is `2^(bits/2 + 1)` times larger, has its genuine (exactly
/// representable, error-free) inconsistency taken for a rounding residue:
/// `M = diag(1, 0)`, `b = (K, 1)` needs a logarithm, and `solve_any` returns
/// a basis without it. The exact structure rejects the same system.
#[test]
fn review_y_scalar_rhs_majorant_masks_a_genuine_inconsistency() {
    let context = RunContext::default();
    for bits in [128u32, 216, 333] {
        let p = Precision { bits };
        let k = p.powi(&p.i(2), i64::from(bits / 2 + 1));
        let a = vec![vec![p.i(1), p.zero()], vec![p.zero(), p.zero()]];
        let b = vec![k.clone(), p.i(1)];
        let shift = p.real(1);
        let majorant = solve_any(p, a.clone(), b.clone(), &shift, &context);
        let m = vec![vec![int(1), int(0)], vec![int(0), int(0)]];
        let structure = ResonantStructure::new(&m, 1, &context).unwrap();
        let exact = structure.solve(p, &a, &b, &shift, &context);
        eprintln!(
            "{bits} bits: majorant solve {:?}; exact structure {:?}",
            majorant.as_ref().map(|_| "Ok"),
            exact.as_ref().map(|_| "Ok")
        );
        assert!(matches!(exact, Err(Error::Numerical(_))), "{bits}: exact");
        assert!(
            matches!(
                majorant,
                Err(Error::Numerical(_)) | Err(Error::InsufficientPrecision { .. })
            ),
            "{bits} bits: the majorant solve dropped a genuine logarithm: {majorant:?}"
        );
        // With per-row assembly scales, both solvers immediately reject the
        // decoupled inconsistency, while accepting a row that cancelled to
        // rounding noise of its own assembly (single-term left null vector).
        let scales = vec![low(&p.norm(&k)), low(&p.real(1))];
        let scaled_majorant =
            solve_any_with_scales(p, a.clone(), b.clone(), &shift, Some(&scales), &context);
        let scaled_exact =
            structure.solve_with_scales(p, &a, &b, &shift, Some(&scales), &context);
        assert!(matches!(scaled_majorant, Err(Error::Numerical(_))), "{bits}: scaled majorant");
        assert!(matches!(scaled_exact, Err(Error::Numerical(_))), "{bits}: scaled exact");

        let noise = p.powi(&p.i(2), -(i64::from(bits) - 2));
        let b_cancelled = vec![p.i(1), noise];
        let scales_cancelled = vec![low(&p.real(1)), low(&p.real(2))];
        let ok_majorant = solve_any_with_scales(
            p,
            a.clone(),
            b_cancelled.clone(),
            &shift,
            Some(&scales_cancelled),
            &context,
        )
        .expect("cancelled row should be consistent in majorant solve");
        let ok_exact = structure
            .solve_with_scales(p, &a, &b_cancelled, &shift, Some(&scales_cancelled), &context)
            .expect("cancelled row should be consistent in exact structure solve");
        assert_eq!(ok_majorant, vec![p.i(1), p.zero()]);
        assert_eq!(ok_exact, vec![p.i(1), p.zero()]);
    }
}

/// Review Y M3: a genuine trailing logarithm whose absolute magnitude sits
/// below the former `10^-(bits/4)` tolerance is kept by the relative scale test.
#[test]
fn review_y_m3_trailing_logarithm_uses_relative_order_scale() -> Result<()> {
    let x = symbol!("frobenius_review_y_m3::x");
    let xa = Atom::var(x);
    // `y' = (diag(0, 1)/x + [[0, 0], [10^-60, 0]]) y`: resonance at k = 1 adds
    // a genuine log term of magnitude `10^-60`, well below `10^-(bits/4)` at
    // 60 digits (`bits = 216`, `10^-54`).
    let tiny = Atom::num((0..60).fold(int(1), |k, _| &k * &Rational::from((1, 10))));
    let system = DifferentialSystem {
        variable: x,
        matrix: vec![
            vec![Atom::new(), Atom::new()],
            vec![tiny.clone(), Atom::num(1) / &xa],
        ],
    };
    let context = RunContext::default();
    let prepared = system.prepare_frobenius(&context)?;
    let p = Precision::decimal(60)?;
    let basis = prepared.evaluate(p, &ahash::HashMap::default(), 4, &context)?;
    let max_logs = basis
        .columns
        .iter()
        .flat_map(|c| &c.coefficients)
        .map(Vec::len)
        .max()
        .unwrap_or(0);
    assert_eq!(max_logs, 2, "tiny genuine trailing logarithm must not be trimmed");
    Ok(())
}

/// Review YZ2 H-1: a huge entry in one component (1e40) must never cause
/// trailing-log trimming to drop a genuine O(1) logarithm in another component
/// (at the resonant order or at later non-resonant orders), in normal or
/// strict mode, with exact structures on or off.
#[test]
fn review_yz2_h1_large_decoupled_component_does_not_trim_real_log() -> Result<()> {
    let x = symbol!("frobenius_review_yz2_h1::x");
    let xa = Atom::var(x);
    let huge = Atom::num((0..40).fold(int(1), |k, _| &k * &int(10)));
    let cases = [
        // Review YZ2's exact counterexample: R = diag(0, 1), C00 = 1e40, C10 = 1.
        vec![
            vec![huge.clone(), Atom::new()],
            vec![Atom::num(1), Atom::num(1) / &xa],
        ],
        // Harder case: at k=2..4 (non-resonant), component 1 itself holds 1e40
        // in log^0 and O(1) in log^1 (`next = [[0, 1e40], [0, 1]]`).
        vec![
            vec![Atom::new(), huge.clone()],
            vec![Atom::num(1), Atom::num(1) / &xa + Atom::num(1)],
        ],
    ];
    let context = RunContext::default();
    let p = Precision::decimal(60)?;
    let values = ahash::HashMap::default();
    for (ci, matrix) in cases.into_iter().enumerate() {
        let system = DifferentialSystem { variable: x, matrix };
        let prepared = system.prepare_frobenius(&context)?;
        for exact in [true, false] {
            for strict in [false, true] {
                let prev = EXACT_RESONANCES.with(|f| f.replace(exact));
                let basis = if strict {
                    prepared.evaluate_endpoint(p, &values, 4, &context)
                } else {
                    prepared.evaluate(p, &values, 4, &context)
                };
                EXACT_RESONANCES.with(|f| f.set(prev));
                let basis = basis?;
                let col0 = &basis.columns[0];
                assert_eq!(
                    col0.coefficients[1].len(),
                    2,
                    "case {ci} exact={exact} strict={strict}: k=1 resonant log was dropped"
                );
                assert!(
                    p.norm(&col0.coefficients[1][1][1]) > p.real(1) / 2,
                    "case {ci} exact={exact} strict={strict}: k=1 log coefficient lost"
                );
                if ci == 1 {
                    for k in 2..=4 {
                        assert_eq!(
                            col0.coefficients[k].len(),
                            2,
                            "case {ci} exact={exact} strict={strict}: k={k} non-resonant log was dropped"
                        );
                    }
                }
            }
        }
    }
    Ok(())
}

/// Review YZ2 M-1 and M-2: (a) the nonsingular fallback in `choose` refuses a
/// candidate below the forward-error floor `2^(-3*bits/4) * forward` (pure
/// noise) while still accepting a genuine small candidate that clears the
/// forward floor; (b) a single-row consistency test keeps an undecided band
/// `[2^(-7*bits/8) * s, 2^(-3*bits/4) * s]`.
#[test]
fn review_yz2_m1_and_m2_forward_floor_and_single_row_undecided_band() {
    let context = RunContext::default();
    for bits in [128u32, 216] {
        let p = Precision { bits };
        let bounds = super::resonant::Bounds::new(p);
        let one = low(&p.real(1));
        // M-1: `norm = 2^(-bits/2 + 4)` exceeds `zero * tight` (so Undecided,
        // not Zero) but sits far below `2^(-3*bits/4) * forward` when
        // `forward = 2^(bits/2)` (amplified rounding noise). The nonsingular
        // fallback must reject it as undecided rather than pivoting on noise.
        let noise_like = p.powi(&p.i(2), -i64::from(bits / 2) + 4).re;
        let big_forward = low(&p.powi(&p.i(2), i64::from(bits / 2)).re);
        assert_eq!(
            super::resonant::choose(&bounds, &[noise_like], &[&one], &[&big_forward], true),
            (None, true),
            "{bits} bits: M-1 nonsingular fallback accepted a candidate below forward floor"
        );
        // Conversely, an Undecided candidate `2^(-bits/3)` with `forward = 1`
        // clearly clears `2^(-3*bits/4) * 1` and IS accepted on the nonsingular
        // path.
        let safe_small = p.powi(&p.i(2), -i64::from(bits / 3)).re;
        assert_eq!(
            super::resonant::choose(&bounds, &[safe_small], &[&one], &[&one], true),
            (Some(0), false),
            "{bits} bits: M-1 nonsingular fallback rejected a safe candidate"
        );

        // M-2: single-row consistency test with remainder at 2^(-13*bits/16) * s
        // (strictly inside (2^(-7*bits/8), 2^(-3*bits/4))) must be Undecided.
        let m_sing = vec![vec![int(1), int(0)], vec![int(0), int(0)]];
        let sing = ResonantStructure::new(&m_sing, 1, &context).unwrap();
        let a_sing = vec![vec![p.i(1), p.zero()], vec![p.zero(), p.zero()]];
        let mid = p.powi(&p.i(2), -i64::from(13 * bits / 16));
        let b_mid = vec![p.i(1), mid];
        let scales = vec![low(&p.real(1)), low(&p.real(1))];
        let res_exact = sing.solve_with_scales(p, &a_sing, &b_mid, &p.real(1), Some(&scales), &context);
        let res_maj = solve_any_with_scales(p, a_sing, b_mid, &p.real(1), Some(&scales), &context);
        assert!(
            matches!(res_exact, Err(Error::InsufficientPrecision { .. })),
            "{bits} bits: M-2 exact expected InsufficientPrecision, got {res_exact:?}"
        );
        assert!(
            matches!(res_maj, Err(Error::InsufficientPrecision { .. })),
            "{bits} bits: M-2 majorant expected InsufficientPrecision, got {res_maj:?}"
        );
    }
}

/// Review Y: end-to-end against the exact rational recurrence. For sheared
/// residues (`10^digits` shears, entries up to about `10^(2 digits)`) at low
/// working precision, every numerical evaluation, exact structures on and
/// off, normal and strict, must either ask for more precision or agree with
/// `exact_coefficients` in its logarithm counts and to a sane number of digits.
#[test]
fn review_y_resonant_bases_against_the_exact_recurrence() -> Result<()> {
    let x = symbol!("frobenius_review_y::x");
    let xa = Atom::var(x);
    let order = 4;
    let mut silent = Vec::new();
    let (mut ok, mut declined) = (0, 0);
    for (seed, shear) in [(29u64, 8u32), (31, 11), (37, 14), (41, 17), (43, 20)] {
        let mut s = Stream(seed);
        let t = conjugation(&mut s, 6, shear);
        let r = residue_of(&t);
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
        let limits = ExactFrobeniusLimits {
            max_coefficient_bits: 1_048_576,
            max_scalar_cells: 32_000_000,
            ..Default::default()
        };
        let exact = match prepared.exact_coefficients_with_elimination(
            order,
            &limits,
            ExactEliminationMode::ObservedSparse,
            &context,
        ) {
            Ok(exact) => exact,
            Err(e) => {
                eprintln!("shear {shear}: no exact reference: {e}");
                continue;
            }
        };
        let values = ahash::HashMap::default();
        for digits in [30u32, 40, 50, 60, 80, 100, 120, 160] {
            let p = Precision::decimal(digits)?;
            let reference = exact.numerical(Precision { bits: p.bits + 2000 });
            for flag in [true, false] {
                for strict in [false, true] {
                    let label =
                        format!("shear {shear}, {digits} digits, exact {flag}, strict {strict}");
                    let previous = EXACT_RESONANCES.with(|f| f.replace(flag));
                    let basis = if strict {
                        prepared.evaluate_endpoint(p, &values, order, &context)
                    } else {
                        prepared.evaluate(p, &values, order, &context)
                    };
                    EXACT_RESONANCES.with(|f| f.set(previous));
                    let basis = match basis {
                        Ok(b) => b,
                        Err(Error::InsufficientPrecision { .. }) => {
                            declined += 1;
                            continue;
                        }
                        Err(e) => {
                            silent.push(format!("{label}: error {e}"));
                            continue;
                        }
                    };
                    ok += 1;
                    let q = Precision { bits: p.bits + 2000 };
                    let mut worst = f64::INFINITY;
                    let mut log_mismatch = Vec::new();
                    for (ci, (col, rcol)) in basis.columns.iter().zip(&reference.columns).enumerate() {
                        for (k, (logs, rlogs)) in col.coefficients.iter().zip(&rcol.coefficients).enumerate() {
                            let nonzero = |rows: &Vec<Vec<C>>| {
                                rows.iter().rposition(|row| row.iter().any(|v| !v.is_zero())).map_or(0, |i| i + 1)
                            };
                            if nonzero(logs) != nonzero(rlogs) {
                                log_mismatch.push((ci, k, nonzero(logs), nonzero(rlogs)));
                            }
                            let len = logs.len().max(rlogs.len());
                            let get = |rows: &Vec<Vec<C>>, l: usize, i: usize| {
                                rows.get(l).map(|row| q.round(&row[i])).unwrap_or_else(|| q.zero())
                            };
                            let (mut scale, mut error) = (q.real(0), q.real(0));
                            for l in 0..len {
                                for i in 0..6 {
                                    let u = get(logs, l, i);
                                    let v = get(rlogs, l, i);
                                    let nv = q.norm(&v);
                                    if nv > scale {
                                        scale = nv;
                                    }
                                    let e = q.norm(&q.sub(&u, &v));
                                    if e > error {
                                        error = e;
                                    }
                                }
                            }
                            if scale > q.real(0) {
                                let d = if error == q.real(0) {
                                    f64::from(digits)
                                } else {
                                    -(error / scale).to_f64().log10()
                                };
                                worst = worst.min(d);
                            }
                        }
                    }
                    eprintln!("{label}: worst coefficient agreement {worst:.1} digits; log mismatches {log_mismatch:?}");
                    if !log_mismatch.is_empty() || worst < 3.0 {
                        silent.push(format!("{label}: {worst:.1} digits, logs {log_mismatch:?}"));
                    }
                }
            }
        }
    }
    eprintln!("{ok} evaluated, {declined} asked for more precision; silent failures: {silent:#?}");
    assert!(silent.is_empty(), "{silent:#?}");
    Ok(())
}
