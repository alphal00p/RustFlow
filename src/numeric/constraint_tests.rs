//! The block-decoupled constraint solve returns the values of the full
//! Gauss-Jordan elimination, including its pivot choices among equal norms,
//! its failures and its refinement hints.
use super::*;

/// A deterministic stream of small integers.
struct Stream(u64);
impl Stream {
    fn next(&mut self, range: i64) -> i64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((self.0 >> 33) % (2 * range as u64 + 1)) as i64 - range
    }
}

fn same(p: Precision, a: &[ComplexFloat], b: &[ComplexFloat]) -> bool {
    a.len() == b.len()
        && a.iter()
            .zip(b)
            .all(|(x, y)| x.re == y.re && x.im == y.im && p.finite(x) == p.finite(y))
}

/// Compare the sparse solve with the full elimination on the dense rows.
fn compare(p: Precision, rows: &[ConstraintRow], rhs: &[ComplexFloat], columns: usize, label: &str) {
    let dense = rows
        .iter()
        .map(|row| {
            let mut dense = vec![p.zero(); columns];
            for (j, v) in row {
                dense[*j] = v.clone();
            }
            dense
        })
        .collect::<Vec<_>>();
    let digits = p.bits / 5;
    let full = solve_dense_constraints(p, dense.clone(), rhs.to_vec(), columns, digits);
    let sparse = solve_sparse_constraints(p, rows.to_vec(), rhs.to_vec(), columns, digits);
    let wrapper = solve_constraints_with_precision_hint(p, dense, rhs.to_vec(), columns, digits);
    for (name, other) in [("sparse", sparse), ("dense entry", wrapper)] {
        match (&full, &other) {
            (Ok(x), Ok(y)) => assert!(same(p, x, y), "{label}: {name} solution"),
            (Err(x), Err(y)) => {
                assert_eq!(x.error.to_string(), y.error.to_string(), "{label}: {name}");
                assert_eq!(
                    x.refined_precision.map(|p| p.bits),
                    y.refined_precision.map(|p| p.bits),
                    "{label}: {name} refinement"
                );
                assert_eq!(x.residual_digits, y.residual_digits, "{label}: {name} residual");
            }
            _ => panic!("{label}: {name}: {:?} against {:?}", full.as_ref().err(), other.as_ref().err()),
        }
    }
}

/// Block-structured systems like the boundary match: each row lies in one
/// class of columns, with unit rows, zero rows, duplicated rows and equal
/// norms across classes, in shuffled order.
fn system(
    p: Precision,
    seed: u64,
    classes: &[usize],
    extra: usize,
) -> (Vec<ConstraintRow>, Vec<ComplexFloat>, usize) {
    let mut stream = Stream(seed);
    let columns = classes.iter().sum::<usize>();
    let mut start = 0;
    let mut rows: Vec<ConstraintRow> = Vec::new();
    let mut rhs = Vec::new();
    // A consistent solution, so most systems pass their residual check.
    let solution = (0..columns)
        .map(|_| p.add(&p.i(stream.next(5)), &p.mul(&p.complex(0, 1), &p.i(stream.next(5)))))
        .collect::<Vec<_>>();
    for &size in classes {
        for _ in 0..size + extra {
            let mut row = Vec::new();
            for j in start..start + size {
                let value = stream.next(3);
                if value != 0 {
                    let entry = p.scale(&p.complex(value, stream.next(2)), 1, 3);
                    row.push((j, entry));
                }
            }
            let value = row
                .iter()
                .fold(p.zero(), |s, (j, v)| p.add(&s, &p.mul(v, &solution[*j])));
            rows.push(row);
            rhs.push(value);
        }
        // A unit row and a duplicate with equal norms.
        rows.push(vec![(start, p.i(1))]);
        rhs.push(solution[start].clone());
        rows.push(rows[rows.len() - 2].clone());
        rhs.push(rhs[rhs.len() - 2].clone());
        start += size;
    }
    // A zero row with a zero right-hand side.
    rows.push(Vec::new());
    rhs.push(p.zero());
    // Shuffle deterministically.
    let mut order = (0..rows.len()).collect::<Vec<_>>();
    for i in (1..order.len()).rev() {
        let j = (stream.next(1000).unsigned_abs() as usize) % (i + 1);
        order.swap(i, j);
    }
    (
        order.iter().map(|&i| rows[i].clone()).collect(),
        order.iter().map(|&i| rhs[i].clone()).collect(),
        columns,
    )
}

#[test]
fn sparse_constraints_equal_the_full_elimination() {
    for digits in [30, 120] {
        let p = Precision::decimal(digits).unwrap();
        for seed in 0..12 {
            for (classes, extra) in [
                (vec![3, 2, 4], 1),
                (vec![1, 1, 1, 1], 0),
                (vec![6], 2),
                (vec![2, 5, 1, 3], 3),
            ] {
                let (rows, rhs, columns) = system(p, seed, &classes, extra);
                compare(p, &rows, &rhs, columns, &format!("{digits} digits, seed {seed}, {classes:?}"));
            }
        }
    }
}

#[test]
fn sparse_constraints_keep_failures_ties_and_hints() {
    let p = Precision::decimal(40).unwrap();
    let one = p.i(1);
    // Equal norms in one column: the full elimination pivots on the last.
    let rows = vec![
        vec![(0, one.clone()), (1, p.i(2))],
        vec![(0, p.neg(&one)), (1, p.i(3))],
        vec![(0, one.clone()), (1, p.i(5))],
        vec![(2, p.i(7))],
    ];
    let rhs = vec![p.i(3), p.i(2), p.i(6), p.i(7)];
    compare(p, &rows, &rhs, 3, "ties");
    // Rank deficiency: an unfixed constant.
    compare(p, &rows[..2], &rhs[..2], 3, "deficient");
    // More columns than rows ends the elimination early.
    compare(p, &rows[3..], &rhs[3..], 3, "short");
    // Inconsistent equations, with and without a homogeneous large row.
    let mut inconsistent = rows.clone();
    inconsistent.push(vec![(2, p.i(7))]);
    let mut values = rhs.clone();
    values.push(p.i(8));
    compare(p, &inconsistent, &values, 3, "inconsistent");
    let homogeneous = vec![
        vec![(0, one.clone())],
        vec![(0, p.i(1_000_000))],
        vec![(1, one.clone())],
    ];
    let tiny = p.parse("1e-30", "0").unwrap();
    compare(p, &homogeneous, &[tiny, p.zero(), p.i(1)], 2, "homogeneous");
    // Explicit zero entries and an empty system column.
    let zeros = vec![vec![(0, p.zero()), (1, one.clone())], vec![(0, one.clone()), (1, p.zero())]];
    compare(p, &zeros, &[p.i(4), p.i(5)], 2, "explicit zeros");
    compare(p, &zeros, &[p.i(4), p.i(5)], 3, "empty column");
}

/// Rows of size `10^50` that are proportional in exact arithmetic leave
/// rounding near `10^-15` after elimination at 60 digits, far above a
/// 20-digit absolute tolerance. Taken as a pivot it fixes the second
/// constant from rounding alone, and the solution satisfies both equations,
/// so no residual check sees it. Both eliminations report the rank
/// deficiency instead.
#[test]
fn a_pivot_at_the_rounding_of_large_rows_is_rank_deficiency() {
    let p = Precision::decimal(60).unwrap();
    let s = p.powi(&p.i(10), 50);
    let third = p.div(&s, &p.i(3));
    let seventh = p.div(&s, &p.i(7));
    let rows: Vec<ConstraintRow> = vec![
        vec![(0, s.clone()), (1, third.clone())],
        vec![(0, seventh.clone()), (1, p.div(&third, &p.i(7)))],
    ];
    let rhs = vec![s.clone(), seventh.clone()];
    // The absolute test alone would take the eliminated entry as a pivot.
    let residue = p.sub(&p.div(&third, &p.i(7)), &p.mul(&seventh, &p.div(&third, &s)));
    assert!(p.norm(&residue) > p.tolerance(20), "{residue}");
    let dense = rows
        .iter()
        .map(|row| row.iter().map(|(_, v)| v.clone()).collect::<Vec<_>>())
        .collect::<Vec<_>>();
    for result in [
        solve_sparse_constraints(p, rows.clone(), rhs.clone(), 2, 20),
        solve_dense_constraints(p, dense, rhs.clone(), 2, 20),
    ] {
        match result {
            Err(ConstraintFailure {
                error: Error::IncompleteReduction(message),
                refined_precision,
                residual_digits: None,
            }) => {
                assert!(message.contains("fix 1 of 2"), "{message}");
                assert_eq!(refined_precision.map(|q| q.bits), Some(p.bits + 64));
            }
            other => panic!("{other:?}"),
        }
    }
    // The same rows at unit size keep their decisions: one pivot, no rounding hint.
    let unit = p.powi(&p.i(10), -50);
    let small = rows
        .iter()
        .map(|row| row.iter().map(|(j, v)| (*j, p.mul(v, &unit))).collect())
        .collect::<Vec<ConstraintRow>>();
    let small_rhs = rhs.iter().map(|v| p.mul(v, &unit)).collect::<Vec<_>>();
    assert!(matches!(
        solve_sparse_constraints(p, small, small_rhs, 2, 20),
        Err(ConstraintFailure {
            error: Error::IncompleteReduction(_),
            refined_precision: None,
            residual_digits: None,
        })
    ));
}

/// Inconsistent constraints report how far their largest relative residual
/// lies below the terms of its equation: about 68.3 digits for two values of
/// one constant, 7, that differ by `5e-69` relative (a residual the
/// precision could leave), 0.9 for 7 against 8 (a genuine inconsistency);
/// a rank deficiency reports none.
#[test]
fn inconsistent_constraints_report_how_far_their_residual_lies_below_its_terms() {
    let p = Precision::decimal(120).unwrap();
    let rows: Vec<ConstraintRow> = vec![vec![(0, p.i(1))], vec![(0, p.i(1))]];
    let near = p.mul(&p.i(7), &p.add(&p.i(1), &p.parse("5e-69", "0").unwrap()));
    for (rhs, below) in [(vec![p.i(7), near], 68.3), (vec![p.i(7), p.i(8)], 0.9)] {
        compare(p, &rows, &rhs, 1, "residual");
        let failure = solve_sparse_constraints(p, rows.clone(), rhs, 1, 71).unwrap_err();
        assert!(
            matches!(&failure.error, Error::Numerical(m) if m.starts_with("inconsistent asymptotic boundary constraints (1 of 2 equations violated;")),
            "{:?}",
            failure.error
        );
        let digits = failure.residual_digits.expect("a residual");
        assert!((digits - below).abs() < 0.05, "{digits} against {below}");
    }
    let deficient = solve_sparse_constraints(p, rows[..1].to_vec(), vec![p.i(7)], 2, 71).unwrap_err();
    assert_eq!(deficient.residual_digits, None);
}
