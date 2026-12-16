//! Reused eliminations of resonant systems ([`Elimination`],
//! [`ResonantFactors`]) against the elimination of every column
//! ([`reduce_registers`], [`ResonantStructure::solve_with_scales_and_bounds`]):
//! the same pivots, multipliers, values, scales and errors, bit for bit, on
//! sparse systems with structural zeros, coupled singular blocks, several
//! logarithms, several columns of one system, other systems of one
//! structure, other precisions and a cache too small to hold them.
use super::super::block_preparation_tests::residual_digits;
use super::super::resonant_tests::{
    Stream, agreement, coupled, exact_solution, int, residue, rounded, shifted,
};
use super::*;
use crate::algebra::rational_eigen as q;

/// The same value and precision, and for a nonzero value the same bits: only
/// the sign of a zero part may differ ([`Elimination`]).
fn same_float(a: &Float, b: &Float) -> bool {
    a.prec() == b.prec()
        && (a.is_zero() || a.as_raw().is_sign_negative() == b.as_raw().is_sign_negative())
        && (a == b || (a.as_raw().is_nan() && b.as_raw().is_nan()))
}

fn same(a: &C, b: &C) -> bool {
    same_float(&a.re, &b.re) && same_float(&a.im, &b.im)
}

fn same_all(a: &[C], b: &[C]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(x, y)| same(x, y))
}

fn same_scales(a: &[Float], b: &[Float]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(x, y)| same_float(x, y))
}

/// Solves, or errors, that agree: bit for bit, or of the same kind and text.
fn assert_same(
    label: &str,
    reference: &Result<(Vec<C>, Vec<Float>)>,
    factored: &Result<(Vec<C>, Vec<Float>)>,
) {
    match (reference, factored) {
        (Ok((x, s)), Ok((y, t))) => {
            assert!(same_all(x, y), "{label}: values differ");
            assert!(same_scales(s, t), "{label}: scales differ");
        }
        (Err(a), Err(b)) => assert_eq!(format!("{a:?}"), format!("{b:?}"), "{label}"),
        (a, b) => panic!("{label}: reference {:?} but factored {:?}", a.is_ok(), b.is_ok()),
    }
}

fn reset_stats() {
    DROPPED_FACTOR_STATS.with(|s| s.set(FactorStats::default()));
}

fn dropped_stats() -> FactorStats {
    DROPPED_FACTOR_STATS.with(std::cell::Cell::get)
}

/// A sparse exactly nonsingular `cols x cols` matrix of small integers,
/// block upper triangular before random row and column permutations (as
/// the residues of sector-ordered systems are), and `extra` further sparse
/// rows: a tall full-column-rank matrix with many structural zeros.
fn sparse_tall(s: &mut Stream, cols: usize, extra: usize) -> Vec<Vec<Rational>> {
    loop {
        let mut m = vec![vec![int(0); cols]; cols];
        let mut start = 0;
        while start < cols {
            let size = (1 + (s.next() % 4) as usize).min(cols - start);
            for i in start..start + size {
                for j in start..start + size {
                    if i == j || s.next() % 3 != 0 {
                        m[i][j] = int(s.int(5));
                    }
                }
                for j in start + size..cols {
                    if s.next() % 4 == 0 {
                        m[i][j] = int(s.int(9));
                    }
                }
            }
            start += size;
        }
        if !q::nullspace(m.clone()).is_empty() {
            continue;
        }
        for _ in 0..extra {
            m.push(
                (0..cols)
                    .map(|_| if s.next() % 3 == 0 { int(s.int(7)) } else { int(0) })
                    .collect(),
            );
        }
        let rows = m.len();
        let mut row_order = (0..rows).collect::<Vec<_>>();
        let mut col_order = (0..cols).collect::<Vec<_>>();
        for i in (1..rows).rev() {
            row_order.swap(i, (s.next() % (i as u64 + 1)) as usize);
        }
        for j in (1..cols).rev() {
            col_order.swap(j, (s.next() % (j as u64 + 1)) as usize);
        }
        return row_order
            .iter()
            .map(|&i| col_order.iter().map(|&j| m[i][j].clone()).collect())
            .collect();
    }
}

/// The elimination recorded once and replayed on a right-hand side is
/// `reduce_registers` on the same matrix and right-hand side, bit for bit:
/// pivots, undecided column, every reduced value (signs of zero included)
/// and every tight scale, on sparse tall systems with structural zeros,
/// zero entries carrying a shift majorant, and right-hand sides with and
/// without assembly majorants, at three precisions.
#[test]
fn recorded_eliminations_replay_reduce_registers_bit_for_bit() {
    let context = RunContext::default();
    let mut s = Stream(41);
    let mut checked = 0;
    for bits in [128u32, 216, 333] {
        let p = Precision { bits };
        for trial in 0..10 {
            let cols = 3 + trial * 3;
            let exact = sparse_tall(&mut s, cols, trial % 4);
            let rows = exact.len();
            // Irrational-looking entries: exact rationals scaled by 1/3 and 1/7.
            let a = exact
                .iter()
                .map(|row| {
                    row.iter()
                        .map(|v| p.rational(&(v * &Rational::from((1, 3 + (trial as i64 % 5))))))
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>();
            let shift = p.real(trial as i64 % 3);
            // Diagonal entries: some zero entries carry the shift majorant.
            let diagonal = |i: usize, j: usize| (i + 2 * j + trial) % 5 == 0;
            let elimination = Elimination::new(
                p,
                &a,
                matrix_majorants(p, &a, &shift, diagonal),
                &context,
            )
            .expect("loads")
            .unwrap();
            for column in 0..4 {
                let b = (0..rows)
                    .map(|i| {
                        if (i + column) % 5 == 0 {
                            if column % 2 == 0 { p.zero() } else { p.neg(&p.zero()) }
                        } else {
                            p.complex(s.int(40), if column == 3 { s.int(9) } else { 0 })
                        }
                    })
                    .map(|v| p.div(&v, &p.i(7)))
                    .collect::<Vec<_>>();
                let scales = (column % 2 == 1).then(|| {
                    (0..rows)
                        .map(|i| low(&p.real(1 + (i as i64 * 7 + column as i64) % 13)))
                        .collect::<Vec<_>>()
                });
                let start = majorants(p, &a, &b, &shift, scales.as_deref(), diagonal, true);
                let reference = reduce_registers(p, &a, &b, start, &context)
                    .expect("loads")
                    .unwrap();
                let (mb_tight, mb_forward) = rhs_majorants(p, &b, scales.as_deref());
                let replayed = elimination
                    .apply(p, &b, mb_tight, mb_forward, &context)
                    .expect("loads")
                    .unwrap();
                let label = format!("{bits} bits, trial {trial}, column {column}");
                assert_eq!(reference.pivots, replayed.pivots, "{label}");
                assert_eq!(reference.undecided_column, replayed.undecided_column, "{label}");
                assert_eq!(reference.remainder, replayed.remainder, "{label}");
                assert!(same_all(&reference.b, &replayed.b), "{label}: values");
                assert!(same_scales(&reference.mb_tight, &replayed.mb_tight), "{label}: scales");
                checked += 1;
            }
            // Fewer multipliers than the dense elimination's `rows x cols`.
            assert!(elimination.updates < rows * cols, "{}", elimination.updates);
        }
    }
    assert_eq!(checked, 120);
}

/// `M = [[B1, C], [0, B2]]` with both diagonal blocks singular and the
/// coupling `C` mapping the kernel of `B2` onto the obstruction of `B1`:
/// `w1 B1 = 0`, `B2 k2 = 0`, `w1 C k2 != 0`. A right-hand side may fail
/// `w1` on its own and still be consistent through `k2`; the left null space
/// of `M` is that of `B2` alone. Rows and columns permuted, with one to
/// three logarithms.
fn coupled_singular_blocks(s: &mut Stream, permute: bool) -> Vec<Vec<Rational>> {
    let b1 = [[1, 2, 0], [2, 4, 0], [0, 0, 3]];
    let b2 = [[1, -1, 0], [-2, 2, 0], [0, 0, 7]];
    let c = [[1, 0, 0], [0, 0, 0], [0, 0, 1]];
    let mut m = vec![vec![int(0); 6]; 6];
    for i in 0..3 {
        for j in 0..3 {
            m[i][j] = int(b1[i][j]);
            m[i][j + 3] = int(c[i][j]);
            m[i + 3][j + 3] = int(b2[i][j]);
        }
    }
    let mut order = (0..6).collect::<Vec<_>>();
    for i in (1..6).rev().filter(|_| permute) {
        order.swap(i, (s.next() % (i as u64 + 1)) as usize);
    }
    // A simultaneous permutation keeps `M = shift I - R` of this shape.
    order
        .iter()
        .map(|&i| order.iter().map(|&j| m[i][j].clone()).collect())
        .collect()
}

/// Every consistent right-hand side of the coupled singular blocks, also
/// those `w1` alone would reject, is solved by the recorded elimination as
/// by the elimination of every column, bit for bit, and to the exact
/// solution; every inconsistent one is rejected before any elimination.
/// One elimination serves every column of each system.
#[test]
fn coupled_singular_blocks_solve_through_the_lower_kernel_with_one_elimination() {
    let context = RunContext::default();
    let mut s = Stream(17);
    for bits in [128u32, 216] {
        let p = Precision { bits };
        for count in 1..=3 {
            let m = coupled_singular_blocks(&mut s, true);
            let exact = coupled(&m, count);
            let structure = Arc::new(ResonantStructure::new(&m, count, &context).unwrap());
            if count == 1 {
                assert_eq!(structure.null.len(), 1, "only B2's obstruction");
            }
            let system = rounded(p, &exact);
            // `M = shift I - R` with `shift = 3`.
            let shift = p.real(3);
            let factors = ResonantFactors::default();
            let (mut consistent, mut inconsistent) = (0, 0);
            for column in 0..12 {
                let x0 = (0..exact.len())
                    .map(|_| Rational::from((s.int(30), 1 + s.next() as i64 % 5)))
                    .collect::<Vec<_>>();
                let mut b = q::apply(&exact, &x0);
                if column % 4 == 3 {
                    // Off the left null space: inconsistent at every precision.
                    let (i, wi) = structure.null[0][0].clone();
                    b[i] = &b[i] + &(&int(1) / &wi);
                }
                let rhs = b.iter().map(|v| p.rational(v)).collect::<Vec<_>>();
                let label = format!("{bits} bits, count {count}, column {column}");
                let reference =
                    structure.solve_with_scales_and_bounds(p, &system, &rhs, &shift, None, &context);
                let factored =
                    structure.solve_factored(&factors, p, &system, &rhs, &shift, None, &context);
                assert_same(&label, &reference, &factored);
                match exact_solution(&exact, &b) {
                    Some(expected) => {
                        let (x, _) = factored.unwrap();
                        assert!(agreement(p, &x, &expected) > f64::from(bits) * 0.25, "{label}");
                        consistent += 1;
                    }
                    None => {
                        assert!(matches!(factored, Err(Error::Numerical(_))), "{label}");
                        inconsistent += 1;
                    }
                }
            }
            assert_eq!((consistent, inconsistent), (9, 3));
            let stats = factors.stats();
            assert_eq!(stats.eliminations, 1, "{bits} bits, count {count}: {stats:?}");
            assert_eq!(stats.hits, consistent - 1, "{bits} bits, count {count}: {stats:?}");
        }
    }
}

/// A right-hand side consistent only through the coupling: block 2 solved
/// on its own with its free unknown zero leaves block 1 inconsistent,
/// `w1 (b1 - C x2) != 0`, yet the whole system is consistent, through the
/// kernel of `B2`. The recorded elimination solves every such system as the
/// elimination of each column does, to the exact solution.
#[test]
fn a_lower_kernel_vector_satisfies_the_upper_obstruction() {
    let context = RunContext::default();
    let p = Precision { bits: 216 };
    let mut s = Stream(3);
    let m = coupled_singular_blocks(&mut s, false);
    let block = |rows: std::ops::Range<usize>, cols: std::ops::Range<usize>| {
        rows.map(|i| cols.clone().map(|j| m[i][j].clone()).collect::<Vec<_>>())
            .collect::<Vec<_>>()
    };
    let (b1, c, b2) = (block(0..3, 0..3), block(0..3, 3..6), block(3..6, 3..6));
    let structure = Arc::new(ResonantStructure::new(&m, 1, &context).unwrap());
    let factors = ResonantFactors::default();
    let shift = p.real(3);
    let system = rounded(p, &m);
    let mut blockwise_rejects = 0;
    for column in 0..20 {
        let x0 = (0..6).map(|_| int(s.int(9))).collect::<Vec<_>>();
        let b = q::apply(&m, &x0);
        let expected = exact_solution(&m, &b).expect("consistent");
        // Block by block, the lower block first with its free unknown zero.
        let x2 = exact_solution(&b2, &b[3..]).expect("B2 consistent");
        let c_x2 = q::apply(&c, &x2);
        let upper = (0..3).map(|i| &b[i] - &c_x2[i]).collect::<Vec<_>>();
        blockwise_rejects += usize::from(exact_solution(&b1, &upper).is_none());
        let rhs = b.iter().map(|v| p.rational(v)).collect::<Vec<_>>();
        let reference =
            structure.solve_with_scales_and_bounds(p, &system, &rhs, &shift, None, &context);
        let factored = structure.solve_factored(&factors, p, &system, &rhs, &shift, None, &context);
        assert_same(&format!("column {column}"), &reference, &factored);
        let (x, _) = factored.unwrap();
        assert!(agreement(p, &x, &expected) > 60.0, "column {column}");
    }
    assert!(blockwise_rejects >= 10, "{blockwise_rejects}");
    assert_eq!(factors.stats().eliminations, 1);
    assert_eq!(factors.stats().hits, 19);
}

/// A recorded elimination serves only the system it was recorded from: a
/// system of the same structure with one entry changed by an ulp, the same
/// system at another precision, and the same system with another shift
/// majorant each take their own elimination, and each solve equals the
/// elimination of that system. A cache too small for one elimination
/// records none; one that holds one drops the older system.
#[test]
fn eliminations_serve_only_equal_systems_and_respect_the_byte_limit() {
    let context = RunContext::default();
    let mut s = Stream(23);
    let r = residue(&mut s, 6);
    let shift_q = Rational::from((5, 3));
    let m = shifted(&r, &shift_q);
    let count = 2;
    let exact = coupled(&m, count);
    let structure = Arc::new(ResonantStructure::new(&m, count, &context).unwrap());
    let consistent_rhs = |s: &mut Stream, p: Precision| {
        let x0 = (0..exact.len())
            .map(|_| Rational::from((s.int(50), 7)))
            .collect::<Vec<_>>();
        q::apply(&exact, &x0)
            .iter()
            .map(|v| p.rational(v))
            .collect::<Vec<_>>()
    };
    let p = Precision::decimal(90).unwrap();
    let system = rounded(p, &exact);
    // An ulp off in one entry of a pivot column.
    let mut nudged = system.clone();
    let (column, _) = structure.pivots[0];
    let row = (0..exact.len())
        .find(|&i| !exact[i][column].is_zero())
        .unwrap();
    let ulp = p.powi(&p.i(2), -i64::from(p.bits) + 8);
    nudged[row][column] = p.add(&nudged[row][column], &p.mul(&nudged[row][column], &ulp));
    assert!(nudged[row][column] != system[row][column]);
    let shift = p.norm(&p.rational(&shift_q));
    let other_shift = p.real(2);
    let factors = ResonantFactors::default();
    let mut solves = 0;
    let high = Precision::decimal(120).unwrap();
    for (label, p, system, shift) in [
        ("first", p, system.clone(), shift.clone()),
        ("nudged", p, nudged.clone(), shift.clone()),
        ("shift", p, system.clone(), other_shift.clone()),
        ("precision", high, rounded(high, &exact), high.norm(&high.rational(&shift_q))),
    ] {
        for column in 0..3 {
            let rhs = consistent_rhs(&mut s, p);
            let reference =
                structure.solve_with_scales_and_bounds(p, &system, &rhs, &shift, None, &context);
            let factored = structure.solve_factored(&factors, p, &system, &rhs, &shift, None, &context);
            assert_same(&format!("{label}, column {column}"), &reference, &factored);
            solves += usize::from(reference.is_ok());
        }
    }
    let stats = factors.stats();
    assert_eq!(stats.eliminations, 4, "{stats:?}");
    assert_eq!(stats.hits, solves - 4, "{stats:?}");
    assert_eq!(stats.evicted, 0);
    // Returning to the first system finds it still recorded.
    let rhs = consistent_rhs(&mut s, p);
    let reference = structure.solve_with_scales_and_bounds(p, &system, &rhs, &shift, None, &context);
    let factored = structure.solve_factored(&factors, p, &system, &rhs, &shift, None, &context);
    assert_same("first again", &reference, &factored);
    assert_eq!(factors.stats().eliminations, 4);
    // No room: every solve eliminates.
    let none = ResonantFactors::new(1);
    for column in 0..3 {
        let rhs = consistent_rhs(&mut s, p);
        let reference =
            structure.solve_with_scales_and_bounds(p, &system, &rhs, &shift, None, &context);
        let factored = structure.solve_factored(&none, p, &system, &rhs, &shift, None, &context);
        assert_same(&format!("no room, column {column}"), &reference, &factored);
    }
    assert_eq!(none.stats().eliminations, 3);
    assert_eq!(none.stats().hits, 0);
    // Room for one: alternating systems drop each other.
    let one = {
        let probe = ResonantFactors::default();
        let rhs = consistent_rhs(&mut s, p);
        structure
            .solve_factored(&probe, p, &system, &rhs, &shift, None, &context)
            .unwrap();
        ResonantFactors::new(probe.bytes.get() + probe.bytes.get() / 2)
    };
    for round in 0..4 {
        let system = if round % 2 == 0 { &system } else { &nudged };
        let rhs = consistent_rhs(&mut s, p);
        let reference =
            structure.solve_with_scales_and_bounds(p, system, &rhs, &shift, None, &context);
        let factored = structure.solve_factored(&one, p, system, &rhs, &shift, None, &context);
        assert_same(&format!("room for one, round {round}"), &reference, &factored);
    }
    assert_eq!(one.stats().eliminations, 4);
    assert_eq!(one.stats().evicted, 3);
}

/// Undecided tests ask for more precision with the recorded eliminations as
/// without them, and the retry at that precision takes its own
/// elimination: a pivot below the zero bound of an exactly nonsingular
/// system, and a consistency remainder between the bounds.
#[test]
fn undecided_solves_retry_at_more_precision_with_their_own_elimination() {
    let context = RunContext::default();
    for bits in [128u32, 216, 333] {
        let p = Precision { bits };
        // `M = [[2^-e]]`, `e = 0.8 bits`: below the zero bound at `bits`,
        // a pivot at the precision the error asks for.
        let e = i64::from(bits) * 4 / 5;
        let m = vec![vec![(0..e).fold(int(1), |t, _| &t * &Rational::from((1, 2)))]];
        let structure = Arc::new(ResonantStructure::new(&m, 1, &context).unwrap());
        let factors = ResonantFactors::default();
        let mut p = p;
        let mut retries = 0;
        loop {
            let system = rounded(p, &m);
            let rhs = vec![p.i(1)];
            let one = p.real(1);
            let reference =
                structure.solve_with_scales_and_bounds(p, &system, &rhs, &one, None, &context);
            let factored = structure.solve_factored(&factors, p, &system, &rhs, &one, None, &context);
            assert_same(&format!("{} bits", p.bits), &reference, &factored);
            match factored {
                Err(Error::InsufficientPrecision { minimum_bits, .. }) => {
                    assert!(minimum_bits > p.bits);
                    p = Precision { bits: minimum_bits };
                    retries += 1;
                    assert!(retries < 4);
                }
                Ok((x, _)) => {
                    assert_eq!(x[0], p.div(&p.i(1), &system[0][0]));
                    break;
                }
                Err(other) => panic!("{other}"),
            }
        }
        assert!(retries >= 1, "{bits} bits decides at once");
        assert_eq!(factors.stats().eliminations, retries + 1);
        // A consistency remainder `2^(-bits/3)`: undecided before any
        // elimination, inconsistent at the precision it asks for.
        let m = vec![vec![int(1), int(1)], vec![int(1), int(1)]];
        let structure = Arc::new(ResonantStructure::new(&m, 1, &context).unwrap());
        let p = Precision { bits };
        let rhs = vec![p.i(1), p.add(&p.i(1), &p.powi(&p.i(2), -i64::from(bits / 3)))];
        let factors = ResonantFactors::default();
        let zero = p.real(0);
        let reference =
            structure.solve_with_scales_and_bounds(p, &rounded(p, &m), &rhs, &zero, None, &context);
        let factored =
            structure.solve_factored(&factors, p, &rounded(p, &m), &rhs, &zero, None, &context);
        assert_same(&format!("{bits} bits remainder"), &reference, &factored);
        assert!(matches!(factored, Err(Error::InsufficientPrecision { .. })));
        assert_eq!(factors.stats().eliminations, 0);
    }
}

/// A residue with the exponent `0` twice (semisimple: two columns without
/// logarithms), `1`, `2`, `-1/5` and `4/5`, conjugated by `t`: the two
/// columns of `0` solve the same system at orders 1 and 2, and `0` at order
/// 2 meets `1` at order 1 (shift `2`).
fn shared_residue(t: &(Vec<Vec<Rational>>, Vec<Vec<Rational>>)) -> Vec<Vec<Rational>> {
    let mut d = vec![vec![int(0); 6]; 6];
    for (i, value) in [int(0), int(0), int(1), int(2), Rational::from((-1, 5)), Rational::from((4, 5))]
        .into_iter()
        .enumerate()
    {
        d[i][i] = value;
    }
    q::matmul(&q::matmul(&t.0, &d), &t.1)
}

/// Bases of resonant systems, one with Jordan blocks and logarithms (orders
/// 1 and 2 resonant, columns of one eigenspace stepped together), one with
/// several columns and eigenspaces meeting at one system ([`shared_residue`]):
/// with the recorded eliminations every coefficient is the one the
/// elimination of every column gives (bit for bit but for the sign of a
/// zero part), normal, strict and with fixed-width sums (the real
/// recurrence), and the evaluations reuse eliminations.
#[test]
fn resonant_bases_with_recorded_eliminations_are_identical() -> Result<()> {
    for shared in [false, true] {
        resonant_bases_identical(shared)?;
    }
    Ok(())
}

/// The six-component resonant system of [`resonant_bases_identical`].
fn resonant_system(shared: bool) -> DifferentialSystem {
    let x = symbol!("frobenius_factor::x");
    let xa = Atom::var(x);
    let mut s = Stream(29);
    let t = super::super::resonant_tests::conjugation(&mut s, 6, 8);
    let r = if shared {
        shared_residue(&t)
    } else {
        super::super::resonant_tests::residue_of(&t)
    };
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
    system
}

fn resonant_bases_identical(shared: bool) -> Result<()> {
    let system = resonant_system(shared);
    let context = RunContext::default();
    let prepared = system.prepare_frobenius(&context)?;
    let values = ahash::HashMap::default();
    let mut compared = 0;
    reset_stats();
    for digits in [60u32, 80, 120] {
        let p = Precision::decimal(digits)?;
        for mode in ["normal", "strict", "fixed"] {
            let evaluate = |factored: bool| {
                let previous = FACTORED_RESONANCES.with(|flag| flag.replace(factored));
                FACTOR_CACHE_PEAK.with(|peak| peak.set(0));
                let basis = match mode {
                    "normal" => prepared.evaluate(p, &values, 40, &context),
                    "strict" => prepared.evaluate_endpoint(p, &values, 40, &context),
                    _ => prepared.evaluate_with_fixed_sums(p, &values, 40, &context),
                };
                FACTORED_RESONANCES.with(|flag| flag.set(previous));
                basis
            };
            let within = || {
                let peak = FACTOR_CACHE_PEAK.with(std::cell::Cell::get);
                assert!(peak <= factor_cache_limit(6, p), "{peak} bytes held");
            };
            let label = format!("{digits} digits, {mode}");
            let reference = evaluate(false);
            let factored = evaluate(true);
            within();
            match (&reference, &factored) {
                (Ok(a), Ok(b)) => {
                    assert_eq!(a.columns.len(), b.columns.len(), "{label}");
                    for (u, v) in a.columns.iter().zip(&b.columns) {
                        assert_eq!(u.exponent, v.exponent, "{label}");
                        assert_eq!(u.coefficients.len(), v.coefficients.len(), "{label}");
                        for (x, y) in u.coefficients.iter().zip(&v.coefficients) {
                            assert_eq!(x.len(), y.len(), "{label}: logarithms");
                            for (x, y) in x.iter().zip(y) {
                                assert!(same_all(x, y), "{label}: coefficients differ");
                            }
                        }
                    }
                    if digits >= 80 {
                        let z = p.rational(&Rational::from((1, 100_000)));
                        assert!(residual_digits(&system, b, &z)? > f64::from(digits) - 25.0);
                    }
                    compared += 1;
                }
                (Err(a), Err(b)) => assert_eq!(format!("{a:?}"), format!("{b:?}"), "{label}"),
                _ => panic!("{label}: {:?} / {:?}", reference.is_ok(), factored.is_ok()),
            }
        }
    }
    assert!(compared >= 6, "{compared}");
    let stats = dropped_stats();
    eprintln!("shared {shared}: {stats:?}");
    assert!(stats.eliminations > 0, "{stats:?}");
    if shared {
        assert!(stats.hits > 0, "{stats:?}");
    }
    Ok(())
}

/// Two eliminations with the same pivots, multipliers and majorants, bit
/// for bit but for the sign of a zero part.
fn same_elimination(a: &Elimination, b: &Elimination) -> bool {
    a.rows == b.rows
        && a.pivots == b.pivots
        && a.undecided_column == b.undecided_column
        && a.updates == b.updates
        && a.steps.len() == b.steps.len()
        && a.steps.iter().zip(&b.steps).all(|(x, y)| {
            x.row == y.row
                && x.pivot == y.pivot
                && same(&x.value, &y.value)
                && same_float(&x.size, &y.size)
                && same_float(&x.forward, &y.forward)
                && x.updates.len() == y.updates.len()
                && x.updates.iter().zip(&y.updates).all(|(u, v)| {
                    u.row == v.row
                        && same(&u.factor, &v.factor)
                        && same_float(&u.tight, &v.tight)
                        && same_float(&u.forward, &v.forward)
                })
        })
}

/// The elimination with binary64 majorants and with `Float` majorants:
/// `None` when the binary64 one left its range.
fn both_eliminations(
    p: Precision,
    a: &[Vec<C>],
    m_tight: &[Vec<Float>],
    context: &RunContext,
) -> (Option<Elimination>, Elimination) {
    let doubles = m_tight
        .iter()
        .map(|row| row.iter().map(|x| double(x).expect("in range")).collect())
        .collect();
    let binary64 = Elimination::eliminate::<f64>(p, a, doubles, context)
        .expect("loads")
        .unwrap();
    let float = Elimination::eliminate::<Float>(p, a, m_tight.to_vec(), context)
        .expect("loads")
        .unwrap()
        .expect("Float majorants hold every value");
    (binary64, float)
}

/// Binary64 majorants record the elimination `Float` majorants record, bit
/// for bit, on sparse tall systems at three precisions with entries from
/// `2^-900` to `2^900`; where an operation on them leaves binary64's normal
/// range (a pivot row divided by a pivot of `2^-700`, a product below
/// `2^-1022`), the binary64 elimination stops and [`Elimination::new`]
/// takes the `Float` one.
#[test]
fn binary64_majorants_record_the_float_elimination_or_step_aside() {
    let context = RunContext::default();
    let mut s = Stream(73);
    let mut binary64 = 0;
    for bits in [128u32, 216, 333] {
        let p = Precision { bits };
        for trial in 0..12 {
            let cols = 2 + trial * 2;
            let exact = sparse_tall(&mut s, cols, trial % 3);
            // Entries scaled by powers of two up to `2^(±900)` by row.
            let a = exact
                .iter()
                .enumerate()
                .map(|(i, row)| {
                    let scale = p.powi(&p.i(2), ((i as i64 * 37 + trial as i64 * 11) % 61 - 30) * (trial as i64 % 4) * 10);
                    row.iter()
                        .map(|v| p.mul(&p.rational(&(v * &Rational::from((1, 7)))), &scale))
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>();
            let shift = p.real(trial as i64 % 3);
            let diagonal = |i: usize, j: usize| (i + j + trial) % 4 == 0;
            let m_tight = matrix_majorants(p, &a, &shift, diagonal);
            let (fast, float) = both_eliminations(p, &a, &m_tight, &context);
            let recorded = Elimination::new(p, &a, m_tight, &context).expect("loads").unwrap();
            assert!(same_elimination(&recorded, &float), "{bits} bits, trial {trial}");
            // Unscaled entries keep every majorant in range.
            assert!(fast.is_some() || trial % 4 != 0, "{bits} bits, trial {trial}");
            if let Some(fast) = fast {
                assert!(same_elimination(&fast, &float), "{bits} bits, trial {trial}");
                binary64 += 1;
            }
        }
    }
    assert!(binary64 >= 9, "{binary64}");
    // Majorants that leave the range in an operation: `2^400 / 2^-700` and
    // `2^-600 * 2^-600`.
    let p = Precision { bits: 128 };
    let two = |e: i64| p.powi(&p.i(2), e);
    for (a, shift, diagonal) in [
        (
            vec![vec![two(-700), p.i(1)], vec![p.zero(), p.i(1)]],
            two(400),
            (0, 1),
        ),
        (
            vec![vec![p.i(1), two(-600)], vec![two(-600), p.i(1)], vec![p.zero(), p.i(3)]],
            p.zero(),
            (2, 0),
        ),
    ] {
        let m_tight = matrix_majorants(p, &a, &low(&p.norm(&shift)), |i, j| (i, j) == diagonal);
        let (fast, float) = both_eliminations(p, &a, &m_tight, &context);
        assert!(fast.is_none(), "binary64 left its range");
        let recorded = Elimination::new(p, &a, m_tight, &context).expect("loads").unwrap();
        assert!(same_elimination(&recorded, &float));
    }
}

/// [`double`] holds exactly the nonnegative 53-bit values that binary64
/// rounds as `Float` does: zero and finite numbers of at least `2^-1000`
/// (Review E5 L1: an exact result just below `2^-1022` rounds up to the
/// normal `2^-1022` in binary64, where `Float` keeps its 53 bits).
#[test]
fn binary64_majorants_hold_nonnegative_normal_53_bit_values() {
    let p = Precision { bits: 128 };
    let two = |e: i64| low(&p.powi(&p.i(2), e).re);
    assert_eq!(double(&low(&p.real(0))), Some(0.0));
    assert_eq!(double(&low(&p.real(3))), Some(3.0));
    assert_eq!(double(&two(-1000)), Some(2f64.powi(-1000)));
    assert_eq!(double(&two(-1001)), None, "below 2^-1000");
    assert_eq!(double(&two(-1022)), None, "below 2^-1000");
    assert_eq!(double(&two(-1023)), None, "subnormal in binary64");
    assert_eq!(double(&two(1023)), Some(2f64.powi(1023)));
    assert_eq!(double(&two(1024)), None, "beyond binary64");
    assert_eq!(double(&low(&p.real(-3))), None, "negative");
    assert_eq!(double(&p.real(3)), None, "not 53 bits");
    assert_eq!(double(&(two(1024) * &two(1024))), None);
    // Binary64 arithmetic flags the results it cannot hold.
    let mut exact = true;
    assert_eq!(f64::MIN_POSITIVE.times(&0.5, &mut exact), f64::MIN_POSITIVE / 2.0);
    assert!(!exact);
    let mut exact = true;
    let _ = f64::MAX.plus(&f64::MAX, &mut exact);
    assert!(!exact);
    let mut exact = true;
    assert_eq!(0.0_f64.over(&2.0, &mut exact), 0.0);
    assert_eq!(3.0_f64.times(&0.0, &mut exact), 0.0);
    assert!(exact);
    let _ = 1.0_f64.over(&0.0, &mut exact);
    assert!(!exact);
    // `2^-500 (1 - 2^-53)` times `2^-522` is `2^-1022 (1 - 2^-53)`, held by
    // a 53-bit `Float`, but rounded up to the normal `2^-1022` in binary64
    // (a tie on the subnormal grid, to even): flagged, although normal.
    let below = 2f64.powi(-500) * (1.0 - f64::EPSILON / 2.0);
    let mut exact = true;
    let product = below.times(&2f64.powi(-522), &mut exact);
    assert_eq!(product, f64::MIN_POSITIVE);
    assert!(product.is_normal());
    let float = Float::with_val(MAJORANT_BITS, below) * Float::with_val(MAJORANT_BITS, 2f64.powi(-522));
    let smallest_normal = Float::with_val(MAJORANT_BITS, f64::MIN_POSITIVE);
    assert!(float < smallest_normal, "Float keeps 53 bits below 2^-1022");
    assert!(!exact, "rounded up across 2^-1022");
    // So is a quotient below 2^-1000, and a product that stays above it is
    // exact.
    let mut exact = true;
    let _ = 2f64.powi(-990).over(&2f64.powi(20), &mut exact);
    assert!(!exact);
    let mut exact = true;
    assert_eq!(2f64.powi(-500).times(&2f64.powi(-500), &mut exact), 2f64.powi(-1000));
    assert!(exact);
}

/// The log-coupled system read in place is the system held whole: copies
/// of `m` on the diagonal, `(l + 1) I` coupling logarithm `l` to `l + 1`.
#[test]
fn log_coupled_systems_read_in_place_are_the_dense_systems() {
    let p = Precision { bits: 128 };
    let m = (0..3)
        .map(|i| (0..3).map(|j| p.rational(&Rational::from((i as i64 * 3 - j as i64, 5)))).collect())
        .collect::<Vec<Vec<C>>>();
    for count in 1..=3 {
        let system = LogCoupled::new(&m, count, |l| p.i(l as i64), p.zero());
        let dense = system.dense();
        assert_eq!(dense.len(), 3 * count);
        assert_eq!(Entries::size(&system), 3 * count);
        for (i, row) in dense.iter().enumerate() {
            for (j, value) in row.iter().enumerate() {
                assert!(same(system.entry(i, j), value), "count {count}, ({i}, {j})");
                let (l, k) = (i / 3, j / 3);
                let expected = if l == k {
                    m[i % 3][j % 3].clone()
                } else if k == l + 1 && i % 3 == j % 3 {
                    p.i(k as i64)
                } else {
                    p.zero()
                };
                assert!(same(value, &expected), "count {count}, ({i}, {j})");
            }
        }
    }
}

/// Offline: the prepared Frobenius evaluation of a cached system, with and
/// without recorded eliminations, timed and compared coefficient by
/// coefficient. `RUSTFLOW_FACTOR_AB` names the system file; `..._ENDS`
/// (`zero`), `..._ORDER` (`1`), `..._DIGITS` (`60`) and `..._MODES`
/// (`normal`; also `strict`, `fixed`) choose the evaluations, and
/// `..._REFERENCE=0` times only the recorded eliminations.
#[test]
#[ignore = "offline timing; set RUSTFLOW_FACTOR_AB"]
fn recorded_eliminations_on_a_cached_system() -> Result<()> {
    let Some(file) = std::env::var_os("RUSTFLOW_FACTOR_AB") else {
        return Ok(());
    };
    let file = std::path::PathBuf::from(file);
    let key = file
        .file_name()
        .and_then(|n| n.to_str())
        .and_then(|n| n.strip_prefix("system-"))
        .and_then(|n| n.strip_suffix(".json"))
        .unwrap()
        .to_owned();
    let system = super::super::prep_bench::load_cached_system(&file, &key).unwrap();
    let env = |name: &str, default: &str| std::env::var(name).unwrap_or_else(|_| default.into());
    let digits: u32 = env("RUSTFLOW_FACTOR_AB_DIGITS", "60").parse().unwrap();
    let order: usize = env("RUSTFLOW_FACTOR_AB_ORDER", "1").parse().unwrap();
    let reference = env("RUSTFLOW_FACTOR_AB_REFERENCE", "1") != "0";
    let p = Precision::decimal(digits)?;
    let values = ahash::HashMap::default();
    let context = RunContext::default();
    for end in env("RUSTFLOW_FACTOR_AB_ENDS", "zero").split(',') {
        let source = if end == "infinity" {
            system.invert_variable(symbol!("symbolica_amflow::z"))
        } else {
            system.clone()
        };
        let started = std::time::Instant::now();
        let prepared = source.prepare_frobenius(&context)?;
        println!("{end}: prepared {:.1} s", started.elapsed().as_secs_f64());
        for mode in env("RUSTFLOW_FACTOR_AB_MODES", "normal").split(',') {
            let evaluate = |factored: bool| {
                let previous = FACTORED_RESONANCES.with(|flag| flag.replace(factored));
                reset_stats();
                let started = std::time::Instant::now();
                let basis = match mode {
                    "strict" => prepared.evaluate_endpoint(p, &values, order, &context),
                    "fixed" => prepared.evaluate_with_fixed_sums(p, &values, order, &context),
                    _ => prepared.evaluate(p, &values, order, &context),
                };
                let elapsed = started.elapsed().as_secs_f64();
                FACTORED_RESONANCES.with(|flag| flag.set(previous));
                (basis, elapsed, dropped_stats())
            };
            let (factored, factored_s, stats) = evaluate(true);
            println!(
                "{end} {mode}: recorded eliminations {factored_s:.2} s ({stats:?}), ok {}",
                factored.is_ok()
            );
            if !reference {
                continue;
            }
            let (expected, reference_s, _) = evaluate(false);
            let identical = match (&expected, &factored) {
                (Ok(a), Ok(b)) => a.columns.len() == b.columns.len()
                    && a.columns.iter().zip(&b.columns).all(|(u, v)| {
                        u.exponent == v.exponent
                            && u.coefficients.len() == v.coefficients.len()
                            && u.coefficients.iter().zip(&v.coefficients).all(|(x, y)| {
                                x.len() == y.len() && x.iter().zip(y).all(|(x, y)| same_all(x, y))
                            })
                    }),
                (Err(a), Err(b)) => format!("{a:?}") == format!("{b:?}"),
                _ => false,
            };
            println!(
                "{end} {mode}: every column eliminated {reference_s:.2} s; speedup {:.1}x; identical {identical}",
                reference_s / factored_s
            );
            assert!(identical, "{end} {mode}: bases differ");
        }
    }
    Ok(())
}

/// The cache of an evaluation is sized by its system (Review E5 M1):
/// sixteen dense `n x n` eliminations with their recorded entries, `32 n^2`
/// complex values, at most [`FACTOR_CACHE_BYTES`], and the governor's
/// estimates of an evaluation include it. An evaluation whose cache holds
/// no elimination gives the same basis, every column eliminating its own
/// system.
#[test]
fn evaluation_caches_are_sized_by_their_system_and_governed() -> Result<()> {
    let wide = Precision { bits: 1016 };
    assert_eq!(crate::series_limits::complex_bytes(wide), 382);
    assert_eq!(factor_cache_limit(148, wide), 148 * 148 * 32 * 382);
    assert_eq!(factor_cache_limit(148, wide) >> 20, 255);
    assert_eq!(factor_cache_limit(142, wide) >> 20, 235);
    assert_eq!(factor_cache_limit(10, wide), 10 * 10 * 32 * 382);
    assert_eq!(factor_cache_limit(150, wide), FACTOR_CACHE_BYTES);
    assert_eq!(factor_cache_limit(usize::MAX, wide), FACTOR_CACHE_BYTES);
    assert_eq!(factor_cache_limit(0, wide), 0);
    // The estimates of a basis and of a stream include the cache (and a
    // stream its transient storage).
    for (n, orders) in [(6usize, 41usize), (142, 81), (148, 81)] {
        let value = crate::series_limits::complex_bytes(wide);
        let basis = (n * n * orders) as u128 * value;
        assert_eq!(
            crate::governor::estimate::basis(n, n, orders, wide) as u128,
            basis + factor_cache_limit(n, wide)
        );
        let work = (n * n * 17) as u128 * crate::governor::estimate::STREAM_WORK_PER_VECTOR;
        let stream = ((1000 + n * orders) as u128 + work) * value;
        assert_eq!(
            crate::governor::estimate::stream(1000, n, orders, 17, wide) as u128,
            stream + factor_cache_limit(n, wide)
        );
    }
    let p = Precision::decimal(80)?;
    assert_eq!(ResonantFactors::for_system(6, p).limit(), factor_cache_limit(6, p));
    let system = resonant_system(true);
    let context = RunContext::default();
    let prepared = system.prepare_frobenius(&context)?;
    let values = ahash::HashMap::default();
    let evaluate = |limit: Option<u128>| {
        let previous = FACTOR_CACHE_LIMIT.with(|cell| cell.replace(limit));
        reset_stats();
        FACTOR_CACHE_PEAK.with(|peak| peak.set(0));
        let basis = prepared.evaluate(p, &values, 40, &context);
        FACTOR_CACHE_LIMIT.with(|cell| cell.set(previous));
        (basis, dropped_stats(), FACTOR_CACHE_PEAK.with(std::cell::Cell::get))
    };
    let (sized, sized_stats, sized_peak) = evaluate(None);
    let (empty, empty_stats, empty_peak) = evaluate(Some(0));
    let (sized, empty) = (sized?, empty?);
    assert!(sized_stats.hits > 0, "{sized_stats:?}");
    assert!(0 < sized_peak && sized_peak <= factor_cache_limit(6, p), "{sized_peak}");
    assert_eq!(empty_stats.hits, 0, "{empty_stats:?}");
    assert_eq!(empty_peak, 0);
    assert_eq!(sized.columns.len(), empty.columns.len());
    for (u, v) in sized.columns.iter().zip(&empty.columns) {
        assert_eq!(u.exponent, v.exponent);
        for (x, y) in u.coefficients.iter().zip(&v.coefficients) {
            for (x, y) in x.iter().zip(y) {
                assert!(same_all(x, y), "coefficients differ");
            }
        }
    }
    Ok(())
}
