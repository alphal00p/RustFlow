//! Fuzz: the sparse block solve against the full elimination on
//! systems the boundary match does not build: interleaved blocks, random
//! supports, pivots at and below the tolerance, inconsistent right-hand
//! sides, more and fewer rows than columns, negative zeros.
use super::*;

struct Stream(u64);
impl Stream {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        self.0 >> 33
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
    fn int(&mut self, range: i64) -> i64 {
        (self.next() % (2 * range as u64 + 1)) as i64 - range
    }
}

/// Bitwise equal up to the sign of an exact zero.
fn same(p: Precision, a: &[ComplexFloat], b: &[ComplexFloat]) -> bool {
    a.len() == b.len()
        && a.iter().zip(b).all(|(x, y)| {
            x.re == y.re && x.im == y.im && p.finite(x) == p.finite(y) && x.re.prec() == y.re.prec()
        })
}

fn value(p: Precision, s: &mut Stream, tolerance_digits: u32) -> ComplexFloat {
    let base = p.scale(&p.complex(s.int(4), s.int(2)), 1, 1 + s.below(5) as i64);
    match s.below(12) {
        // At, just below and far below the pivot tolerance.
        0 => p.mul(&base, &ComplexFloat::new(p.tolerance(tolerance_digits), p.real(0))),
        1 => p.mul(&base, &ComplexFloat::new(p.tolerance(tolerance_digits + 3), p.real(0))),
        2 => ComplexFloat::new(p.tolerance(tolerance_digits), p.real(0)),
        3 => p.mul(&base, &p.i(1_000_000)),
        4 => p.neg(&p.zero()),
        5 => p.zero(),
        _ => base,
    }
}

fn compare(p: Precision, rows: &[ConstraintRow], rhs: &[ComplexFloat], columns: usize, digits: u32, label: &str) -> (bool, bool) {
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
    let full = solve_dense_constraints(p, dense.clone(), rhs.to_vec(), columns, digits);
    let sparse = solve_sparse_constraints(p, rows.to_vec(), rhs.to_vec(), columns, digits);
    let wrapper = solve_constraints_with_precision_hint(p, dense, rhs.to_vec(), columns, digits);
    let mut zero_sign = false;
    for (name, other) in [("sparse", &sparse), ("dense entry", &wrapper)] {
        match (&full, other) {
            (Ok(x), Ok(y)) => {
                assert!(same(p, x, y), "{label}: {name} solution\n{x:?}\n{y:?}");
                zero_sign |= x.iter().zip(y).any(|(x, y)| {
                    x.re.as_raw().is_sign_negative() != y.re.as_raw().is_sign_negative()
                        || x.im.as_raw().is_sign_negative() != y.im.as_raw().is_sign_negative()
                });
            }
            (Err(x), Err(y)) => {
                assert_eq!(x.error.to_string(), y.error.to_string(), "{label}: {name}");
                assert_eq!(
                    x.refined_precision.map(|p| p.bits),
                    y.refined_precision.map(|p| p.bits),
                    "{label}: {name} refinement"
                );
            }
            _ => panic!("{label}: {name}: {:?} against {:?}", full.as_ref().err(), other.as_ref().err()),
        }
    }
    (full.is_ok(), zero_sign)
}

#[test]
fn random_supports_equal_the_full_elimination() {
    let (mut solved, mut failed, mut signs, mut cases) = (0, 0, 0, 0);
    for bits in [64u32, 133, 402] {
        let p = Precision { bits };
        let digits = bits / 5;
        for seed in 0..1500u64 {
            let mut s = Stream(seed * 7919 + u64::from(bits));
            let columns = 1 + s.below(9) as usize;
            let m = match s.below(6) {
                0 => s.below(columns as u64) as usize,
                1 => columns,
                _ => columns + s.below(8) as usize,
            };
            // Interleaved classes: column j belongs to class j % classes.
            let classes = 1 + s.below(4) as usize;
            let density = 1 + s.below(4);
            let consistent = s.below(3) != 0;
            let solution = (0..columns).map(|_| p.complex(s.int(5), s.int(5))).collect::<Vec<_>>();
            let mut rows: Vec<ConstraintRow> = Vec::new();
            let mut rhs = Vec::new();
            for _ in 0..m {
                let class = s.below(classes as u64 + 1) as usize;
                let mut row = Vec::new();
                for j in 0..columns {
                    // class == classes: a row across classes, joining blocks.
                    if (class == classes && s.below(6) == 0)
                        || (class < classes && j % classes == class && s.below(4) < density)
                    {
                        row.push((j, value(p, &mut s, digits)));
                    }
                }
                let exact = row.iter().fold(p.zero(), |a, (j, v)| p.add(&a, &p.mul(v, &solution[*j])));
                rhs.push(if consistent {
                    exact
                } else {
                    match s.below(4) {
                        0 => p.neg(&p.zero()),
                        1 => p.add(&exact, &ComplexFloat::new(p.tolerance(digits), p.real(0))),
                        2 => p.complex(s.int(3), s.int(3)),
                        _ => exact,
                    }
                });
                rows.push(row);
                if s.below(7) == 0 {
                    // A duplicated or scaled row.
                    let k = rows.len() - 1;
                    let scale = p.i(1 + s.below(3) as i64);
                    rows.push(rows[k].iter().map(|(j, v)| (*j, p.mul(v, &scale))).collect());
                    rhs.push(p.mul(&rhs[k], &scale));
                }
            }
            let (ok, sign) = compare(p, &rows, &rhs, columns, digits, &format!("{bits} bits, seed {seed}"));
            cases += 1;
            if ok { solved += 1 } else { failed += 1 }
            if sign { signs += 1 }
        }
    }
    eprintln!("constraints: {cases} cases, {solved} solved, {failed} failed alike, {signs} with a zero of another sign");
    assert!(solved > 200 && failed > 200);
}

/// Right-hand sides and entries held at more bits than the solve: the full
/// elimination rounds every row at the first pivot (`b - 0·b_pivot` at the
/// working precision), a block only when it is eliminated, so such systems
/// take the full elimination and keep its values.
#[test]
fn wider_operands_take_the_full_elimination() {
    let p = Precision { bits: 64 };
    let wide = Precision { bits: 160 };
    let digits = p.bits / 5;
    let (mut differing_rhs, mut differing_entries, mut cases) = (0, 0, 0);
    for seed in 0..400u64 {
        let mut s = Stream(seed + 5);
        // Two blocks of two columns, rows interleaved.
        let entry = |s: &mut Stream, q: Precision| q.scale(&q.complex(s.int(9), s.int(9)), 1, 7);
        for wide_entries in [false, true] {
            let q = if wide_entries { wide } else { p };
            let rows: Vec<ConstraintRow> = vec![
                vec![(0, entry(&mut s, q)), (1, entry(&mut s, q))],
                vec![(2, entry(&mut s, q)), (3, entry(&mut s, q))],
                vec![(0, entry(&mut s, q)), (1, entry(&mut s, q))],
                vec![(2, entry(&mut s, q)), (3, entry(&mut s, q))],
            ];
            let rhs = (0..4).map(|_| entry(&mut s, wide)).collect::<Vec<_>>();
            let dense = rows
                .iter()
                .map(|row| {
                    let mut dense = vec![p.zero(); 4];
                    for (j, v) in row {
                        dense[*j] = v.clone();
                    }
                    dense
                })
                .collect::<Vec<_>>();
            let full = solve_dense_constraints(p, dense, rhs.clone(), 4, digits);
            let sparse = solve_sparse_constraints(p, rows, rhs, 4, digits);
            if let (Ok(x), Ok(y)) = (&full, &sparse) {
                cases += 1;
                if !same(p, x, y) {
                    if wide_entries { differing_entries += 1 } else { differing_rhs += 1 }
                }
            }
        }
    }
    assert!(cases > 400, "{cases}");
    assert_eq!((differing_rhs, differing_entries), (0, 0), "of {cases} solved");
}

/// The register block factorization against the allocating one on blocks
/// with tiny, zero, negative-zero and wide entries.
#[cfg(feature = "native")]
#[test]
fn register_factorizations_on_hard_blocks() {
    fn identical(a: &[ComplexFloat], b: &[ComplexFloat]) -> bool {
        a.len() == b.len()
            && a.iter().zip(b).all(|(x, y)| {
                [(&x.re, &y.re), (&x.im, &y.im)].iter().all(|(u, v)| {
                    u.prec() == v.prec()
                        && u.as_raw() == v.as_raw()
                        && u.is_sign_negative() == v.is_sign_negative()
                })
            })
    }
    let (mut factored, mut singular) = (0, 0);
    for bits in [64u32, 133, 402] {
        let p = Precision { bits };
        let wide = Precision { bits: bits + 64 };
        for seed in 0..1500u64 {
            let mut s = Stream(seed * 13 + u64::from(bits));
            let n = 1 + s.below(6) as usize;
            let mut block = (0..n)
                .map(|_| (0..n).map(|_| value(p, &mut s, bits / 4)).collect::<Vec<_>>())
                .collect::<Vec<_>>();
            if n > 1 && s.below(3) == 0 {
                block[n - 1] = block[0].clone();
            }
            if s.below(12) == 0 {
                block[0][n - 1] = wide.scale(&wide.complex(s.int(9), 1), 1, 7);
            }
            let expected = factor_block_allocating(p, block.clone());
            let actual = factor_block(p, block);
            match (&expected, &actual) {
                (Ok((a, pa)), Ok((b, pb))) => {
                    assert_eq!(pa, pb, "{bits} bits, seed {seed}");
                    for (x, y) in a.iter().zip(b) {
                        assert!(identical(x, y), "{bits} bits, seed {seed}\n{x:?}\n{y:?}");
                    }
                    factored += 1;
                }
                (Err(a), Err(b)) => {
                    assert_eq!(format!("{a:?}"), format!("{b:?}"));
                    singular += 1;
                }
                _ => panic!("{bits} bits, seed {seed}: {expected:?} vs {actual:?}"),
            }
        }
    }
    eprintln!("factorizations: {factored} factored alike, {singular} singular alike");
    assert!(factored > 1000 && singular > 100);
}
