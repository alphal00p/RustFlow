//! Block-triangular Fuchsian normalization ([`fuchsian_by_blocks`]): systems
//! made of strongly connected diagonal blocks of one to four masters, some
//! irregular (gauged Fuchsian blocks), with off-diagonal blocks whose poles
//! reach `1/x^7`, resonant and not, in a random order of the masters. Every
//! result must be the source's change of basis by its transformation,
//! Fuchsian, and keep the blocks apart, under both off-diagonal policies.
use super::*;

pub(crate) struct Stream(pub(crate) u64);
impl Stream {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0 >> 33
    }
    fn int(&mut self, low: i64, high: i64) -> i64 {
        low + (self.next() % (high - low + 1) as u64) as i64
    }
}

/// A nonzero rational number.
fn number(s: &mut Stream) -> Atom {
    let n = s.int(1, 9) * if s.int(0, 1) == 0 { 1 } else { -1 };
    Atom::num((n, s.int(1, 5)))
}

/// A dense Fuchsian block `R/x + S(x)` of `m` masters whose residue is
/// triangular with the diagonal `eigenvalues` (then mixed by a constant
/// similarity), and `S` regular at zero with poles at 1 and -2.
fn fuchsian_block(s: &mut Stream, x: &Atom, eigenvalues: &[Atom]) -> Vec<Vec<Atom>> {
    let m = eigenvalues.len();
    let mut r = vec![vec![Atom::new(); m]; m];
    for i in 0..m {
        r[i][i] = eigenvalues[i].clone();
        for j in i + 1..m {
            r[i][j] = number(s);
        }
    }
    // A unit lower-triangular similarity makes the residue dense.
    let mut l = vec![vec![Atom::new(); m]; m];
    let mut inverse_l = vec![vec![Atom::new(); m]; m];
    for i in 0..m {
        l[i][i] = Atom::num(1);
        for j in 0..i {
            l[i][j] = Atom::num(s.int(-2, 2));
        }
    }
    for (i, row) in algebra::inverse(&l).unwrap().into_iter().enumerate() {
        inverse_l[i] = row;
    }
    let r = algebra::matmul(&algebra::matmul(&inverse_l, &r), &l);
    (0..m)
        .map(|i| {
            (0..m)
                .map(|j| {
                    let regular = number(s) / (x - Atom::num(1)) + number(s) / (x + Atom::num(2));
                    (&r[i][j] / x + regular).together().cancel()
                })
                .collect()
        })
        .collect()
}

/// `G^-1 (A G - G')` for a unipotent upper-triangular `G` with entries
/// `c / x^d`, `d <= 2`: an irregular block that balances reduce.
fn gauged_block(s: &mut Stream, x: &Atom, a: &[Vec<Atom>], symbol: Symbol) -> Vec<Vec<Atom>> {
    let m = a.len();
    let mut g = vec![vec![Atom::new(); m]; m];
    for i in 0..m {
        g[i][i] = Atom::num(1);
        for j in i + 1..m {
            g[i][j] = Atom::num(s.int(-2, 2)) / x.clone().pow(s.int(1, 2));
        }
    }
    DifferentialSystem {
        variable: symbol,
        matrix: a.to_vec(),
    }
    .change_basis(&g)
    .unwrap()
    .matrix
}

/// An off-diagonal entry: a Laurent polynomial with poles up to `1/x^max`
/// plus a regular part, or zero.
fn coupling(s: &mut Stream, x: &Atom, max: i64) -> Atom {
    if s.int(0, 3) == 0 {
        return Atom::new();
    }
    let mut value = number(s) / (x - Atom::num(3));
    for k in 1..=s.int(1, max) {
        if s.int(0, 2) > 0 {
            value = value + number(s) / x.clone().pow(k);
        }
    }
    value.together().cancel()
}

/// A block lower-triangular system of `sizes` blocks with the masters in a
/// random order, and its blocks as sets of masters.
pub(crate) fn block_system(
    s: &mut Stream,
    symbol: Symbol,
    sizes: &[usize],
    irregular: &[bool],
    resonant: bool,
    max_pole: i64,
) -> (DifferentialSystem, Vec<Vec<usize>>) {
    let x = Atom::var(symbol);
    let n = sizes.iter().sum::<usize>();
    let mut a = vec![vec![Atom::new(); n]; n];
    let mut ranges = Vec::new();
    let mut start = 0;
    for (b, &m) in sizes.iter().enumerate() {
        // Integer exponents resonate across blocks; thirds and sevenths do not.
        let eigenvalues = (0..m)
            .map(|_| {
                if resonant {
                    Atom::num(s.int(-3, 3))
                } else {
                    Atom::num((3 * s.int(-3, 3) + 1, 3)) + Atom::num((b as i64, 7))
                }
            })
            .collect::<Vec<_>>();
        let mut block = fuchsian_block(s, &x, &eigenvalues);
        if irregular[b] && m > 1 {
            block = gauged_block(s, &x, &block, symbol);
        }
        for i in 0..m {
            for j in 0..m {
                a[start + i][start + j] = block[i][j].clone();
            }
        }
        // Couple the block to every earlier one.
        for i in start..start + m {
            for j in 0..start {
                a[i][j] = coupling(s, &x, max_pole);
            }
        }
        ranges.push((start..start + m).collect::<Vec<_>>());
        start += m;
    }
    // A random order of the masters: a constant permutation gauge.
    let mut order = (0..n).collect::<Vec<_>>();
    for i in (1..n).rev() {
        order.swap(i, s.int(0, i as i64) as usize);
    }
    let matrix = (0..n)
        .map(|i| (0..n).map(|j| a[order[i]][order[j]].clone()).collect())
        .collect();
    let mut position = vec![0; n];
    for (new, &old) in order.iter().enumerate() {
        position[old] = new;
    }
    let mut blocks = ranges
        .into_iter()
        .map(|range| {
            let mut block = range.into_iter().map(|i| position[i]).collect::<Vec<_>>();
            block.sort_unstable();
            block
        })
        .collect::<Vec<_>>();
    blocks.sort();
    (
        DifferentialSystem {
            variable: symbol,
            matrix,
        },
        blocks,
    )
}

fn read_fractions(system: &DifferentialSystem) -> Vec<Vec<Fraction>> {
    fractions(system).expect("a rational system")
}

/// The checks every block normalization passes: the normal system is the
/// source's change of basis by the transformation, every entry has a pole
/// of order at most one, and no component of the normal system joins two
/// of the source's.
fn assert_block_normalization(
    system: &DifferentialSystem,
    normal: &DifferentialSystem,
    transformation: &[Vec<Atom>],
    label: &str,
) {
    let expected = system.change_basis(transformation).unwrap();
    assert_eq!(
        normal.matrix, expected.matrix,
        "{label}: normal == source.change_basis(T)"
    );
    let read = read_fractions(normal);
    assert!(
        read.iter().flatten().all(|f| order_of(f) >= -1),
        "{label}: not Fuchsian"
    );
    let source = components(&read_fractions(system));
    let mut owner = vec![0; system.matrix.len()];
    for (b, block) in source.iter().enumerate() {
        for &i in block {
            owner[i] = b;
        }
    }
    for block in components(&read) {
        assert!(
            block.iter().all(|&i| owner[i] == owner[block[0]]),
            "{label}: blocks merged"
        );
    }
}

fn with_policy<R>(policy: OffDiagonal, f: impl FnOnce() -> R) -> R {
    let previous = OFF_DIAGONAL.with(|cell| cell.replace(policy));
    let result = f();
    OFF_DIAGONAL.with(|cell| cell.set(previous));
    result
}

#[test]
fn components_are_the_strongly_connected_components_in_block_triangular_order() {
    let symbol = symbol!("normalize_block_tests::x");
    let domain = Fractions::of_symbol(&[], symbol).unwrap();
    let mut s = Stream(3);
    for trial in 0..300 {
        let n = s.int(1, 14) as usize;
        let density = s.int(1, 6);
        let a = (0..n)
            .map(|_| {
                (0..n)
                    .map(|_| {
                        if s.int(0, 9) < density {
                            domain.one()
                        } else {
                            domain.zero()
                        }
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        // Reachability by Floyd-Warshall.
        let mut reach = (0..n)
            .map(|i| {
                (0..n)
                    .map(|j| i == j || !a[i][j].is_zero())
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        for k in 0..n {
            for i in 0..n {
                for j in 0..n {
                    if reach[i][k] && reach[k][j] {
                        reach[i][j] = true;
                    }
                }
            }
        }
        let blocks = components(&a);
        let mut owner = vec![usize::MAX; n];
        for (b, block) in blocks.iter().enumerate() {
            assert!(block.windows(2).all(|w| w[0] < w[1]), "trial {trial}");
            for &i in block {
                assert_eq!(owner[i], usize::MAX, "trial {trial}: {i} twice");
                owner[i] = b;
            }
        }
        for i in 0..n {
            for j in 0..n {
                assert_eq!(
                    owner[i] == owner[j],
                    reach[i][j] && reach[j][i],
                    "trial {trial}"
                );
                if !a[i][j].is_zero() {
                    assert!(
                        owner[j] <= owner[i],
                        "trial {trial}: not block lower triangular"
                    );
                }
            }
        }
    }
}

#[test]
fn block_normalizations_change_basis_to_fuchsian_systems_that_keep_their_blocks() {
    let symbol = symbol!("normalize_block_tests::x");
    let mut s = Stream(17);
    let mut counts = [0usize; 4];
    for trial in 0..24 {
        let k = s.int(2, 4) as usize;
        let sizes = (0..k).map(|_| s.int(1, 4) as usize).collect::<Vec<_>>();
        let irregular = (0..k).map(|_| s.int(0, 1) == 1).collect::<Vec<_>>();
        let resonant = trial % 2 == 1;
        let max_pole = [2, 4, 7][trial % 3];
        let (system, blocks) = block_system(&mut s, symbol, &sizes, &irregular, resonant, max_pole);
        let mut found = components(&read_fractions(&system));
        found.sort();
        assert_eq!(found, blocks, "trial {trial}: generated blocks");
        if system.diagonal_fuchsian_form().is_ok() {
            counts[0] += 1;
        }
        for policy in [OffDiagonal::Sylvester, OffDiagonal::Shear] {
            let label = format!("trial {trial} {policy:?} sizes {sizes:?} resonant {resonant}");
            let (normal, transformation) =
                with_policy(policy, || system.fuchsian_form(64)).expect(&label);
            assert_block_normalization(&system, &normal, &transformation, &label);
            counts[1] += 1;
        }
        counts[2] += usize::from(irregular.iter().zip(&sizes).any(|(&i, &m)| i && m > 1));
        counts[3] += usize::from(resonant);
    }
    // Most systems need balances of their blocks or gauges of their couplings.
    eprintln!("counts {counts:?}");
    assert!(
        counts[0] <= 16 && counts[1] == 48 && counts[2] > 8 && counts[3] == 12,
        "{counts:?}"
    );
}

/// The unipotent gauges move no exponent: with Fuchsian diagonal blocks
/// and no resonance, the block normalization's transformation is unipotent
/// in the block order (identity diagonal blocks), a polynomial in `1/x`
/// (no shearing is left), and the diagonal blocks keep their entries.
#[test]
fn nonresonant_gauges_remove_every_off_diagonal_pole() {
    let symbol = symbol!("normalize_block_tests::x");
    let x = Atom::var(symbol);
    let domain = Fractions::of_symbol(&[], symbol).unwrap();
    let ok = || Ok(());
    let mut s = Stream(29);
    for trial in 0..8 {
        let sizes = [1 + trial % 3, 2, 1 + trial % 2];
        let (system, blocks) = block_system(&mut s, symbol, &sizes, &[false; 3], false, 7);
        let read = read_fractions(&system);
        let (normal, transformation) = with_policy(OffDiagonal::Sylvester, || {
            fuchsian_by_blocks(&domain, &x, &read, &components(&read), Some(64), &ok)
        })
        .unwrap()
        .unwrap();
        let normal = DifferentialSystem {
            variable: symbol,
            matrix: Fractions::write_matrix(&normal),
        };
        let label = format!("trial {trial}");
        let written = Fractions::write_matrix(&transformation);
        assert_block_normalization(&system, &normal, &written, &label);
        for block in &blocks {
            for &i in block {
                for &j in block {
                    assert_eq!(written[i][j], Atom::num(i64::from(i == j)), "{label}");
                    assert_eq!(normal.matrix[i][j], system.matrix[i][j], "{label}");
                }
            }
        }
        for entry in transformation.iter().flatten() {
            assert!(
                entry.numerator.degree(0) <= entry.denominator.degree(0),
                "{label}"
            );
        }
        // The shearing alone (the other policy) moves exponents instead.
        let (sheared, _) = with_policy(OffDiagonal::Shear, || {
            fuchsian_by_blocks(&domain, &x, &read, &components(&read), Some(64), &ok)
        })
        .unwrap()
        .unwrap();
        assert!(sheared != read, "{label}");
    }
}

#[test]
fn an_irregular_diagonal_block_is_unsupported() {
    let symbol = symbol!("normalize_block_tests::x");
    let x = Atom::var(symbol);
    // Two blocks: a regular one and an irreducible irregular one (1/x^2).
    let system = DifferentialSystem {
        variable: symbol,
        matrix: vec![
            vec![Atom::num(1) / &x, Atom::new()],
            vec![
                Atom::num(1) / x.clone().pow(5),
                Atom::num(1) / x.clone().pow(2),
            ],
        ],
    };
    assert_eq!(components(&read_fractions(&system)).len(), 2);
    for policy in [OffDiagonal::Sylvester, OffDiagonal::Shear] {
        let error = with_policy(policy, || system.fuchsian_form(64)).unwrap_err();
        assert!(matches!(error, Error::Unsupported(_)), "{error}");
        assert!(error.to_string().contains("nonnilpotent"), "{error}");
    }
}

#[test]
fn a_block_normalization_checks_its_cancellation() {
    let symbol = symbol!("normalize_block_tests::x");
    let mut s = Stream(31);
    let system = loop {
        let (system, _) = block_system(&mut s, symbol, &[3, 2, 2], &[true, true, false], false, 5);
        if system.diagonal_fuchsian_form().is_err() {
            break system;
        }
    };
    let read = read_fractions(&system);
    // Cancel at the n-th check, for every n up to the uncancelled count.
    let calls = std::cell::Cell::new(0usize);
    let counting = || {
        calls.set(calls.get() + 1);
        Ok(())
    };
    fuchsian_on_fractions(symbol, read.clone(), None, &counting)
        .unwrap()
        .unwrap();
    let total = calls.get();
    assert!(total > 5, "{total}");
    for stop in 1..=total {
        let calls = std::cell::Cell::new(0usize);
        let check = || {
            calls.set(calls.get() + 1);
            if calls.get() >= stop {
                Err(Error::Cancelled)
            } else {
                Ok(())
            }
        };
        let outcome = fuchsian_on_fractions(symbol, read.clone(), None, &check).unwrap();
        assert!(matches!(outcome, Err(Error::Cancelled)), "stop {stop}");
    }
}

/// A system of one strongly connected component takes Moser's balances on
/// the whole matrix ([`moser_on_fractions`], with the kernel balances on, as
/// in production), not the block path: `fuchsian_form` returns exactly their
/// normal form and transformation, a change of basis of the source. These
/// need not be the original atom loop's: [`fraction_tests`] compares that
/// loop with the whole-matrix reference, which turns the kernel balances off.
#[test]
fn one_component_takes_the_whole_matrix_balances() {
    let symbol = symbol!("normalize_block_tests::x");
    let x = Atom::var(symbol);
    let cubic = DifferentialSystem {
        variable: symbol,
        matrix: vec![
            vec![
                x.clone().pow(-2),
                x.clone().pow(-1) - x.clone().pow(-2) - x.clone().pow(-3),
            ],
            vec![x.clone().pow(-1), -x.clone().pow(-2)],
        ],
    };
    assert_eq!(components(&read_fractions(&cubic)).len(), 1);
    let domain = Fractions::of_symbol(&[], symbol).unwrap();
    let ok = || Ok(());
    let (normal, transformation) =
        moser_on_fractions(&domain, &x, read_fractions(&cubic), 32, false, &ok)
            .unwrap()
            .unwrap();
    let (expected, expected_transformation) = cubic.fuchsian_form(32).unwrap();
    assert_eq!(Fractions::write_matrix(&normal), expected.matrix);
    assert_eq!(
        Fractions::write_matrix(&transformation),
        expected_transformation
    );
    assert_eq!(
        cubic.change_basis(&expected_transformation).unwrap().matrix,
        expected.matrix
    );
}

/// The direct shearing equals the general change of basis by `diag(x^s)`.
#[test]
fn direct_shearing_equals_the_change_of_basis() {
    let symbol = symbol!("normalize_block_tests::x");
    let x = Atom::var(symbol);
    let domain = Fractions::of_symbol(&[], symbol).unwrap();
    let mut s = Stream(43);
    for trial in 0..40 {
        let n = s.int(1, 5) as usize;
        let a = (0..n)
            .map(|_| {
                (0..n)
                    .map(|_| domain.read(&coupling(&mut s, &x, 4)).unwrap())
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let shifts = (0..n).map(|_| s.int(0, 6)).collect::<Vec<_>>();
        let diagonal = domain.read_matrix(&diagonal_of(&shifts, &x)).unwrap();
        let expected = change_on_fractions(&domain, &a, &diagonal).unwrap();
        let actual = shear_on_fractions(&domain, &a, &shifts, &x).unwrap();
        assert_eq!(
            Fractions::write_matrix(&actual),
            Fractions::write_matrix(&expected),
            "trial {trial}"
        );
    }
}
