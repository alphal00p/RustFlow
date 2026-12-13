//! Preparations with a rational residue built on rational numbers are the
//! preparations of the atom path: the same normal system, transformation,
//! blocks, exponents and Jordan chains.
use super::*;
use crate::algebra::rational_eigen::tests::{Lcg, conjugate, jordan};
use crate::algebra::rational_eigen::{QMatrix, write};

fn q(n: i64, d: i64) -> Rational {
    Rational::from((n, d))
}

fn on_atoms<T>(f: impl FnOnce() -> T) -> T {
    ATOM_EIGENSPACES.with(|flag| flag.set(true));
    let value = f();
    ATOM_EIGENSPACES.with(|flag| flag.set(false));
    value
}

/// `residue / x + regular(x)` (plus `higher / x^2` when given), with a
/// regular part of sparse rational polynomials and simple poles away from
/// zero, as a reduced system's entries are at a regulator sample.
fn system(residue: &QMatrix, higher: Option<&QMatrix>, rng: &mut Lcg) -> DifferentialSystem {
    let x = symbol!("typed_preparation::x");
    let xa = Atom::var(x);
    let r = write(residue);
    let h = higher.map(|h| write(h));
    let n = residue.len();
    let matrix = (0..n)
        .map(|i| {
            (0..n)
                .map(|j| {
                    let mut entry = &r[i][j] / &xa;
                    if let Some(h) = &h {
                        entry = entry + &h[i][j] / (&xa * &xa);
                    }
                    if rng.chance(1, 3) {
                        let c = Atom::num(q(rng.int(-5, 5), rng.int(1, 4)));
                        let pole = Atom::num(rng.int(1, 3));
                        entry = entry + c / (&xa + pole);
                    }
                    if rng.chance(1, 4) {
                        entry = entry + Atom::num(rng.int(-2, 2)) * &xa;
                    }
                    entry
                })
                .collect()
        })
        .collect();
    DifferentialSystem {
        variable: x,
        matrix,
    }
}

fn same_preparation(system: &DifferentialSystem) {
    let context = RunContext::default();
    let typed = system.prepare_frobenius(&context);
    let atoms = on_atoms(|| system.prepare_frobenius(&context));
    match (typed, atoms) {
        (Ok(typed), Ok(atoms)) => {
            assert_eq!(format!("{:?}", typed.normal), format!("{:?}", atoms.normal));
            assert_eq!(typed.transformation, atoms.transformation);
            assert_eq!(typed.blocks, atoms.blocks);
            assert_eq!(
                format!("{:?}", typed.eigenspaces),
                format!("{:?}", atoms.eigenspaces)
            );
            assert_eq!(typed.nonzero_conditions, atoms.nonzero_conditions);
            assert_eq!(
                super::prep_bench::preparation_digest(&typed),
                super::prep_bench::preparation_digest(&atoms)
            );
        }
        (Err(typed), Err(atoms)) => assert_eq!(format!("{typed:?}"), format!("{atoms:?}")),
        (typed, atoms) => panic!(
            "typed {:?} differs from atoms {:?}",
            typed.map(|_| ()),
            atoms.map(|_| ())
        ),
    }
}

#[test]
fn fuchsian_systems_prepare_identically_on_numbers_and_atoms() {
    let mut rng = Lcg(41);
    let cases: Vec<Vec<(Rational, usize)>> = vec![
        vec![(q(1, 3), 1), (q(-1, 4), 1), (q(2, 5), 1)],
        // Defective blocks with integer-spaced resonances.
        vec![(q(0, 1), 2), (q(1, 1), 1), (q(-1, 1), 2), (q(2, 1), 1)],
        // Repeated eigenvalue with chains of different lengths.
        vec![(q(-3, 50000), 3), (q(-3, 50000), 1), (q(1, 25000), 2)],
        vec![(q(1, 2), 1), (q(3, 2), 2), (q(-1, 2), 3), (q(1, 2), 1)],
    ];
    for blocks in cases {
        let residue = conjugate(&jordan(&blocks), &mut rng, (1, 3));
        same_preparation(&system(&residue, None, &mut rng));
    }
}

#[test]
fn balanced_systems_prepare_identically_on_numbers_and_atoms() {
    // A nilpotent second-order pole needs balances before the residue.
    let mut rng = Lcg(43);
    for n in [3usize, 5] {
        let blocks = (0..n).map(|i| (q(i as i64 - 1, 2), 1)).collect::<Vec<_>>();
        let residue = conjugate(&jordan(&blocks), &mut rng, (1, 3));
        let mut higher = vec![vec![Rational::zero(); n]; n];
        higher[0][n - 1] = q(1, 1);
        same_preparation(&system(&residue, Some(&higher), &mut rng));
    }
}

#[test]
fn irrational_residues_fail_identically_on_numbers_and_atoms() {
    let mut rng = Lcg(47);
    let mut residue = jordan(&[(q(1, 3), 1), (q(0, 1), 2)]);
    residue[1][1] = q(0, 1);
    residue[1][2] = q(3, 1);
    residue[2][1] = q(1, 1);
    residue[2][2] = q(0, 1);
    let residue = conjugate(&residue, &mut rng, (1, 2));
    let system = system(&residue, None, &mut rng);
    assert!(matches!(
        system.prepare_frobenius(&RunContext::default()),
        Err(Error::Unsupported(_))
    ));
    same_preparation(&system);
}

#[test]
fn twenty_master_structured_system_prepares_identically() {
    let mut rng = Lcg(53);
    let mut blocks = Vec::new();
    let mut size = 0;
    while size < 20 {
        let block = (rng.int(1, 3) as usize).min(20 - size);
        blocks.push((q(rng.int(-3, 3), rng.int(1, 2)), block));
        size += block;
    }
    let residue = conjugate(&jordan(&blocks), &mut rng, (1, 10));
    same_preparation(&system(&residue, None, &mut rng));
}

/// Real reduced systems from the solver's cache, when
/// `RUSTFLOW_FROBENIUS_COMPARE` names a cached `system-*.json` file or a
/// directory of them (at most `RUSTFLOW_FROBENIUS_BENCH_LIMIT`, default 4,
/// of at most `RUSTFLOW_FROBENIUS_COMPARE_MAX` masters, default 30).
#[test]
#[ignore = "offline comparison; set RUSTFLOW_FROBENIUS_COMPARE"]
fn cached_systems_prepare_identically_on_numbers_and_atoms() {
    let Some(path) = std::env::var_os("RUSTFLOW_FROBENIUS_COMPARE") else {
        return;
    };
    let path = std::path::PathBuf::from(path);
    let limit = std::env::var("RUSTFLOW_FROBENIUS_BENCH_LIMIT")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(4usize);
    let maximum = std::env::var("RUSTFLOW_FROBENIUS_COMPARE_MAX")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(30usize);
    let files = if path.is_dir() {
        std::fs::read_dir(&path)
            .unwrap()
            .filter_map(|e| Some(e.ok()?.path()))
            .collect::<Vec<_>>()
    } else {
        vec![path]
    };
    let mut compared = 0;
    for file in files {
        if compared >= limit {
            break;
        }
        let Some(key) = file
            .file_name()
            .and_then(|n| n.to_str())
            .and_then(|n| n.strip_prefix("system-")?.strip_suffix(".json"))
            .map(str::to_owned)
        else {
            continue;
        };
        let Some(system) = super::prep_bench::load_cached_system(&file, &key) else {
            continue;
        };
        if system.matrix.len() > maximum {
            continue;
        }
        compared += 1;
        for at_infinity in [false, true] {
            let system = if at_infinity {
                system.invert_variable(symbol!("symbolica_amflow::z"))
            } else {
                system.clone()
            };
            let start = std::time::Instant::now();
            same_preparation(&system);
            println!(
                "{} n={} infinity={at_infinity} identical ({:.2}s)",
                &key[..12],
                system.matrix.len(),
                start.elapsed().as_secs_f64()
            );
        }
    }
}

/// `T^-1 (A T - T')` for `T = (I + N1 / x)(I + N2 / x^2)` with nilpotent
/// strictly upper triangular `N1`, `N2`: a Fuchsian system with hidden
/// poles of order up to four that the normalization must balance away.
fn gauged(residue: &QMatrix, rng: &mut Lcg) -> DifferentialSystem {
    let n = residue.len();
    let base = system(residue, None, rng);
    let x = Atom::var(base.variable);
    let nilpotent = |rng: &mut Lcg, power: i64| {
        (0..n)
            .map(|i| {
                (0..n)
                    .map(|j| {
                        let identity = Atom::num(i64::from(i == j));
                        if j > i && rng.chance(1, 3) {
                            identity + Atom::num(rng.int(-2, 2)) / x.clone().pow(power)
                        } else {
                            identity
                        }
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>()
    };
    let t1 = nilpotent(rng, 1);
    let t2 = nilpotent(rng, 2);
    let t = algebra::matmul(&t1, &t2);
    base.change_basis(&t).unwrap()
}

#[test]
fn closed_form_balances_equal_general_changes_of_basis() {
    let mut rng = Lcg(59);
    for n in [3usize, 4, 6, 8, 12] {
        let blocks = (0..n)
            .map(|i| (q((i % 4) as i64 - 1, (i % 3) as i64 + 1), 1))
            .collect::<Vec<_>>();
        let residue = conjugate(&jordan(&blocks), &mut rng, (1, 3));
        let system = gauged(&residue, &mut rng);
        let closed = system.fuchsian_form(32);
        crate::normalize::DENSE_BALANCES.with(|flag| flag.set(true));
        let dense = system.fuchsian_form(32);
        crate::normalize::DENSE_BALANCES.with(|flag| flag.set(false));
        match (closed, dense) {
            (Ok((a, t)), Ok((b, u))) => {
                assert_eq!(a.matrix, b.matrix, "n = {n}");
                assert_eq!(t, u, "n = {n}");
            }
            (Err(a), Err(b)) => assert_eq!(format!("{a:?}"), format!("{b:?}")),
            (a, b) => panic!("closed {:?} differs from dense {:?}", a.map(|_| ()), b.map(|_| ())),
        }
        same_preparation(&system);
    }
}
