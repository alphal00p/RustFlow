//! The register form of the resonant solve takes the same pivots and
//! returns the same values, bit for bit, as the allocating form.
use super::*;

fn entry(p: Precision, seed: &mut u64) -> C {
    *seed = seed
        .wrapping_mul(6364136223846793005)
        .wrapping_add(1442695040888963407);
    let re = ((*seed >> 33) % 2001) as i64 - 1000;
    *seed = seed
        .wrapping_mul(6364136223846793005)
        .wrapping_add(1442695040888963407);
    let im = ((*seed >> 33) % 2001) as i64 - 1000;
    p.div(&p.complex(re, im), &p.i(997))
}

fn identical(a: &[C], b: &[C]) -> bool {
    a.len() == b.len()
        && a.iter().zip(b).all(|(x, y)| {
            [(&x.re, &y.re), (&x.im, &y.im)].iter().all(|(u, v)| {
                u.prec() == v.prec()
                    && u.as_raw().is_nan() == v.as_raw().is_nan()
                    && (u.as_raw().is_nan()
                        || (u.as_raw() == v.as_raw() && u.is_sign_negative() == v.is_sign_negative()))
            })
        })
}

/// The resonant system of a recurrence order: `count` copies of a singular
/// `m` on the diagonal and `(l + 1) I` above it.
fn resonant(p: Precision, m: &[Vec<C>], count: usize) -> Vec<Vec<C>> {
    let n = m.len();
    let size = n * count;
    let mut system = vec![vec![p.zero(); size]; size];
    for l in 0..count {
        for i in 0..n {
            for j in 0..n {
                system[l * n + i][l * n + j] = m[i][j].clone();
            }
            if l + 1 < count {
                system[l * n + i][(l + 1) * n + i] = p.i((l + 1) as i64);
            }
        }
    }
    system
}

#[test]
fn register_resonant_solves_match_allocating_ones() -> Result<()> {
    let context = RunContext::default();
    let mut solved = 0;
    let mut inconsistent = 0;
    for bits in [64, 201, 700] {
        let p = Precision { bits };
        let mut seed = u64::from(bits) + 5;
        for n in 1..5 {
            for case in 0..6 {
                // A singular m: its last row is a combination of the others
                // (or zero), with exact zeros and equal-norm candidates.
                let mut m = (0..n)
                    .map(|_| (0..n).map(|_| entry(p, &mut seed)).collect::<Vec<_>>())
                    .collect::<Vec<_>>();
                if case % 2 == 1 {
                    m.iter_mut().for_each(|row| row[0] = p.i(2));
                }
                let last = if n > 1 {
                    (0..n)
                        .map(|j| p.add(&p.mul(&p.i(3), &m[0][j]), &m[n - 2][j]))
                        .collect()
                } else {
                    vec![p.zero(); n]
                };
                m[n - 1] = last;
                for count in 1..3 {
                    let system = resonant(p, &m, count);
                    let size = system.len();
                    // A consistent right-hand side (the image of a vector),
                    // and a random one, usually inconsistent.
                    let x = (0..size).map(|_| entry(p, &mut seed)).collect::<Vec<_>>();
                    let image = system
                        .iter()
                        .map(|row| {
                            row.iter()
                                .zip(&x)
                                .fold(p.zero(), |s, (a, v)| p.add(&s, &p.mul(a, v)))
                        })
                        .collect::<Vec<_>>();
                    let random = (0..size).map(|_| entry(p, &mut seed)).collect::<Vec<_>>();
                    for rhs in [image, random] {
                        let expected = solve_any_allocating(
                            p,
                            system.clone(),
                            rhs.clone(),
                            &p.real(0),
                            &context,
                        );
                        let actual =
                            solve_any(p, system.clone(), rhs.clone(), &p.real(0), &context);
                        match (&expected, &actual) {
                            (Ok(a), Ok(b)) => {
                                assert!(identical(a, b), "{bits} {n} {case} {count}");
                                solved += 1;
                            }
                            (Err(a), Err(b)) => {
                                assert_eq!(format!("{a:?}"), format!("{b:?}"));
                                inconsistent += 1;
                            }
                            _ => panic!("{expected:?} vs {actual:?}"),
                        }
                    }
                }
            }
        }
    }
    assert!(solved > 50 && inconsistent > 20, "{solved} {inconsistent}");
    Ok(())
}
