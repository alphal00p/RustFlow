//! Fuzz: the register resonant solve against the allocating one on
//! rank-deficient systems with entries at the rank tolerance, negative
//! zeros, wide entries (which must fall back) and both strictness modes.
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

#[test]
fn register_resonant_solves_on_hard_systems() {
    let context = RunContext::default();
    let (mut solved, mut failed, mut wide_cases) = (0, 0, 0);
    for bits in [64u32, 133, 402] {
        let p = Precision { bits };
        let wide = Precision { bits: bits + 64 };
        let tol = C::new(p.tolerance(bits / 4), p.real(0));
        for seed in 0..1200u64 {
            let mut s = Stream(seed * 31 + u64::from(bits));
            let n = 1 + s.below(6) as usize;
            let widen = s.below(10) == 0;
            let value = |s: &mut Stream| {
                let base = p.scale(&p.complex(s.int(6), s.int(3)), 1, 1 + s.below(4) as i64);
                match s.below(10) {
                    0 => p.zero(),
                    1 => p.neg(&p.zero()),
                    // At, just above and below the rank tolerance.
                    2 => tol.clone(),
                    3 => p.mul(&base, &tol),
                    4 => p.mul(&p.mul(&base, &tol), &p.scale(&p.i(1), 1, 1000)),
                    _ => base,
                }
            };
            let mut a = (0..n).map(|_| (0..n).map(|_| value(&mut s)).collect::<Vec<_>>()).collect::<Vec<_>>();
            // Rank deficiency: a combination of rows, or a zero column.
            if n > 1 && s.below(2) == 0 {
                let (i, j) = (s.below(n as u64) as usize, s.below(n as u64) as usize);
                if i != j {
                    a[i] = a[j].iter().map(|v| p.mul(v, &p.i(3))).collect();
                }
            }
            if s.below(4) == 0 {
                let j = s.below(n as u64) as usize;
                a.iter_mut().for_each(|row| row[j] = p.zero());
            }
            let x = (0..n).map(|_| value(&mut s)).collect::<Vec<_>>();
            let mut b = if s.below(2) == 0 {
                a.iter()
                    .map(|row| row.iter().zip(&x).fold(p.zero(), |t, (c, v)| p.add(&t, &p.mul(c, v))))
                    .collect::<Vec<_>>()
            } else {
                (0..n).map(|_| value(&mut s)).collect()
            };
            if widen {
                // One entry and one right-hand side at more bits.
                a[0][0] = wide.scale(&wide.complex(s.int(9), 1), 1, 7);
                b[n - 1] = wide.scale(&wide.complex(1, s.int(9)), 1, 3);
                wide_cases += 1;
            }
            for strict in [false, true] {
                let expected = solve_any_allocating(p, a.clone(), b.clone(), &context, strict);
                let actual = solve_any(p, a.clone(), b.clone(), &context, strict);
                match (&expected, &actual) {
                    (Ok(x), Ok(y)) => {
                        assert!(identical(x, y), "{bits} bits, seed {seed}, strict {strict}\n{x:?}\n{y:?}");
                        solved += 1;
                    }
                    (Err(x), Err(y)) => {
                        assert_eq!(format!("{x:?}"), format!("{y:?}"));
                        failed += 1;
                    }
                    _ => panic!("{bits} bits, seed {seed}, strict {strict}: {expected:?} vs {actual:?}"),
                }
            }
        }
    }
    eprintln!("resonant solves: {solved} solved alike, {failed} failed alike, {wide_cases} systems with wide operands");
    assert!(solved > 500 && failed > 500);
}
