//! Randomized differential tests against a simple, independent rational
//! reference (`i128` numerator / denominator, Euclid gcd), written without
//! any code from the crate. Inputs are small enough that `i128` never
//! overflows, so the reference is exact.

use crate::endpoint_cert::solve::solve;
use crate::endpoint_cert::*;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Q {
    n: i128,
    d: i128,
}
fn gcd(a: i128, b: i128) -> i128 {
    let (mut a, mut b) = (a.abs(), b.abs());
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}
impl Q {
    fn new(n: i128, d: i128) -> Self {
        assert!(d != 0);
        let g = gcd(n, d).max(1);
        let s = if d < 0 { -1 } else { 1 };
        Self {
            n: s * n / g,
            d: s * d / g,
        }
    }
    fn add(self, o: Self) -> Self {
        Self::new(self.n * o.d + o.n * self.d, self.d * o.d)
    }
    fn sub(self, o: Self) -> Self {
        Self::new(self.n * o.d - o.n * self.d, self.d * o.d)
    }
    fn mul(self, o: Self) -> Self {
        Self::new(self.n * o.n, self.d * o.d)
    }
    fn div(self, o: Self) -> Self {
        Self::new(self.n * o.d, self.d * o.n)
    }
    fn floor(self) -> i128 {
        self.n.div_euclid(self.d)
    }
    fn text(self) -> String {
        format!("{}/{}", self.n, self.d)
    }
    fn big(self) -> BigRat {
        BigRat::parse(&self.text()).unwrap()
    }
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn small(&mut self, m: i128) -> i128 {
        (self.next() % (2 * m as u64 + 1)) as i128 - m
    }
    fn q(&mut self) -> Q {
        let d = (self.next() % 999 + 1) as i128;
        Q::new(self.small(1_000_000), d)
    }
}

fn f64_to_q(x: f64) -> BigRat {
    Dyadic::from_f64(x).unwrap().to_rat().unwrap()
}

#[test]
fn bigrat_matches_reference() {
    let mut r = Rng(0x2545_f491_4f6c_dd1d);
    for _ in 0..3000 {
        let (a, b) = (r.q(), r.q());
        assert_eq!(&a.big() + &b.big(), a.add(b).big());
        assert_eq!(&a.big() - &b.big(), a.sub(b).big());
        assert_eq!(&a.big() * &b.big(), a.mul(b).big());
        if b.n != 0 {
            assert_eq!(a.big().div(&b.big()).unwrap(), a.div(b).big());
        }
        assert_eq!(a.big().cmp(&b.big()), (a.n * b.d).cmp(&(b.n * a.d)));
        assert_eq!(a.big().floor().to_string(), a.floor().to_string());
        // Decimal literals: value = m * 10^e, parsed exactly.
        let (m, e) = (r.small(99_999), r.small(12) as i32);
        let lit = format!("{m}e{e}");
        let expect = if e >= 0 {
            Q::new(m * 10i128.pow(e as u32), 1)
        } else {
            Q::new(m, 10i128.pow((-e) as u32))
        };
        assert_eq!(BigRat::parse(&lit).unwrap(), expect.big(), "{lit}");
    }
}

#[test]
fn ball_operations_enclose_reference_results() {
    let mut r = Rng(0x9e37_79b9_7f4a_7c15);
    for _ in 0..1500 {
        let p = (r.next() % 90 + 2) as u32;
        let (a, b, c) = (r.q(), r.q(), r.q());
        let (ba, bb, bc) = (
            Ball::from_rat(&a.big(), p).unwrap(),
            Ball::from_rat(&b.big(), p).unwrap(),
            Ball::from_rat(&c.big(), p).unwrap(),
        );
        assert!(ba.contains_rat(&a.big()).unwrap());
        // a*b + c - a, every step rounded at p bits.
        let lhs = ba
            .mul(&bb, p)
            .unwrap()
            .add(&bc, p)
            .unwrap()
            .sub(&ba, p)
            .unwrap();
        assert!(
            lhs.contains_rat(&a.mul(b).add(c).sub(a).big()).unwrap(),
            "p={p} {a:?} {b:?} {c:?}"
        );
        // Complex product of boxes encloses the exact Gaussian product.
        let (za, zb) = (
            GaussRat::new(a.big(), b.big()),
            GaussRat::new(c.big(), a.big()),
        );
        let pz = CBall::from_gauss(&za, p)
            .unwrap()
            .mul(&CBall::from_gauss(&zb, p).unwrap(), p)
            .unwrap();
        let exact = GaussRat::new(a.mul(c).sub(b.mul(a)).big(), a.mul(a).add(b.mul(c)).big());
        assert!(pz.contains_gauss(&exact).unwrap());
        // Modulus upper bound dominates the exact modulus.
        let m = pz.abs_upper_modulus().unwrap().to_rat().unwrap().unwrap();
        assert!(&m * &m >= exact.norm_sq());
        // Tolerance comparisons agree with the exact reference.
        let rad = Mag::from_rat_up(&b.big()).unwrap();
        let tol = Q::new(c.n.abs() + 1, c.d);
        let t = Tolerance::new(tol.big(), NormKind::ComponentMax).unwrap();
        let bx = CBall::real(Ball {
            mid: Dyadic::zero(),
            rad: rad.clone(),
        });
        let within = rad.to_rat().unwrap().unwrap() <= tol.big();
        assert_eq!(
            t.check(&bx, &Mag::zero()).unwrap() == FiniteCheck::Within,
            within
        );
    }
}

#[test]
fn f64_intervals_enclose_reference_results() {
    let mut r = Rng(0xdead_beef_cafe_f00d);
    for _ in 0..3000 {
        let (a, b) = (r.q(), r.q());
        let (fa, fb) = (a.n as f64 / a.d as f64, b.n as f64 / b.d as f64);
        // Exact values of the f64 inputs, then interval ops on them.
        let (qa, qb) = (f64_to_q(fa), f64_to_q(fb));
        let (ia, ib) = (
            F64Interval::point(fa).unwrap(),
            F64Interval::point(fb).unwrap(),
        );
        let inside = |i: F64Interval, v: &BigRat| f64_to_q(i.lo()) <= *v && *v <= f64_to_q(i.hi());
        assert!(inside(ia + ib, &(&qa + &qb)));
        assert!(inside(ia - ib, &(&qa - &qb)));
        assert!(inside(ia * ib, &(&qa * &qb)));
        if fb != 0.0 {
            assert!(inside(ia.checked_div(ib).unwrap(), &qa.div(&qb).unwrap()));
        } else {
            assert!(ia.checked_div(ib).is_err());
        }
    }
}

#[test]
fn verified_solve_encloses_reference_solutions() {
    let mut r = Rng(0x1234_5678_9abc_def1);
    let (mut solved, mut refused_nonsingular) = (0, 0);
    for _ in 0..300 {
        let n = (r.next() % 2 + 2) as usize;
        let m: Vec<Vec<Q>> = (0..n)
            .map(|_| {
                (0..n)
                    .map(|_| Q::new(r.small(20), (r.next() % 5 + 1) as i128))
                    .collect()
            })
            .collect();
        let x: Vec<Q> = (0..n)
            .map(|_| Q::new(r.small(50), (r.next() % 7 + 1) as i128))
            .collect();
        let v: Vec<Q> = (0..n)
            .map(|i| (0..n).fold(Q::new(0, 1), |acc, j| acc.add(m[i][j].mul(x[j]))))
            .collect();
        // Exact reference determinant (cofactor expansion) to skip singular draws.
        let det = if n == 2 {
            m[0][0].mul(m[1][1]).sub(m[0][1].mul(m[1][0]))
        } else {
            let minor = |a: usize, b: usize, c: usize, d: usize| {
                m[1][a].mul(m[2][b]).sub(m[1][c].mul(m[2][d]))
            };
            m[0][0]
                .mul(minor(1, 2, 2, 1))
                .sub(m[0][1].mul(minor(0, 2, 2, 0)))
                .add(m[0][2].mul(minor(0, 1, 1, 0)))
        };
        let p = 160;
        let mb: Vec<Vec<CBall>> = m
            .iter()
            .map(|row| {
                row.iter()
                    .map(|z| CBall::real(Ball::from_rat(&z.big(), p).unwrap()))
                    .collect()
            })
            .collect();
        let vb: Vec<CBall> = v
            .iter()
            .map(|z| CBall::real(Ball::from_rat(&z.big(), p).unwrap()))
            .collect();
        match solve(&mb, &vb, p) {
            Ok(sol) => {
                assert!(
                    det.n != 0,
                    "a verified solution implies a nonsingular matrix"
                );
                for (c, xj) in sol.c.iter().zip(&x) {
                    assert!(
                        c.contains_gauss(&GaussRat::real(xj.big())).unwrap(),
                        "{m:?} {x:?}"
                    );
                }
                solved += 1;
            }
            // Refusal is always safe; it must be rare for nonsingular draws.
            Err(_) => refused_nonsingular += usize::from(det.n != 0),
        }
    }
    assert!(
        solved > 200 && refused_nonsingular <= 5,
        "{solved} {refused_nonsingular}"
    );
}
