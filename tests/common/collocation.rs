//! Systems with solutions known in closed form for the tests and the benchmark
//! of the collocation transport. Synthetic numbers only.
use rug::{Complex, Float, Rational, ops::Pow, rand::RandState};

use std::sync::Arc;
use symbolica::prelude::*;
use symbolica_amflow::Result;
use symbolica_amflow::collocation::*;

pub const BITS: u32 = 700;

pub fn parameter() -> Symbol {
    symbol!("collocation_test::x")
}

pub fn lane_parameter() -> Symbol {
    symbol!("collocation_test::eps")
}

pub fn point(x: impl Into<rug::Rational>) -> ExactPoint {
    ExactPoint::real([(parameter(), x.into())])
}

pub fn q(n: i64, d: i64) -> Rational {
    Rational::from((n, d))
}

fn float(x: &Rational) -> Float {
    Float::with_val(BITS, x)
}

type Matrix = Vec<Vec<Float>>;

/// `X` with `X m = b`, by elimination on the transposed equations.
fn divide_right(b: &Matrix, m: &Matrix) -> Option<Matrix> {
    let n = m.len();
    // rows: m^T | b^T
    let mut rows = (0..n)
        .map(|i| {
            (0..n)
                .map(|j| m[j][i].clone())
                .chain((0..n).map(|j| b[j][i].clone()))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    for c in 0..n {
        let pivot =
            (c..n).max_by(|&i, &j| rows[i][c].cmp_abs(&rows[j][c]).expect("finite numbers"))?;
        rows.swap(c, pivot);
        if rows[c][c].get_exp()? < -(BITS as i32) / 2 {
            return None;
        }
        let inverse = rows[c][c].clone().recip();
        let head = rows[c].clone();
        for (i, row) in rows.iter_mut().enumerate() {
            if i != c {
                let factor = Float::with_val(BITS, &row[c] * &inverse);
                for (x, y) in row.iter_mut().zip(&head) {
                    *x -= Float::with_val(BITS, &factor * y);
                }
            }
        }
        for x in &mut rows[c] {
            *x *= &inverse;
        }
    }
    Some(
        (0..n)
            .map(|j| (0..n).map(|i| rows[i][n + j].clone()).collect())
            .collect(),
    )
}

/// Functions `f_c = ((x - a) / -a)^(p_c + lane) ((b - x) / b)^(q_c)`, mixed by
/// polynomials: `Y = T(x) f`. The solution is singular at the walls `a` and `b`
/// only; the zeros of `det T` are poles of the matrix.
#[derive(Clone)]
pub struct Mixed {
    pub n: usize,
    pub a: Rational,
    pub b: Rational,
    powers: Vec<(Rational, Rational)>,
    /// Coefficients of Legendre polynomials on `[0, 1]`.
    mixing: Vec<Vec<Vec<Rational>>>,
    /// Factors `((x - r)^2 + d^2)` of the columns of `T`.
    zeros: Vec<(Rational, Rational)>,
}

impl Mixed {
    /// `degree * n` zeros of `det T` at random places near the way and those of
    /// `zeros`, one pair for every column.
    pub fn new(
        n: usize,
        (a, b): (Rational, Rational),
        degree: usize,
        zeros: Vec<(Rational, Rational)>,
        seed: u32,
    ) -> Self {
        let mut state = RandState::new();
        state.seed(&rug::Integer::from(seed));
        let mut number = |scale: i64| q(i64::from(state.bits(12)) - 2048, 2048) * q(scale, 100);
        let powers = (0..n).map(|_| (number(90), number(90))).collect();
        let mixing = (0..=degree)
            .map(|_| {
                (0..n)
                    .map(|_| (0..n).map(|_| number(100)).collect())
                    .collect()
            })
            .collect();
        Self {
            n,
            a,
            b,
            powers,
            mixing,
            zeros,
        }
    }

    /// Number of false poles.
    pub fn poles(&self) -> usize {
        self.n * (self.mixing.len() - 1) + 2 * self.zeros.len()
    }

    /// `T` and `dT/dx`.
    fn mixing(&self, x: &Rational) -> (Matrix, Matrix) {
        let n = self.n;
        let zero = || vec![vec![Rational::new(); n]; n];
        let (mut t, mut d) = (zero(), zero());
        let z = Rational::from(x * 2) - 1;
        let (mut p0, mut p1) = (Rational::new(), Rational::from(1));
        let (mut d0, mut d1) = (Rational::new(), Rational::new());
        for (k, coefficients) in self.mixing.iter().enumerate() {
            for i in 0..n {
                for j in 0..n {
                    t[i][j] += Rational::from(&coefficients[i][j] * &p1);
                    d[i][j] += Rational::from(&coefficients[i][j] * &d1) * 2;
                }
            }
            let k = k as i64;
            let next = (Rational::from(&z * &p1) * (2 * k + 1) - Rational::from(&p0 * k)) / (k + 1);
            let slope = ((Rational::from(&z * &d1) + &p1) * (2 * k + 1) - Rational::from(&d0 * k))
                / (k + 1);
            (p0, p1) = (p1, next);
            (d0, d1) = (d1, slope);
        }
        for (j, (r, distance)) in self.zeros.iter().enumerate() {
            let u = Rational::from(x - r);
            let f = Rational::from(&u * &u) + Rational::from(distance * distance);
            let slope = u * 2;
            for i in 0..n {
                d[i][j] = Rational::from(&d[i][j] * &f) + Rational::from(&t[i][j] * &slope);
                t[i][j] *= &f;
            }
        }
        let floats = |m: Vec<Vec<Rational>>| {
            m.iter()
                .map(|row| row.iter().map(float).collect())
                .collect()
        };
        (floats(t), floats(d))
    }

    pub fn exact(&self, x: &Rational, lane: &Rational) -> Vec<Complex> {
        let left = Float::with_val(BITS, Rational::from(&self.a - x) / &self.a);
        let right = Float::with_val(BITS, Rational::from(&self.b - x) / &self.b);
        let f = self
            .powers
            .iter()
            .map(|(p, r)| {
                left.clone().pow(float(&Rational::from(p + lane))) * right.clone().pow(float(r))
            })
            .collect::<Vec<_>>();
        self.mixing(x)
            .0
            .iter()
            .map(|row| {
                let sum = row.iter().zip(&f).fold(Float::new(BITS), |sum, (t, f)| {
                    sum + Float::with_val(BITS, t * f)
                });
                Complex::with_val(BITS, (sum, 0))
            })
            .collect()
    }

    /// The matrix `(T' + T B) T^-1`; `None` at a pole.
    pub fn matrix(&self, x: &Rational, lane: &Rational) -> Option<Matrix> {
        let (t, mut d) = self.mixing(x);
        for (j, (p, r)) in self.powers.iter().enumerate() {
            let log = Rational::from(p + lane) / Rational::from(x - &self.a)
                + Rational::from(r) / Rational::from(x - &self.b);
            for i in 0..self.n {
                d[i][j] += Float::with_val(BITS, &t[i][j] * &log);
            }
        }
        divide_right(&d, &t)
    }

    pub fn walls(&self) -> Vec<Wall> {
        [("a", &self.a), ("b", &self.b)]
            .map(|(name, value)| Wall {
                name: name.into(),
                form: Atom::var(parameter()) - Atom::num(value.clone()),
            })
            .into()
    }

    pub fn source(&self, walls: Vec<Wall>) -> SampleSource {
        self.faulty_source(walls, |_, _, _| 0)
    }

    /// The source that reports a pole at `pole`.
    pub fn source_with_pole(&self, walls: Vec<Wall>, pole: Rational) -> SampleSource {
        self.source_with(walls, move |x| *x == pole, |_, _, _| 0)
    }

    /// The source with a change `fault(x, lane, matrix)` of its samples, which
    /// returns the bits that it admits to have lost.
    pub fn faulty_source(
        &self,
        walls: Vec<Wall>,
        fault: impl Fn(&Rational, usize, &mut Matrix) -> u32 + Send + Sync + 'static,
    ) -> SampleSource {
        self.source_with(walls, |_| false, fault)
    }

    fn source_with(
        &self,
        walls: Vec<Wall>,
        pole: impl Fn(&Rational) -> bool + Send + Sync + 'static,
        fault: impl Fn(&Rational, usize, &mut Matrix) -> u32 + Send + Sync + 'static,
    ) -> SampleSource {
        let (n, system) = (self.n, Arc::new(self.clone()));
        let entries = (0..n as u32)
            .flat_map(|i| (0..n as u32).map(move |j| (i, j)))
            .collect();
        let pattern = BlockPattern::new(n, entries).unwrap();
        SampleSource::new(
            format!("mixed powers {n} {} {}", self.a, self.b),
            pattern,
            walls,
            move |line: &Line, lanes: &LaneSet, x: &Rational, _bits, out: &mut SampleValues| {
                let from = &line.from.0[&parameter()].0;
                let step = Rational::from(&line.to.0[&parameter()].0 - from);
                let place = Rational::from(&step * x) + from;
                let mut report = SampleReport::default();
                for (lane, value) in lanes.values.iter().enumerate() {
                    let matrix = system.matrix(&place, value).filter(|_| !pole(&place));
                    let Some(mut matrix) = matrix else {
                        return Ok(SampleReport {
                            pole: true,
                            ..Default::default()
                        });
                    };
                    report.lost_bits = report.lost_bits.max(fault(&place, lane, &mut matrix));
                    for (entry, value) in matrix.iter().flatten().enumerate() {
                        out.set_real(entry, lane, &Float::with_val(BITS, value * &step))?;
                    }
                }
                Ok(report)
            },
        )
    }

    pub fn start(
        &self,
        source: &dyn ConnectionSource,
        lanes: &LaneSet,
        digits: u32,
    ) -> LaneBoundary {
        self.boundary(source, lanes, &Rational::new(), digits)
    }

    pub fn boundary(
        &self,
        source: &dyn ConnectionSource,
        lanes: &LaneSet,
        x: &Rational,
        digits: u32,
    ) -> LaneBoundary {
        let values = lanes
            .values
            .iter()
            .map(|lane| self.exact(x, lane))
            .collect();
        LaneBoundary::supplied(source, point(x.clone()), lanes.clone(), values, digits)
    }

    /// Largest modulus of every function on the way, by lane.
    pub fn scales(&self, lanes: &LaneSet) -> Vec<Vec<f64>> {
        lanes
            .values
            .iter()
            .map(|lane| {
                let mut scales = vec![0.0_f64; self.n];
                for i in 0..=50 {
                    for (scale, value) in scales.iter_mut().zip(self.exact(&q(i, 50), lane)) {
                        *scale = scale.max(value.real().to_f64().abs());
                    }
                }
                scales
            })
            .collect()
    }
}

pub fn lanes(count: usize) -> LaneSet {
    LaneSet {
        parameter: lane_parameter(),
        values: (0..count as i64).map(|k| q(2 * k + 1, 101)).collect(),
    }
}

/// Modulus of the difference in binary64.
pub fn difference(a: &Complex, b: &Complex) -> f64 {
    let bits = a.prec().0.max(b.prec().0);
    Float::with_val(53, Complex::with_val(bits, a - b).abs_ref()).to_f64()
}

/// The functions of these tests have no singular point next to the way besides the walls, and
/// say so. Sources that know their zeros do not look at it.
pub fn options(digits: u32) -> CollocationOptions {
    CollocationOptions {
        digits,
        nothing_nearer: Some(0.2),
        ..Default::default()
    }
}

/// Plan and transport.
pub fn run(
    source: &dyn ConnectionSource,
    start: &LaneBoundary,
    target: &ExactPoint,
    options: &CollocationOptions,
) -> Result<LaneTransport> {
    let plan = plan(source, start, target, options)?;
    transport(source, start, &plan, &Default::default())
}
