//! The variable of one cell, nested points and the matrix of the derivative.
use super::arithmetic::Words;
use rug::{Float, Rational, ops::CompleteRound};

/// The variable `u(x)` of a cell. The moved wall goes to infinity.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) enum Map {
    /// `u = x`.
    Linear,
    /// `u = log(x - a)`, `a` to the left of the cell.
    Left(Rational),
    /// `u = -log(b - x)`, `b` to the right of the cell.
    Right(Rational),
    /// `u = log((x - a) / (b - x))`.
    Both(Rational, Rational),
}

/// One part of the way, `from < x < to`, with its variable. The positions `t`
/// of its points are `(u(x) - u(from)) / (u(to) - u(from))`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct Cell {
    pub(super) from: Rational,
    pub(super) to: Rational,
    pub(super) map: Map,
}

type Pair = (f64, f64);

/// A part of the way between two neighbouring nodes.
#[derive(Clone)]
pub(super) struct Gap {
    /// Its ends, in the variable `t` and in `x`.
    ends: [(f64, Rational); 2],
    middle: Rational,
    /// Logarithm of the modulus of `prod_j (t - t_j)` in the middle, over the nodes
    /// at which the equations hold, and its sign.
    size: f64,
    sign: f64,
}

impl Gap {
    fn step(&self) -> f64 {
        self.ends[1].0 - self.ends[0].0
    }

    fn width(&self) -> f64 {
        Rational::from(&self.ends[1].1 - &self.ends[0].1).to_f64()
    }
}

/// The gaps of a cell.
pub(super) struct Gaps<'a> {
    cell: &'a Cell,
    /// Nodes at which the equations hold, in `t` and in `x`.
    zeros: Vec<f64>,
    nodes: Vec<Rational>,
    list: Vec<Gap>,
}

impl<'a> Gaps<'a> {
    /// `nodes` in any order after the first one, the start.
    pub(super) fn new(cell: &'a Cell, nodes: &[Rational]) -> Self {
        let mut sorted = nodes
            .iter()
            .map(|x| (cell.position(x), x.clone()))
            .collect::<Vec<_>>();
        let zeros = sorted[1..].iter().map(|node| node.0).collect();
        let points = nodes[1..].to_vec();
        sorted.sort_unstable_by(|a, b| a.1.cmp(&b.1));
        let mut gaps = Self {
            cell,
            zeros,
            nodes: points,
            list: Vec::new(),
        };
        gaps.list = sorted
            .windows(2)
            .map(|pair| gaps.gap([pair[0].clone(), pair[1].clone()]))
            .collect();
        gaps
    }

    fn gap(&self, ends: [(f64, Rational); 2]) -> Gap {
        let middle = Rational::from(&ends[0].1 + &ends[1].1) / 2u32;
        let t = self.cell.position(&middle);
        let above = self.zeros.iter().filter(|zero| **zero > t).count();
        Gap {
            size: self.zeros.iter().map(|zero| (t - zero).abs().ln()).sum(),
            sign: if above % 2 == 0 { 1.0 } else { -1.0 },
            ends,
            middle,
        }
    }

    /// The gaps, divided until none is wider than its distance from `zero`.
    fn towards(&self, zero: &(Rational, Rational)) -> Vec<Gap> {
        let imaginary = zero.1.to_f64();
        let mut waiting = self.list.iter().rev().cloned().collect::<Vec<_>>();
        let mut result = Vec::with_capacity(waiting.len());
        while let Some(gap) = waiting.pop() {
            let along = Rational::from(&gap.middle - &zero.0).to_f64();
            if gap.width() <= along.hypot(imaginary) || result.len() + waiting.len() > 4000 {
                result.push(gap);
                continue;
            }
            let middle = (self.cell.position(&gap.middle), gap.middle);
            let [from, to] = gap.ends;
            waiting.push(self.gap([middle.clone(), to]));
            waiting.push(self.gap([from, middle]));
        }
        result
    }
}

/// The defect that a singular point of the matrix leaves between the nodes.
pub(super) struct DefectShape {
    /// Where to look for it: one place, or two for a pair of conjugate zeros.
    pub(super) places: Vec<Rational>,
    /// `parts[i][g]`: what the defect 1 of `dy/dx` at the place `i` alone adds to the
    /// integral of the defect over the part `g` of the way.
    parts: Vec<Vec<f64>>,
}

impl DefectShape {
    /// Integral of the modulus of the defect with the given values at the places.
    pub(super) fn integral(&self, values: &[Pair]) -> f64 {
        (0..self.parts[0].len())
            .map(|gap| {
                let mut sum = (0.0, 0.0);
                for (part, value) in self.parts.iter().zip(values) {
                    sum.0 += part[gap] * value.0;
                    sum.1 += part[gap] * value.1;
                }
                sum.0.hypot(sum.1)
            })
            .sum()
    }
}

/// See [`DefectShape`]. The defect of `dy/dt` vanishes at the nodes `t_j` and has a pole
/// at the zero and mostly one at its conjugate: it is close to `prod_j (t - t_j)`
/// times `a / (x - z) + b / (x - z*)`. The two terms can cancel at one place, so two
/// places are needed for `a` and `b`. With the angle `w` of `x - z` the value at the
/// first place alone belongs to `sin(w - w_2) / sin(w_1 - w_2)`.
pub(super) fn defect_shape(gaps: &Gaps<'_>, zero: &(Rational, Rational)) -> DefectShape {
    let gaps = gaps.towards(zero);
    let imaginary = zero.1.to_f64().abs();
    // Logarithm of the size, and the angle.
    let shape = gaps
        .iter()
        .map(|gap| {
            let along = Rational::from(&gap.middle - &zero.0).to_f64();
            let size = gap.size - along.hypot(imaginary).ln();
            (size, imaginary.atan2(along))
        })
        .collect::<Vec<_>>();
    let best = |score: &dyn Fn(usize) -> f64| {
        (0..gaps.len())
            .max_by(|&a, &b| score(a).total_cmp(&score(b)))
            .expect("a cell has a gap")
    };
    let turn = |a: usize, b: usize| (shape[a].1 - shape[b].1).sin();
    let first = best(&|gap| shape[gap].0);
    let second = best(&|gap| shape[gap].0 + turn(gap, first).abs().ln());
    let pair = imaginary > 0.0 && turn(first, second) != 0.0;
    let part = |at: usize, other: usize| {
        // A defect of `dy/dx` is `dt/dx` times as large as one of `dy/dt`.
        let slope = gaps[at].width() / gaps[at].step();
        (0..gaps.len())
            .map(|gap| {
                let angle = if pair {
                    turn(gap, other) / turn(at, other)
                } else {
                    1.0
                };
                let size = (shape[gap].0 - shape[at].0).exp() * angle;
                size * gaps[gap].sign * gaps[at].sign * gaps[gap].step() * slope
            })
            .collect::<Vec<_>>()
    };
    let (used, parts) = if pair {
        let parts = vec![part(first, second), part(second, first)];
        (vec![first, second], parts)
    } else {
        (vec![first], vec![part(first, first)])
    };
    DefectShape {
        places: used.iter().map(|&gap| gaps[gap].middle.clone()).collect(),
        parts,
    }
}

/// What a simple pole of the matrix with the residue 1 changes in the solution to first
/// order because the points do not see it. The polynomial has the right derivative at the
/// nodes `t_j` only, so this is the integral of `L(t) / (L(z) (t - z))` over the cell with
/// `L(t) = prod_j (t - t_j)`. For a zero much closer to the way than the nodes its imaginary
/// part is `pi`, from the way past the zero. The real part comes from the whole cell, and
/// both grow without a bound the closer the zero is to a node.
#[derive(Clone, Copy, Debug)]
pub(super) struct Influence {
    pub(super) whole: Pair,
    /// Sums over the gaps of the moduli of both parts.
    pub(super) moduli: Pair,
}

/// Points of the integral over one gap.
const GAUSS: usize = 12;

/// Points and weights of Gauss's rule on (-1, 1).
fn gauss() -> [Pair; GAUSS] {
    let n = GAUSS as f64;
    std::array::from_fn(|i| {
        let mut x = (std::f64::consts::PI * (i as f64 + 0.75) / (n + 0.5)).cos();
        let mut slope = 0.0;
        for _ in 0..100 {
            let (mut last, mut value) = (1.0, x);
            for k in 1..GAUSS {
                let k = k as f64;
                (last, value) = (value, ((2.0 * k + 1.0) * x * value - k * last) / (k + 1.0));
            }
            slope = n * (last - x * value) / (1.0 - x * x);
            let step = value / slope;
            x -= step;
            if step.abs() < 1e-15 {
                break;
            }
        }
        (x, 2.0 / ((1.0 - x * x) * slope * slope))
    })
}

impl Gaps<'_> {
    /// `next` is the point of the cell next to the zero.
    pub(super) fn influence(&self, zero: &(Rational, Rational), next: &Rational) -> Influence {
        let length =
            self.cell.variable(&self.cell.to, 128) - self.cell.variable(&self.cell.from, 128);
        let rate = (Float::with_val(64, self.cell.slope(next)) / length).to_f64();
        let imaginary = zero.1.to_f64() * rate;
        let at_next = self.cell.position(next);
        let beside = (Rational::from(next - &zero.0)).to_f64() * rate;
        // `t - z` of a node. Next to the zero positions in binary64 are not enough.
        let from_zero = |t: f64, x: &Rational| {
            let near = Rational::from(x - &zero.0).to_f64() * rate;
            let real = if near.abs() < 1e-5 {
                near
            } else {
                t - at_next + beside
            };
            (real, -imaginary)
        };
        // Logarithm and angle of `L(z)`.
        let mut at_zero = (0.0, 0.0);
        for (t, x) in self.zeros.iter().zip(&self.nodes) {
            let (re, im) = from_zero(*t, x);
            at_zero.0 += re.hypot(im).ln();
            at_zero.1 += (-im).atan2(-re);
        }
        let rule = gauss();
        let mut result = Influence {
            whole: (0.0, 0.0),
            moduli: (0.0, 0.0),
        };
        for gap in &self.list {
            let [low, high] = [&gap.ends[0], &gap.ends[1]].map(|(t, x)| from_zero(*t, x));
            let half = 0.5 * gap.step();
            let near = low.0 <= 0.0 && high.0 >= 0.0 || low.0.abs().min(high.0.abs()) < 4.0 * half;
            let mut part = (0.0, 0.0);
            if near {
                part.0 += (high.0.hypot(high.1) / low.0.hypot(low.1)).ln();
                part.1 += high.1.atan2(high.0) - low.1.atan2(low.0);
            }
            for (point, weight) in rule {
                let along = half * (1.0 + point);
                let t = gap.ends[0].0 + along;
                let size = self.zeros.iter().map(|node| (t - node).abs().ln());
                let above = self.zeros.iter().filter(|node| **node > t).count();
                let size = (size.sum::<f64>() - at_zero.0).exp();
                let size = if above % 2 == 0 { size } else { -size };
                // L(t) / L(z), minus 1 where the pole is taken by itself.
                let (mut re, im) = (size * at_zero.1.cos(), -size * at_zero.1.sin());
                if near {
                    re -= 1.0;
                }
                let (x, y) = (low.0 + along, low.1);
                let factor = weight * half / (x * x + y * y);
                part.0 += factor * (re * x + im * y);
                part.1 += factor * (im * x - re * y);
            }
            result.whole.0 += part.0;
            result.whole.1 += part.1;
            result.moduli.0 += part.0.abs();
            result.moduli.1 += part.1.abs();
        }
        result
    }
}

fn logarithm(z: Pair) -> Pair {
    (z.0.hypot(z.1).ln(), z.1.atan2(z.0))
}

impl Cell {
    /// `u(x)` with `bits` bits.
    fn variable(&self, x: &Rational, bits: u32) -> Float {
        let log = |value: Rational| Float::with_val(bits, value).ln();
        match &self.map {
            Map::Linear => Float::with_val(bits, x),
            Map::Left(a) => log(Rational::from(x - a)),
            Map::Right(b) => -log(Rational::from(b - x)),
            Map::Both(a, b) => log(Rational::from(x - a) / Rational::from(b - x)),
        }
    }

    /// `du/dx`, exactly.
    fn slope(&self, x: &Rational) -> Rational {
        let left = |a: &Rational| Rational::from(x - a).recip();
        let right = |b: &Rational| Rational::from(b - x).recip();
        match &self.map {
            Map::Linear => Rational::from(1),
            Map::Left(a) => left(a),
            Map::Right(b) => right(b),
            Map::Both(a, b) => left(a) + right(b),
        }
    }

    fn position(&self, x: &Rational) -> f64 {
        let u = |x| self.variable(x, 128);
        let start = u(&self.from);
        ((u(x) - &start) / (u(&self.to) - &start)).to_f64()
    }

    /// A point near the position `t`, as an exact fraction of the cell with a
    /// binary64 number.
    pub(super) fn point(&self, t: f64) -> Rational {
        let bits = 128;
        let u0 = self.variable(&self.from, bits);
        let u = (self.variable(&self.to, bits) - &u0) * t + &u0;
        let x = match &self.map {
            Map::Linear => u,
            Map::Left(a) => u.exp() + a,
            Map::Right(b) => Float::with_val(bits, b) - (-u).exp(),
            Map::Both(a, b) => {
                let e = u.exp();
                (Float::with_val(bits, b) * &e + a) / (e + 1u32)
            }
        };
        let width = Rational::from(&self.to - &self.from);
        let fraction = ((x - &self.from) / &width).to_f64();
        let fraction = Rational::from_f64(fraction.clamp(0.0, 1.0)).expect("a finite fraction");
        width * fraction + &self.from
    }

    /// Digits gained by one more point, from the images of the singular points
    /// `zeros` (in `x`) and of infinity: a function that is regular inside the
    /// ellipse with foci at the ends of the cell and semiaxes of sum `rho`
    /// loses a factor `rho` of its error with every point.
    pub(super) fn digits_per_point(&self, zeros: &[Pair]) -> f64 {
        let number = |x: &Rational| x.to_f64();
        let wall = |map: &Map| match map {
            Map::Linear => (f64::NAN, f64::NAN),
            Map::Left(a) => (number(a), f64::NAN),
            Map::Right(b) => (f64::NAN, number(b)),
            Map::Both(a, b) => (number(a), number(b)),
        };
        let (a, b) = wall(&self.map);
        let u = |z: Pair| -> Pair {
            match self.map {
                Map::Linear => z,
                Map::Left(_) => logarithm((z.0 - a, z.1)),
                Map::Right(_) => {
                    let l = logarithm((b - z.0, -z.1));
                    (-l.0, -l.1)
                }
                Map::Both(..) => {
                    let (p, q) = (logarithm((z.0 - a, z.1)), logarithm((b - z.0, -z.1)));
                    // The argument of the quotient back on (-pi, pi].
                    let angle = p.1 - q.1;
                    let turn = std::f64::consts::TAU * (angle / std::f64::consts::TAU).round();
                    (p.0 - q.0, angle - turn)
                }
            }
        };
        let start = u((number(&self.from), 0.0)).0;
        let length = u((number(&self.to), 0.0)).0 - start;
        let mut rho = f64::INFINITY;
        let mut see = |image: Pair| {
            let w = (
                2.0 * (image.0 - start) / length - 1.0,
                2.0 * image.1 / length,
            );
            // Sum of the semiaxes of the ellipse through w: s + sqrt(s^2 - 1)
            // with 2 s = |w - 1| + |w + 1|.
            let s = 0.5 * ((w.0 - 1.0).hypot(w.1) + (w.0 + 1.0).hypot(w.1));
            rho = rho.min(s + (s * s - 1.0).max(0.0).sqrt());
        };
        for &zero in zeros {
            let image = u(zero);
            if image.0.is_finite() {
                see(image);
            }
        }
        if let Map::Both(..) = self.map {
            // x = infinity
            see((0.0, std::f64::consts::PI));
        }
        rho.log10()
    }
}

/// Nested points: each maximises the product of its distances to those before
/// it. The start of the cell comes first and is not listed.
#[derive(Clone, Debug)]
pub(super) struct Points {
    candidates: Vec<f64>,
    logarithms: Vec<f64>,
}

impl Points {
    /// From a fine set of positions on `[0, 1]`.
    pub(super) fn free() -> Self {
        const INTERVALS: usize = 4000;
        Self::among(
            (0..=INTERVALS)
                .map(|i| {
                    let angle = std::f64::consts::PI * i as f64 / INTERVALS as f64;
                    0.5 * (1.0 - angle.cos())
                })
                .collect(),
        )
    }

    /// From given positions.
    pub(super) fn among(candidates: Vec<f64>) -> Self {
        let logarithms = candidates.iter().map(|t| t.abs().ln()).collect();
        Self {
            candidates,
            logarithms,
        }
    }
}

impl Iterator for Points {
    /// Index of the candidate and its position.
    type Item = (usize, f64);

    fn next(&mut self) -> Option<(usize, f64)> {
        let mut best = None;
        for (index, &value) in self.logarithms.iter().enumerate() {
            if value > best.map_or(f64::NEG_INFINITY, |(_, largest)| largest) {
                best = Some((index, value));
            }
        }
        let (index, _) = best?;
        let position = self.candidates[index];
        for (value, t) in self.logarithms.iter_mut().zip(&self.candidates) {
            *value += (t - position).abs().ln();
        }
        self.logarithms[index] = f64::NEG_INFINITY;
        Some((index, position))
    }
}

/// The order of given points of a cell.
pub(super) fn nested_order(cell: &Cell, points: &[Rational]) -> Vec<Rational> {
    let positions = points.iter().map(|x| cell.position(x)).collect();
    Points::among(positions)
        .map(|(index, _)| points[index].clone())
        .collect()
}

/// The first `count` free points of a cell. The first is its end.
pub(super) fn free_points(cell: &Cell, count: usize) -> Vec<Rational> {
    let mut points: Vec<Rational> = Vec::with_capacity(count);
    for (_, t) in Points::free() {
        if points.len() == count {
            break;
        }
        let x = if points.is_empty() {
            cell.to.clone()
        } else {
            cell.point(t)
        };
        // Two positions can have the same image in a very uneven cell.
        if x > cell.from && x <= cell.to && !points.contains(&x) {
            points.push(x);
        }
    }
    points
}

/// The polynomials through the nodes of one cell, node 0 being its start.
pub(super) struct Grid {
    bits: u32,
    /// Positions of the nodes.
    t: Vec<Float>,
    /// `1 / prod_(k != j) 4 (t_j - t_k)`.
    weights: Vec<Float>,
    /// `u(to) - u(from)` and `u(from)`.
    length: Float,
    start: Float,
    /// Row `i` holds `dl_j/dx` at node `i` for every `j`; row 0 is not used.
    pub(super) derivative: Words,
    /// Rows that give the last three Chebyshev coefficients of a polynomial
    /// from its values, the highest first.
    pub(super) coefficients: Words,
}

impl Grid {
    /// `nodes` starts with the start of the cell. `words` is the size of the
    /// stored matrices.
    pub(super) fn new(cell: &Cell, nodes: &[Rational], words: usize) -> Self {
        // Differences of close positions lose bits that the matrices must keep.
        let bits = 64 * words as u32 + 128;
        let n = nodes.len();
        let start = cell.variable(&nodes[0], bits);
        let length = cell.variable(&cell.to, bits) - &start;
        let t = nodes
            .iter()
            .map(|x| (cell.variable(x, bits) - &start) / &length)
            .collect::<Vec<_>>();
        let mut inverse = vec![Float::new(bits); n];
        for j in 0..n {
            let mut product = Float::with_val(bits, 1);
            for k in (0..n).filter(|&k| k != j) {
                product *= (&t[j] - &t[k]).complete(bits) << 2;
            }
            inverse[j] = product;
        }
        let weights = inverse
            .iter()
            .map(|p| p.recip_ref().complete(bits))
            .collect::<Vec<_>>();
        let mut derivative = Words::new(words, n * n);
        for i in 1..n {
            // dt/dx
            let slope = Float::with_val(bits, cell.slope(&nodes[i])) / &length;
            let scale = (&slope * &inverse[i]).complete(bits);
            let mut diagonal = Float::new(bits);
            for j in (0..n).filter(|&j| j != i) {
                let mut entry = (&weights[j] * &scale).complete(bits);
                entry /= (&t[i] - &t[j]).complete(bits);
                diagonal -= &entry;
                derivative.set(i * n + j, &entry);
            }
            derivative.set(i * n + i, &diagonal);
        }
        // Of l_j = 2^d w_j prod_(k != j) (z - z_k), z = 2 t - 1, d = n - 1: its
        // coefficients of z^d, z^(d-1) and z^(d-2), as Chebyshev coefficients.
        let z = t
            .iter()
            .map(|t| (t << 1u32).complete(bits) - 1u32)
            .collect::<Vec<_>>();
        let sum = z.iter().fold(Float::new(bits), |sum, z| sum + z);
        let squares = z.iter().fold(Float::new(bits), |sum, z| {
            sum + Float::with_val(bits, z.square_ref())
        });
        let mut coefficients = Words::new(words, 3 * n);
        for j in 0..n {
            let others = (&sum - &z[j]).complete(bits);
            let pairs =
                others.square_ref().complete(bits) - (&squares - z[j].square_ref().complete(bits));
            let rows = [
                (&weights[j] << 1u32).complete(bits),
                -(&weights[j] * &others).complete(bits) << 2,
                (pairs * 4u32 + 2 * (n as u32 - 1)) * &weights[j],
            ];
            for (row, value) in rows.iter().enumerate().take(n) {
                coefficients.set(row * n + j, value);
            }
        }
        Self {
            bits,
            t,
            weights,
            length,
            start,
            derivative,
            coefficients,
        }
    }

    pub(super) fn len(&self) -> usize {
        self.t.len()
    }

    /// Positions of the nodes, from 0 to 1.
    pub(super) fn places(&self) -> Vec<f64> {
        self.t.iter().map(Float::to_f64).collect()
    }

    /// `l_j(x)` and `dl_j/dx` for a point of the cell that is no node.
    pub(super) fn between(&self, cell: &Cell, x: &Rational) -> (Vec<Float>, Vec<Float>) {
        let bits = self.bits;
        let t = (cell.variable(x, bits) - &self.start) / &self.length;
        let slope = Float::with_val(bits, cell.slope(x)) / &self.length;
        let mut product = Float::with_val(bits, 1);
        let mut sum = Float::new(bits);
        let inverse = self
            .t
            .iter()
            .enumerate()
            .map(|(j, node)| {
                let difference = (&t - node).complete(bits);
                // One factor 4 less than there are nodes, as in the weights.
                product *= if j == 0 {
                    difference.clone()
                } else {
                    (&difference << 2u32).complete(bits)
                };
                let inverse = difference.recip();
                sum += &inverse;
                inverse
            })
            .collect::<Vec<_>>();
        inverse
            .iter()
            .zip(&self.weights)
            .map(|(inverse, weight)| {
                let value = (weight * inverse).complete(bits) * &product;
                let derivative = (&sum - inverse).complete(bits) * &value * &slope;
                (value, derivative)
            })
            .unzip()
    }

    /// How much larger the defect can be between the nodes than at the points
    /// `checks`: the largest value of `prod_j |t - t_j|` in the middle of two
    /// neighbouring nodes over the largest at a check. The defect of a smooth
    /// matrix has these zeros. About 1 for the points of a plan, but much more
    /// where stored points leave a gap.
    pub(super) fn gaps(&self, cell: &Cell, checks: &[Rational]) -> f64 {
        let mut nodes = self.t.iter().map(Float::to_f64).collect::<Vec<_>>();
        nodes.sort_unstable_by(f64::total_cmp);
        let product = |t: f64| nodes.iter().map(|node| (t - node).abs().ln()).sum::<f64>();
        let largest = |values: &mut dyn Iterator<Item = f64>| {
            values.map(product).fold(f64::NEG_INFINITY, f64::max)
        };
        let between = largest(&mut nodes.windows(2).map(|pair| 0.5 * (pair[0] + pair[1])));
        let checks = largest(
            &mut checks
                .iter()
                .map(|x| ((cell.variable(x, self.bits) - &self.start) / &self.length).to_f64()),
        );
        (between - checks).exp().max(1.0)
    }

    /// Values at the nodes that stand for a step from 0 to 1 at the point `x` of the cell
    /// under an integral. The polynomial through the values 0 and 1 of the step itself can
    /// have quite another integral. This one is orthogonal to the difference from the step
    /// up to half of the degree, so that the other half is left for the matrix.
    pub(super) fn step(&self, cell: &Cell, x: &Rational) -> Vec<f64> {
        let place = (cell.variable(x, self.bits) - &self.start) / &self.length;
        let place = 2.0 * place.to_f64() - 1.0;
        let degree = self.len().saturating_sub(2) / 2;
        // Legendre polynomials P_0 to P_(degree + 1).
        let legendre = |z: f64| {
            let mut values = vec![1.0, z];
            for k in 1..=degree {
                let k_real = k as f64;
                let next = (2.0 * k_real + 1.0) * z * values[k] - k_real * values[k - 1];
                values.push(next / (k_real + 1.0));
            }
            values
        };
        let at_place = legendre(place);
        let nodes = self.t.iter().map(|t| {
            let at_node = legendre(2.0 * t.to_f64() - 1.0);
            let terms = (1..=degree).map(|k| at_node[k] * (at_place[k - 1] - at_place[k + 1]));
            0.5 * (1.0 - place + terms.sum::<f64>())
        });
        nodes.collect()
    }

    /// `dx/dt` at a point of the cell.
    pub(super) fn slope(&self, cell: &Cell, x: &Rational) -> f64 {
        (Float::with_val(64, &self.length) / Float::with_val(64, cell.slope(x))).to_f64()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cell(map: Map) -> Cell {
        Cell {
            from: Rational::new(),
            to: Rational::from(1),
            map,
        }
    }

    fn maps() -> [Map; 4] {
        let (a, b) = (Rational::from((-1, 3)), Rational::from((7, 5)));
        [
            Map::Linear,
            Map::Left(a.clone()),
            Map::Right(b.clone()),
            Map::Both(a, b),
        ]
    }

    #[test]
    fn derivatives_and_coefficients_of_polynomials_in_the_variable_are_exact() {
        for map in maps() {
            let cell = cell(map);
            let mut nodes = vec![cell.from.clone()];
            nodes.extend(free_points(&cell, 11));
            let grid = Grid::new(&cell, &nodes, 3);
            let n = nodes.len();
            let close = |a: &Float, b: &Float| {
                Float::with_val(64, a - b).abs() < Float::with_val(64, 1) >> 150
            };
            // T_11(2 t - 1) and 3 T_10 - 5 T_9.
            let chebyshev = |degree: usize, t: &Float| {
                let z = Float::with_val(400, t * 2u32) - 1u32;
                let (mut a, mut b) = (Float::with_val(400, 1), z.clone());
                for _ in 0..degree {
                    let c = Float::with_val(400, &b * &z) * 2u32 - &a;
                    a = std::mem::replace(&mut b, c);
                }
                a
            };
            let f = |t: &Float| chebyshev(11, t) + chebyshev(10, t) * 3u32 - chebyshev(9, t) * 5u32;
            let values = grid.t.iter().map(f).collect::<Vec<_>>();
            for (row, expected) in [1, 3, -5].into_iter().enumerate() {
                let mut sum = Float::new(400);
                for j in 0..n {
                    sum += grid.coefficients.float(row * n + j) * &values[j];
                }
                assert!(close(&sum, &Float::with_val(400, expected)), "{row} {sum}");
            }
            // At a node and between nodes against a difference quotient.
            let x = Rational::from((2, 7));
            let step = Rational::from(1) / Rational::from(rug::Integer::from(1) << 100);
            let position = |x: &Rational| (cell.variable(x, 400) - &grid.start) / &grid.length;
            let quotient = |x: &Rational| {
                let up = f(&position(&Rational::from(x + &step)));
                let down = f(&position(&Rational::from(x - &step)));
                (up - down) / Float::with_val(400, &step * Rational::from(2))
            };
            let (value, derivative) = grid.between(&cell, &x);
            let apply = |row: &[Float]| {
                row.iter()
                    .zip(&values)
                    .fold(Float::new(400), |sum, (l, y)| {
                        sum + Float::with_val(400, l * y)
                    })
            };
            assert!(close(&apply(&value), &f(&position(&x))));
            assert!(close(&apply(&derivative), &quotient(&x)));
            let row = (0..n)
                .map(|j| grid.derivative.float(4 * n + j))
                .collect::<Vec<_>>();
            assert!(close(&apply(&row), &quotient(&nodes[4])));
        }
    }

    #[test]
    fn a_step_has_the_integral_of_the_step_times_a_smooth_function() {
        for map in maps() {
            let cell = cell(map);
            // Points that leave the polynomial through 0 and 1 far from the step.
            for count in [2, 7, 22] {
                let mut nodes = vec![cell.from.clone()];
                nodes.extend(free_points(&cell, count));
                let grid = Grid::new(&cell, &nodes, 4);
                for place in [0.0, 0.03, 0.4, 0.694, 1.0] {
                    let place = cell.point(place);
                    let t = cell.position(&place);
                    // Integrals over `t` of the polynomial through given values, from a
                    // rule with many more points.
                    let steps = grid.step(&cell, &place);
                    let integral = |power: i32| {
                        let count = 400;
                        let sum = (0..count).map(|i| {
                            let at = (f64::from(i) + 0.5) / f64::from(count);
                            let (weights, _) = grid.between(&cell, &cell.point(at));
                            let value = weights.iter().zip(&steps).map(|(w, s)| w.to_f64() * s);
                            value.sum::<f64>() * at.powi(power)
                        });
                        sum.sum::<f64>() / f64::from(count)
                    };
                    for power in 0..=(count as i32 - 1) / 2 {
                        let next = f64::from(power + 1);
                        let exact = (1.0 - t.powi(power + 1)) / next;
                        let found = integral(power);
                        assert!(
                            (found - exact).abs() < 2e-3,
                            "{count} points, step at {t}, power {power}: {found} for {exact}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn the_points_are_nested_and_start_with_the_end_of_the_cell() {
        for map in maps() {
            let cell = cell(map);
            let few = free_points(&cell, 9);
            let many = free_points(&cell, 60);
            assert_eq!(few[..], many[..9]);
            assert_eq!(few[0], cell.to);
            assert_eq!(nested_order(&cell, &many)[..], many[..]);
        }
    }

    #[test]
    fn the_rate_follows_the_nearest_singular_point() {
        // One wall at distance 1/2 of a segment of length 1, linear variable:
        // rho = 2 + sqrt(3).
        let rate = cell(Map::Linear).digits_per_point(&[(-0.5, 0.0)]);
        assert!((rate - (2.0 + 3_f64.sqrt()).log10()).abs() < 1e-12);
        // Two walls, both moved: the rule asinh(2 pi / L).
        let (a, b) = (Rational::from((-1, 2)), Rational::from((13, 5)));
        let rate = cell(Map::Both(a, b)).digits_per_point(&[(-0.5, 0.0), (2.6, 0.0)]);
        let length = (1.5_f64 * 2.6 / (0.5 * 1.6)).ln();
        let rule = (std::f64::consts::TAU / length).asinh() / 10_f64.ln();
        assert!((rate - rule).abs() < 0.02, "{rate} {rule}");
    }
}
