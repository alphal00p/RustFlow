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

/// The gap between two neighbouring nodes.
pub(super) struct Gap {
    middle: Rational,
    /// Logarithm of the product of the distances of the middle from all nodes at
    /// which the equations hold, in the variable `t`.
    size: f64,
    /// Widths in `t` and in `x`.
    step: f64,
    width: f64,
}

/// Where to look for the defect that a singular point `zero` of the matrix leaves
/// between the nodes, and twice the integral of its modulus over the cell for the
/// value 1 there. The defect of `dy/dt` vanishes at the nodes `t_j` and has a pole
/// at the zero: it is close to a constant times `prod_j (t - t_j) / (x - zero)`;
/// the factor 2 is for what is not constant.
pub(super) fn largest_defect(gaps: &[Gap], zero: Pair) -> (Rational, f64) {
    let sizes = gaps
        .iter()
        .map(|gap| gap.size - (gap.middle.to_f64() - zero.0).hypot(zero.1).ln())
        .collect::<Vec<_>>();
    let (at, largest) = (sizes.iter().enumerate())
        .max_by(|a, b| a.1.total_cmp(b.1))
        .expect("a cell has a gap");
    let gap = &gaps[at];
    let sum = (gaps.iter().zip(&sizes))
        .map(|(gap, size)| (size - largest).exp() * gap.step)
        .sum::<f64>();
    // A defect of `dy/dx` is `dt/dx` times as large.
    (gap.middle.clone(), 2.0 * sum * gap.width / gap.step)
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

    /// The gaps between the sorted `nodes`, the first of which is the start.
    pub(super) fn gaps(&self, nodes: &[Rational]) -> Vec<Gap> {
        let position = |x: &Rational| (self.position(x), x.clone());
        let mut sorted = nodes.iter().map(position).collect::<Vec<_>>();
        let zeros = sorted[1..].iter().map(|node| node.0).collect::<Vec<_>>();
        sorted.sort_unstable_by(|a, b| a.1.cmp(&b.1));
        let gap = |pair: &[(f64, Rational)]| {
            let middle = Rational::from(&pair[0].1 + &pair[1].1) / 2u32;
            let t = self.position(&middle);
            Gap {
                size: zeros.iter().map(|zero| (t - zero).abs().ln()).sum(),
                step: pair[1].0 - pair[0].0,
                width: Rational::from(&pair[1].1 - &pair[0].1).to_f64(),
                middle,
            }
        };
        sorted.windows(2).map(gap).collect()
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
