//! Narrow-window Laurent fits sized from the requested digits.
//!
//! A fit of the powers `epsilon^s..epsilon^last` through `n` exact nodes
//! `epsilon_i = r t_i` interpolates `g = epsilon^-s f` by a polynomial of
//! degree `n - 1` in `t`. A power `epsilon^p` outside the window contributes
//! `alias(m, p - s) r^(p - k)` to the reported `c_k`, `k = s + m`, where
//! `alias(m, q)` is the `t^m` coefficient of the interpolant of `t^q`. Every
//! quantity below follows from these exact rational aliases of the unit
//! nodes; only the radius enters as a power.
//!
//! * Truncation: powers above the window are modelled as
//!   `|c_p| <= |c_k| R^(k-p)` with an assumed nearest regulator singularity
//!   `R = 1/10`. The radius is the largest nice `1/({1,2,5} 10^D)` whose
//!   modelled truncation stays `10^-(d+4)` relative.
//! * Noise: a relative sample error `delta` moves `c_k` by at most
//!   `delta * N`, `N = max_k sum_(p in window) r^(p-k) sum_i |W_mi| |t_i|^(p-s)`
//!   for window coefficients of unit size. A grid works at
//!   `d + max(4 + loss + ceil(log10 N), guard)` digits, where `loss` is the
//!   interpolation margin allowed for transport and endpoint losses.
//! * Leakage: an omitted pole `c_k`, `k < s`, moves `c_j` by `G(k -> j) c_k`.
//!   Two grids on radii `r` and `8r/45` differ by
//!   `|G_A - G_B| = |alias| r_B^(k-j) (1 - (r_B/r_A)^(j-k))`, so a two-grid
//!   comparison at tolerance `tol_j` cannot miss a single omitted
//!   coefficient larger than `tol_j / |G_A - G_B|`.
//!
//! None of these estimates certifies a fit: two independent grids and a
//! union fit over every power from the proven pole bound do.
use super::{separated, symmetric_epsilon_samples, validate_interpolation_margin};
use crate::{Error, Precision, Result};
use std::collections::HashSet;
use symbolica::prelude::*;

/// Assumed nearest regulator singularity `R` as `log10(1/R)`. Measured
/// four-loop and three-loop systems have `R` between 0.11 and 0.17; the
/// five-loop D2947 has 0.1003, the `1/10` that Gamma functions of `5d/2`
/// put there. Six loops share `1/10`, seven and eight loops have `1/14`. A
/// closer singularity only costs a rejected pair: the acceptance compares
/// two radii and a union fit (`docs/epsilon-reconstruction.md`).
pub(crate) const SINGULARITY_DIGITS: f64 = 1.0;
/// Truncation digits demanded beyond the requested accuracy.
pub(crate) const TRUNCATION_MARGIN: f64 = 4.0;
/// Noise digits demanded beyond the requested accuracy.
pub(crate) const NOISE_MARGIN: u32 = 4;
/// Node count of a narrow grid: at least eight, two more than twice the
/// window width, and enough for the union fit (see [`UNION_SPARE_NODES`]).
pub(crate) const MIN_NODES: usize = 8;
/// Nodes the union fit of both grids keeps beyond the powers it fits from
/// the proven bound. With too few its own truncation separates it from the
/// second grid: for a regulator singularity at 1/6, seven spare nodes leave
/// `10^-11` of the tolerance and five `10^-6`, while three exceed it a
/// thousandfold and reject every pair.
const UNION_SPARE_NODES: usize = 6;
/// Powers above the window included in the truncation model.
const TRUNCATION_TERMS: usize = 12;
/// Radius ratio of the second grid. Its nodes `2 r m / 45` never meet the
/// nodes `r m / 4` of an eight-node first grid.
const SECOND_RADIUS: (i64, i64) = (8, 45);

/// `log10 |x|` of an exact rational of any size; `-inf` at zero.
pub(crate) fn log10_rational(x: &Rational) -> f64 {
    if x.is_zero() {
        return f64::NEG_INFINITY;
    }
    log10_integer(&x.numerator()) - log10_integer(&x.denominator())
}

fn log10_integer(x: &Integer) -> f64 {
    let x = x.abs();
    let bits = x.significant_bits();
    // Keep the f64 conversion in range for arbitrarily large integers.
    let shift = bits.saturating_sub(960);
    let scaled = if shift == 0 {
        x
    } else {
        &x / &Integer::from(2).pow(shift)
    };
    Rational::from(scaled).to_f64().log10() + shift as f64 * std::f64::consts::LOG10_2
}

/// `log10(sum 10^terms)` without overflow.
fn log10_sum(terms: impl IntoIterator<Item = f64>) -> f64 {
    let terms = terms.into_iter().collect::<Vec<_>>();
    let largest = terms.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if !largest.is_finite() {
        return largest;
    }
    largest
        + terms
            .iter()
            .map(|term| 10f64.powf(term - largest))
            .sum::<f64>()
            .log10()
}

/// Exact monomial coefficients of the polynomial interpolating `values` at
/// distinct `nodes`, by Newton divided differences.
pub(crate) fn interpolant(nodes: &[Rational], values: &[Rational]) -> Vec<Rational> {
    let n = nodes.len();
    let mut differences = values.to_vec();
    for level in 1..n {
        for i in (level..n).rev() {
            differences[i] =
                (&differences[i] - &differences[i - 1]) / (&nodes[i] - &nodes[i - level]);
        }
    }
    let mut coefficients = vec![Rational::zero(); n];
    if n == 0 {
        return coefficients;
    }
    coefficients[0] = differences[n - 1].clone();
    for (degree, i) in (0..n - 1).rev().enumerate() {
        let degree = degree + 1;
        // coefficients <- coefficients * (t - nodes[i]) + differences[i]
        for j in (0..=degree).rev() {
            let shifted = if j > 0 {
                coefficients[j - 1].clone()
            } else {
                Rational::zero()
            };
            let kept = if j < degree {
                &coefficients[j] * &nodes[i]
            } else {
                Rational::zero()
            };
            coefficients[j] = shifted - kept;
        }
        coefficients[0] = &coefficients[0] + &differences[i];
    }
    coefficients
}

/// Balanced unit nodes `+-m/(n/2)` and their exact interpolation weights:
/// `weights[m][i]` is the `t^m` coefficient of the Lagrange polynomial of
/// node `i`.
#[derive(Clone, Debug)]
pub(crate) struct UnitNodes {
    pub(crate) nodes: Vec<Rational>,
    weights: Vec<Vec<Rational>>,
}

impl UnitNodes {
    pub(crate) fn new(nodes: Vec<Rational>) -> Self {
        let n = nodes.len();
        let mut weights = vec![vec![Rational::zero(); n]; n];
        for i in 0..n {
            let unit = (0..n)
                .map(|j| {
                    if i == j {
                        Rational::one()
                    } else {
                        Rational::zero()
                    }
                })
                .collect::<Vec<_>>();
            for (m, coefficient) in interpolant(&nodes, &unit).into_iter().enumerate() {
                weights[m][i] = coefficient;
            }
        }
        Self { nodes, weights }
    }

    fn power(t: &Rational, q: i64) -> Rational {
        if q >= 0 {
            t.pow(q as u64)
        } else {
            t.inv().pow(q.unsigned_abs())
        }
    }

    /// The `t^m` coefficient of the interpolant of `t^q`.
    pub(crate) fn alias(&self, m: usize, q: i64) -> Rational {
        self.weights[m]
            .iter()
            .zip(&self.nodes)
            .fold(Rational::zero(), |sum, (w, t)| sum + w * &Self::power(t, q))
    }

    /// `log10 sum_i |W_mi| |t_i|^q`.
    fn noise_row(&self, m: usize, q: i64) -> f64 {
        log10_rational(
            &self.weights[m]
                .iter()
                .zip(&self.nodes)
                .fold(Rational::zero(), |sum, (w, t)| {
                    sum + w.abs() * Self::power(&t.abs(), q)
                }),
        )
    }
}

/// Request served by a narrow pair.
#[derive(Clone, Debug)]
pub struct NarrowSpec {
    /// Digits the pair is sized for: the digits its comparisons run at.
    pub digits: u32,
    pub guard_digits: u32,
    /// Digits allowed for transport and endpoint losses of the samples
    /// (the interpolation margin, at least 32).
    pub loss_digits: u32,
    /// Proven pole bound: the union fit of both grids takes every power
    /// from it.
    pub bound: i32,
    /// Lowest power fitted, at or above the bound.
    pub window_start: i32,
    pub last: i32,
    /// Decades by which a retried pair shrinks its radius.
    pub shrink_decades: u32,
    /// Digits by which a retried pair raises both grids.
    pub raise_digits: u32,
}

/// One grid of a narrow pair.
#[derive(Clone, Debug)]
pub struct NarrowGrid {
    pub samples: Vec<Rational>,
    pub radius: Rational,
    pub working_digits: u32,
    /// `log10` of the modelled coefficient noise per unit relative sample
    /// error, for unit window coefficients.
    pub noise_digits: f64,
    /// `log10` of the modelled relative truncation error.
    pub truncation_digits: f64,
}

/// Two independent grids for the window `window.0..=window.1`: the second
/// has disjoint nodes on a radius `8/45` as large and more digits.
#[derive(Clone, Debug)]
pub struct NarrowPair {
    pub window: (i32, i32),
    pub grids: [NarrowGrid; 2],
    unit: UnitNodes,
}

impl NarrowPair {
    pub fn new(spec: &NarrowSpec, earlier: &HashSet<Rational>) -> Result<Self> {
        validate_interpolation_margin(spec.loss_digits)?;
        if spec.digits == 0 || spec.last < spec.window_start || spec.window_start < spec.bound {
            return Err(Error::InvalidInput("narrow epsilon fit parameters".into()));
        }
        let width = (i64::from(spec.last) - i64::from(spec.window_start) + 1) as usize;
        let powers = (i64::from(spec.last) - i64::from(spec.bound) + 1) as usize;
        let count = MIN_NODES
            .max(2 * width + 2)
            .max(powers.saturating_add(UNION_SPARE_NODES).div_ceil(2));
        // Balanced nodes come in pairs.
        let count = count.saturating_add(count % 2);
        if count > 10000 {
            return Err(Error::Limit(
                "epsilon reconstruction exceeds 10000 samples".into(),
            ));
        }
        let unit = UnitNodes::new(symmetric_epsilon_samples(count, &Rational::one())?);
        // log10 |alias(m, n + s)| of the powers above the window.
        let aliases = (0..width)
            .map(|m| {
                (0..TRUNCATION_TERMS)
                    .map(|s| log10_rational(&unit.alias(m, (count + s) as i64)))
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let truncation = |log_radius: f64| {
            aliases
                .iter()
                .enumerate()
                .map(|(m, row)| {
                    log10_sum(row.iter().enumerate().map(|(s, alias)| {
                        alias + (count + s - m) as f64 * (log_radius + SINGULARITY_DIGITS)
                    }))
                })
                .fold(f64::NEG_INFINITY, f64::max)
        };
        let target = -(f64::from(spec.digits) + TRUNCATION_MARGIN);
        // Keep the radius within half the assumed singularity.
        let mut high = -(SINGULARITY_DIGITS + std::f64::consts::LOG10_2);
        let mut low = high - 1.0;
        while truncation(low) > target {
            low = high - 2.0 * (high - low);
            if low < -1e7 {
                return Err(Error::Limit("narrow epsilon radius underflow".into()));
            }
        }
        if truncation(high) <= target {
            low = high;
        } else {
            for _ in 0..64 {
                let middle = 0.5 * (low + high);
                if truncation(middle) <= target {
                    low = middle;
                } else {
                    high = middle;
                }
            }
        }
        // The largest nice radius 1/(s 10^D) not above 10^low.
        let decades = -low;
        let mut whole = decades.floor();
        let fraction = decades - whole;
        let step = [1_i64, 2, 5, 10]
            .into_iter()
            .find(|step| (*step as f64).log10() >= fraction - 1e-12)
            .expect("10 covers every fraction");
        let step = if step == 10 {
            whole += 1.0;
            1
        } else {
            step
        };
        let whole = whole as u64 + u64::from(spec.shrink_decades);
        let mut radius =
            Rational::one() / (Rational::from(step) * Rational::from(Integer::from(10).pow(whole)));
        let mut seen = earlier.iter().collect::<HashSet<_>>();
        let first = separated(count as u64, &mut radius, &seen)?;
        seen.extend(first.iter());
        let mut second_radius = &radius * &Rational::from(SECOND_RADIUS);
        let second = separated(count as u64, &mut second_radius, &seen)?;
        let grid = |samples: Vec<Rational>, radius: Rational, extra: u32| {
            let log_radius = log10_rational(&radius);
            let noise_digits = (0..width)
                .map(|m| {
                    let k = i64::from(spec.window_start) + m as i64;
                    log10_sum((spec.window_start..=spec.last).map(|p| {
                        let shift = i64::from(p) - i64::from(spec.window_start);
                        unit.noise_row(m, shift) + (i64::from(p) - k) as f64 * log_radius
                    }))
                })
                .fold(f64::NEG_INFINITY, f64::max);
            let needed = NOISE_MARGIN as f64 + f64::from(spec.loss_digits) + noise_digits.max(0.0);
            let guard = (needed.ceil() as u64 + u64::from(extra)).max(u64::from(spec.guard_digits));
            let working_digits = u64::from(spec.digits) + guard + u64::from(spec.raise_digits);
            let working_digits = u32::try_from(working_digits)
                .map_err(|_| Error::Limit("epsilon fit precision overflow".into()))?;
            Precision::decimal(working_digits)?;
            Ok::<_, Error>(NarrowGrid {
                samples,
                truncation_digits: truncation(log_radius),
                radius,
                working_digits,
                noise_digits,
            })
        };
        let first = grid(first, radius, 0)?;
        let mut second = grid(second, second_radius, 1)?;
        second.working_digits = second.working_digits.max(first.working_digits + 1);
        Ok(Self {
            window: (spec.window_start, spec.last),
            grids: [first, second],
            unit,
        })
    }

    /// `log10 |G(k -> j)|` of grid `grid`: the change of the reported `c_j`
    /// per unit coefficient `c_k` of a power outside the window.
    pub fn leak_digits(&self, grid: usize, k: i32, j: i32) -> f64 {
        let (start, _) = self.window;
        let m = (j - start) as usize;
        let q = i64::from(k) - i64::from(start);
        log10_rational(&self.unit.alias(m, q))
            + f64::from(k - j) * log10_rational(&self.grids[grid].radius)
    }

    /// The exact signed gain `G(k -> j)` of grid `grid`.
    pub fn leak_gain(&self, grid: usize, k: i32, j: i32) -> Rational {
        let (start, _) = self.window;
        let m = (j - start) as usize;
        let q = i64::from(k) - i64::from(start);
        self.unit.alias(m, q) * UnitNodes::power(&self.grids[grid].radius, i64::from(k - j))
    }

    /// `log10 |G_A(k -> j) - G_B(k -> j)|`: what the two-grid comparison of
    /// `c_j` sees of a unit omitted coefficient `c_k`.
    pub fn leak_difference_digits(&self, k: i32, j: i32) -> f64 {
        let a = self.leak_digits(0, k, j);
        let b = self.leak_digits(1, k, j);
        if !a.is_finite() || !b.is_finite() {
            return a.max(b);
        }
        // The aliases are equal; the radii differ.
        let (large, small) = if a > b { (a, b) } else { (b, a) };
        large + (1.0 - 10f64.powf(small - large)).log10()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn spec(digits: u32, window_start: i32) -> NarrowSpec {
        NarrowSpec {
            digits,
            guard_digits: 40,
            loss_digits: 32,
            bound: -8,
            window_start,
            last: 0,
            shrink_decades: 0,
            raise_digits: 0,
        }
    }

    #[test]
    fn interpolant_reproduces_polynomials_and_aliases_powers() {
        let nodes = symmetric_epsilon_samples(8, &Rational::one()).unwrap();
        let values = nodes
            .iter()
            .map(|t| t.pow(3) * Rational::from(2) - t + Rational::from((1, 3)))
            .collect::<Vec<_>>();
        let coefficients = interpolant(&nodes, &values);
        assert_eq!(coefficients[0], Rational::from((1, 3)));
        assert_eq!(coefficients[1], Rational::from(-1));
        assert_eq!(coefficients[3], Rational::from(2));
        assert!(
            coefficients
                .iter()
                .enumerate()
                .all(|(m, c)| [0, 1, 3].contains(&m) || c.is_zero())
        );
        let unit = UnitNodes::new(nodes.clone());
        // Within the degree an alias is exact; t^8 on 8 balanced nodes
        // aliases onto even powers only.
        assert_eq!(unit.alias(5, 5), Rational::one());
        assert!(unit.alias(4, 5).is_zero());
        assert!((0..8).step_by(2).any(|m| !unit.alias(m, 8).is_zero()));
        assert!((1..8).step_by(2).all(|m| unit.alias(m, 8).is_zero()));
        // 1/t is odd and aliases onto odd powers only.
        assert!((0..8).step_by(2).all(|m| unit.alias(m, -1).is_zero()));
        assert!(!unit.alias(1, -1).is_zero());
        assert!((log10_rational(&Rational::from((1, 1000))) + 3.0).abs() < 1e-12);
        let huge = Rational::from(Integer::from(10).pow(5000));
        assert!((log10_rational(&huge) - 5000.0).abs() < 1e-9);
        assert!((log10_rational(&huge.inv()) + 5000.0).abs() < 1e-9);
    }

    #[test]
    fn sizing_follows_the_requested_digits() {
        // The production four-loop request: 20 digits, window epsilon^-2..1.
        let pair = NarrowPair::new(&spec(20, -2), &HashSet::new()).unwrap();
        let [a, b] = &pair.grids;
        assert_eq!(a.samples.len(), 8);
        assert_eq!(b.samples.len(), 8);
        assert_eq!(a.radius, Rational::from((1, 100000)));
        assert_eq!(b.radius, Rational::from((1, 562500)));
        assert_eq!((a.working_digits, b.working_digits), (68, 70));
        assert!(a.truncation_digits <= -24.0 && b.truncation_digits < a.truncation_digits);
        assert!((a.noise_digits - 11.5).abs() < 0.5);
        assert!(a.samples.iter().all(|t| !b.samples.contains(t)));
        // More digits: smaller radius and more digits, never fewer nodes.
        let mut previous = (Rational::one(), 0);
        for digits in [10, 20, 30, 40, 60, 100] {
            let pair = NarrowPair::new(&spec(digits, -2), &HashSet::new()).unwrap();
            let a = &pair.grids[0];
            assert!(a.radius < previous.0, "{digits}");
            assert!(a.working_digits > previous.1, "{digits}");
            assert!(a.truncation_digits <= -(f64::from(digits) + TRUNCATION_MARGIN));
            assert!(
                u64::from(a.working_digits)
                    >= u64::from(digits) + 36 + a.noise_digits.ceil() as u64
            );
            previous = (a.radius.clone(), a.working_digits);
        }
        let thirty = NarrowPair::new(&spec(30, -2), &HashSet::new()).unwrap();
        assert_eq!(
            [&thirty.grids[0], &thirty.grids[1]]
                .map(|grid| (grid.radius.clone(), grid.working_digits)),
            [
                (Rational::from((1, 5000000)), 81),
                (Rational::from((1, 28125000)), 84)
            ]
        );
        // A wider window takes more nodes; the guard floor and the raise
        // apply after the noise estimate.
        let wide = NarrowPair::new(&spec(20, -4), &HashSet::new()).unwrap();
        assert_eq!(wide.grids[0].samples.len(), 12);
        let guarded = NarrowPair::new(
            &NarrowSpec {
                guard_digits: 90,
                ..spec(20, -2)
            },
            &HashSet::new(),
        )
        .unwrap();
        assert_eq!(guarded.grids[0].working_digits, 110);
        let raised = NarrowPair::new(
            &NarrowSpec {
                shrink_decades: 1,
                raise_digits: 8,
                ..spec(20, -2)
            },
            &HashSet::new(),
        )
        .unwrap();
        assert_eq!(raised.grids[0].radius, Rational::from((1, 1000000)));
        // One decade costs two noise digits for three powers.
        assert_eq!(raised.grids[0].working_digits, 68 + 2 + 8);
        assert_eq!(raised.grids[1].working_digits, 80);
        // A deep proven bound takes the nodes its union fit needs: thirteen
        // powers from epsilon^-12 fit 20 nodes with seven to spare, and the
        // larger grids afford a larger radius.
        let deep = NarrowPair::new(
            &NarrowSpec {
                bound: -12,
                ..spec(20, -2)
            },
            &HashSet::new(),
        )
        .unwrap();
        assert_eq!(deep.grids[0].samples.len(), 10);
        assert_eq!(deep.grids[1].samples.len(), 10);
        assert!(deep.grids[0].radius > Rational::from((1, 100000)));
        let odd = NarrowPair::new(
            &NarrowSpec {
                bound: -10,
                ..spec(20, -2)
            },
            &HashSet::new(),
        )
        .unwrap();
        assert_eq!(odd.grids[0].samples.len(), 10);
        // A window below the bound is refused.
        assert!(NarrowPair::new(&spec(20, -9), &HashSet::new()).is_err());
        assert!(NarrowPair::new(&spec(0, -2), &HashSet::new()).is_err());
        assert!(
            NarrowPair::new(
                &NarrowSpec {
                    loss_digits: 31,
                    ..spec(20, -2)
                },
                &HashSet::new()
            )
            .is_err()
        );
    }

    #[test]
    fn retried_pairs_never_repeat_an_earlier_node() {
        let first = NarrowPair::new(&spec(20, -2), &HashSet::new()).unwrap();
        let earlier = first
            .grids
            .iter()
            .flat_map(|grid| grid.samples.iter().cloned())
            .collect::<HashSet<_>>();
        // The same sizing would repeat every node; it is separated.
        let again = NarrowPair::new(&spec(20, -2), &earlier).unwrap();
        for grid in &again.grids {
            assert!(grid.samples.iter().all(|t| !earlier.contains(t)));
        }
        assert!(again.grids[0].radius < first.grids[0].radius);
    }

    #[test]
    fn leak_gains_match_the_measured_production_design() {
        let pair = NarrowPair::new(&spec(20, -2), &HashSet::new()).unwrap();
        // epsilon^-3 into epsilon^-1 and epsilon^-4 into epsilon^0, measured
        // offline on the same nodes: 2.28e11 / 7.21e12 and 1.2e22 / 1.2e25.
        let close = |value: f64, expected: f64| (value - expected.log10()).abs() < 0.05;
        assert!(close(pair.leak_digits(0, -3, -1), 2.28e11));
        assert!(close(pair.leak_digits(1, -3, -1), 7.21e12));
        assert!(close(pair.leak_digits(0, -4, 0), 1.2e22));
        assert!(close(pair.leak_digits(1, -4, 0), 1.2e25));
        // Balanced nodes cannot see an odd omitted power in an even slot.
        assert_eq!(pair.leak_digits(0, -3, -2), f64::NEG_INFINITY);
        let difference = pair.leak_difference_digits(-3, -1);
        assert!(difference < pair.leak_digits(1, -3, -1));
        assert!(difference > pair.leak_digits(1, -3, -1) - 0.02);
    }
}
