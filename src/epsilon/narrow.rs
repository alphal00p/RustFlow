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
//! * Union retry: the union fit of both grids estimates every omitted power
//!   from the bound; the powers above its nodes alias into those estimates,
//!   which leak into the window on the second grid. From bound `-12` that
//!   rejects the first pair however small the omitted powers are. A pair
//!   rejected so is repeated once with more nodes, sized by
//!   [`NarrowPair::union_retry`] from this model, the measured excess of the
//!   rejected pair and the nearest regulator singularity of the loop count
//!   ([`singularity_digits`]). First pairs never use it.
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
/// `log10(1/R)` of the nearest regulator singularity of vacuum integrals of
/// `loops` loops in `d = dimension - 2 epsilon`, never farther than the
/// `1/10` of [`SINGULARITY_DIGITS`]. An `l`-loop subgraph has Gamma poles at
/// `epsilon = (l D0 - 2m) / (2l)`, `m` an integer: the nearest nonzero one is
/// `1/(2l)` when `l D0` is odd and `1/l` when it is even. `R` is the nearest
/// over `l <= loops`: `1/10` up to six loops at `D0 = 3` (and up to ten at
/// `D0 = 4`), `1/14` at seven and eight loops at `D0 = 3`. Without a loop
/// count `1/10`. Only a union retry assumes it; first pairs keep `1/10`.
pub fn singularity_digits(loops: Option<usize>, dimension: i64) -> f64 {
    let nearest = loops.map_or(1, |loops| {
        (1..=loops)
            .map(|l| {
                let odd = (l as i64).wrapping_mul(dimension) % 2 != 0;
                if odd { 2 * l } else { l }
            })
            .max()
            .unwrap_or(1)
    });
    if nearest <= 10 {
        SINGULARITY_DIGITS
    } else {
        (nearest as f64).log10()
    }
}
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
/// Node counts a union retry tries beyond the rejected pair's, two per grid
/// at a time.
const UNION_RETRY_STEPS: usize = 16;
/// Digits by which the modelled union fit of a retried pair stays below the
/// acceptance's limits, beyond the model's measured optimism on the
/// rejected pair.
pub(crate) const UNION_RETRY_MARGIN: f64 = 2.0;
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
        Self::check(spec)?;
        let width = (i64::from(spec.last) - i64::from(spec.window_start) + 1) as usize;
        let powers = (i64::from(spec.last) - i64::from(spec.bound) + 1) as usize;
        let count = MIN_NODES
            .max(2 * width + 2)
            .max(powers.saturating_add(UNION_SPARE_NODES).div_ceil(2));
        // Balanced nodes come in pairs.
        let count = count.saturating_add(count % 2);
        Self::sized(spec, earlier, count, SINGULARITY_DIGITS)
    }

    fn check(spec: &NarrowSpec) -> Result<()> {
        validate_interpolation_margin(spec.loss_digits)?;
        if spec.digits == 0 || spec.last < spec.window_start || spec.window_start < spec.bound {
            return Err(Error::InvalidInput("narrow epsilon fit parameters".into()));
        }
        Ok(())
    }

    /// The pair repeating the window of `rejected`, whose union fit could
    /// not show the omitted powers harmless (`observed` digits beyond the
    /// acceptance's limits, the largest excess of
    /// [`NarrowPair::union_excess`]'s two terms as measured), for
    /// `spec` with its earlier nodes: the fewest nodes, at least two more
    /// per grid, whose modelled union fit stays [`UNION_RETRY_MARGIN`] below
    /// the limits after adding the model's optimism on `rejected`. The
    /// radius is sized as a first pair's, for the nearest regulator
    /// singularity `singularity_digits` (at least [`SINGULARITY_DIGITS`]).
    /// `None` when no node count within [`UNION_RETRY_STEPS`] passes, as
    /// when the excess is a genuine omitted power rather than the union
    /// fit's truncation.
    pub fn union_retry(
        spec: &NarrowSpec,
        earlier: &HashSet<Rational>,
        rejected: &NarrowPair,
        observed: f64,
        singularity_digits: f64,
    ) -> Result<Option<Self>> {
        Self::check(spec)?;
        if rejected.window != (spec.window_start, spec.last)
            || !(singularity_digits >= SINGULARITY_DIGITS)
            || observed.is_nan()
        {
            return Err(Error::InvalidInput("narrow epsilon union retry".into()));
        }
        let optimism = (observed
            - rejected.union_excess(spec.bound, spec.digits, singularity_digits))
        .max(0.0);
        if !optimism.is_finite() {
            return Ok(None);
        }
        let first = rejected.grids[0].samples.len();
        for step in 1..=UNION_RETRY_STEPS {
            let pair = match Self::sized(spec, earlier, first + 2 * step, singularity_digits) {
                Err(Error::Limit(_) | Error::Numerical(_)) => return Ok(None),
                pair => pair?,
            };
            let modelled = pair.union_excess(spec.bound, spec.digits, singularity_digits);
            if modelled + optimism + UNION_RETRY_MARGIN <= 0.0 {
                return Ok(Some(pair));
            }
        }
        Ok(None)
    }

    /// The pair of `count` nodes per grid, its radius sized for a nearest
    /// regulator singularity of `singularity_digits`.
    fn sized(
        spec: &NarrowSpec,
        earlier: &HashSet<Rational>,
        count: usize,
        singularity_digits: f64,
    ) -> Result<Self> {
        let width = (i64::from(spec.last) - i64::from(spec.window_start) + 1) as usize;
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
                        alias + (count + s - m) as f64 * (log_radius + singularity_digits)
                    }))
                })
                .fold(f64::NEG_INFINITY, f64::max)
        };
        let target = -(f64::from(spec.digits) + TRUNCATION_MARGIN);
        // Keep the radius within half the assumed singularity.
        let mut high = -(singularity_digits + std::f64::consts::LOG10_2);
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

    /// `log10` of how far the modelled union fit of both grids exceeds the
    /// acceptance's limits, for a pole bound `bound` and comparisons at
    /// `digits`; the pair passes the model at or below 0. The union fit
    /// interpolates every power from the bound on all nodes, and the powers
    /// above its nodes, modelled as `|c_p| <= |c_j| R^(j-p)` with `R` of
    /// `singularity_digits`, move its coefficients by their exact aliases.
    /// The larger of two terms: an omitted `c_k` so estimated, times its
    /// leak `G_B(k -> j)` into a reported `c_j` on the second grid, against
    /// a quarter of `c_j`'s tolerance `10^-digits |c_j|`; and the union
    /// fit's own `c_j` against that tolerance. Noise is left to the working
    /// digits. `-inf` when the union fit omits no power.
    pub fn union_excess(&self, bound: i32, digits: u32, singularity_digits: f64) -> f64 {
        let (start, last) = self.window;
        let nodes = self
            .grids
            .iter()
            .flat_map(|grid| grid.samples.iter().cloned())
            .collect::<Vec<_>>();
        let total = nodes.len() as i64;
        let union_start = i64::from(bound).max(i64::from(last) - total + 1);
        if union_start >= i64::from(start) {
            return f64::NEG_INFINITY;
        }
        // aliases[s][m]: log10 |t^m coefficient| of the union interpolant of
        // epsilon^(total + s), the first powers above its nodes.
        let aliases = (0..TRUNCATION_TERMS as u64)
            .map(|s| {
                let values = nodes
                    .iter()
                    .map(|node| node.pow(total as u64 + s))
                    .collect::<Vec<_>>();
                interpolant(&nodes, &values)
                    .iter()
                    .map(log10_rational)
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        // log10 of the modelled change of the union fit's c_(union_start + m)
        // relative to |c_j|.
        let truncation = |m: usize, j: i64| {
            log10_sum(aliases.iter().enumerate().map(|(s, row)| {
                let p = union_start + total + s as i64;
                row[m] + (p - j) as f64 * singularity_digits
            }))
        };
        let digits = f64::from(digits);
        let quarter = 0.25f64.log10();
        let mut worst = f64::NEG_INFINITY;
        for j in i64::from(start)..=i64::from(last) {
            worst = worst.max(truncation((j - union_start) as usize, j) + digits);
            for k in union_start..i64::from(start) {
                let leak = self.leak_digits(1, k as i32, j as i32);
                worst =
                    worst.max(truncation((k - union_start) as usize, j) + leak + digits - quarter);
            }
        }
        worst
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

    #[test]
    fn the_assumed_singularity_is_the_nearest_gamma_pole_within_one_tenth() {
        // d = 3 - 2 epsilon: an odd subgraph l has its nearest pole at
        // 1/(2l), an even one at 1/l.
        for loops in 1..=6 {
            assert_eq!(singularity_digits(Some(loops), 3), SINGULARITY_DIGITS);
        }
        assert_eq!(singularity_digits(Some(7), 3), 14f64.log10());
        assert_eq!(singularity_digits(Some(8), 3), 14f64.log10());
        assert_eq!(singularity_digits(Some(9), 3), 18f64.log10());
        // d = 4 - 2 epsilon: every subgraph has its nearest pole at 1/l.
        for loops in 1..=10 {
            assert_eq!(singularity_digits(Some(loops), 4), SINGULARITY_DIGITS);
        }
        assert_eq!(singularity_digits(Some(11), 4), 11f64.log10());
        assert_eq!(singularity_digits(Some(6), 5), SINGULARITY_DIGITS);
        assert_eq!(singularity_digits(Some(7), 5), 14f64.log10());
        assert_eq!(singularity_digits(None, 3), SINGULARITY_DIGITS);
    }

    #[test]
    fn a_union_retry_takes_the_nodes_its_modelled_union_fit_needs() {
        // Six loops at 20 digits: bound -12, window -2..0, compared at 22.
        let deep = NarrowSpec {
            bound: -12,
            ..spec(22, -2)
        };
        let first = NarrowPair::new(&deep, &HashSet::new()).unwrap();
        assert_eq!(first.grids[0].samples.len(), 10);
        // The first pair fails the model: its union fit's truncation, leaked
        // into the window, exceeds a quarter tolerance.
        let modelled = first.union_excess(-12, 22, SINGULARITY_DIGITS);
        assert!(modelled > 0.0, "{modelled}");
        let earlier = first
            .grids
            .iter()
            .flat_map(|grid| grid.samples.iter().cloned())
            .collect::<HashSet<_>>();
        let retry = |observed: f64, singularity: f64| {
            NarrowPair::union_retry(&deep, &earlier, &first, observed, singularity)
        };
        // Measured as modelled: the fewest nodes the model passes with the
        // margin, on fresh nodes and the same window.
        let pair = retry(modelled, SINGULARITY_DIGITS).unwrap().unwrap();
        let nodes = pair.grids[0].samples.len();
        assert!(nodes >= 12 && nodes % 2 == 0, "{nodes}");
        assert_eq!(pair.window, first.window);
        assert!(pair.union_excess(-12, 22, SINGULARITY_DIGITS) <= -UNION_RETRY_MARGIN);
        let fewer = NarrowPair::sized(&deep, &earlier, nodes - 2, SINGULARITY_DIGITS).unwrap();
        assert!(
            nodes == 12 || fewer.union_excess(-12, 22, SINGULARITY_DIGITS) > -UNION_RETRY_MARGIN
        );
        for grid in &pair.grids {
            assert!(grid.samples.iter().all(|t| !earlier.contains(t)));
            assert!(grid.truncation_digits <= -(22.0 + TRUNCATION_MARGIN));
        }
        // A model below the measurement is not trusted: three digits of
        // optimism take as many more digits of margin, and so more nodes.
        let optimistic = retry(modelled + 3.0, SINGULARITY_DIGITS).unwrap().unwrap();
        assert!(optimistic.grids[0].samples.len() >= nodes);
        assert!(optimistic.union_excess(-12, 22, SINGULARITY_DIGITS) + 3.0 <= -UNION_RETRY_MARGIN);
        // A measurement below the model keeps the model.
        let pessimistic = retry(modelled - 5.0, SINGULARITY_DIGITS).unwrap().unwrap();
        assert_eq!(pessimistic.grids[0].samples.len(), nodes);
        // A closer singularity (1/14) keeps the modelled truncation within
        // the target, on a radius never larger at the same node count.
        let close = retry(modelled, 14f64.log10()).unwrap().unwrap();
        let count = close.grids[0].samples.len();
        let far = NarrowPair::sized(&deep, &earlier, count, SINGULARITY_DIGITS).unwrap();
        assert!(close.grids[0].radius <= far.grids[0].radius);
        assert!(close.grids[0].truncation_digits <= -(22.0 + TRUNCATION_MARGIN));
        assert!(close.union_excess(-12, 22, 14f64.log10()) <= -UNION_RETRY_MARGIN);
        // An excess no node count explains is not the union fit's
        // truncation: no retry.
        assert!(
            retry(modelled + 500.0, SINGULARITY_DIGITS)
                .unwrap()
                .is_none()
        );
        assert!(retry(f64::INFINITY, SINGULARITY_DIGITS).unwrap().is_none());
        // A farther singularity than 1/10, another window and an unmeasured
        // excess are refused.
        assert!(retry(modelled, 0.5).is_err());
        assert!(retry(f64::NAN, SINGULARITY_DIGITS).is_err());
        let other = NarrowSpec {
            window_start: -3,
            ..deep.clone()
        };
        assert!(NarrowPair::union_retry(&other, &earlier, &first, modelled, 1.0).is_err());
        // Up to five loops the first pairs pass the model: no retry sizing
        // is ever asked of them by a union rejection they do not have.
        for bound in [-6, -8, -10] {
            let pair = NarrowPair::new(
                &NarrowSpec {
                    bound,
                    ..spec(22, -2)
                },
                &HashSet::new(),
            )
            .unwrap();
            assert!(
                pair.union_excess(bound, 22, SINGULARITY_DIGITS) < 0.0,
                "{bound}"
            );
        }
    }
}
