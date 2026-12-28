//! A zero of a denominator that the points of a cell do not resolve.
//!
//! With `t = (x - Re z) / r` for a length `r` and the zero at `t_z`, a simple pole at `z`,
//! mostly with one at its conjugate, is
//!
//! ```text
//! A(x) = N(t) / (r (t - t_z) (t - t_z*)),
//! ```
//!
//! and `N` is smooth up to the next singular point, which is far away in units of `r`; the
//! factors of other zeros that are not go into `N` in the same way. A
//! polynomial through a few places on the way therefore gives `N` next to `t_z` too: its
//! first orders tell whether all solutions are regular there, see [`super::regular`], and
//! the lowest one is what the zero does to the others,
//!
//! ```text
//! A(x) = (alpha + beta t) / (r |t - t_z|^2) + smooth.
//! ```
//!
//! More places than the polynomial needs show a pole of higher order, or another zero close
//! by. What they show counts like `alpha`.
//!
//! The change of a solution to first order follows from its integral, [`Influence`]. What
//! the change of one function does to the next one at the same zero is taken to second
//! order with all signs, and from there on from the moduli, see [`Close::beyond`].
use super::SampleValues;
use super::grid::Influence;
use super::regular::{Expansion, POWERS, modulus};
use rug::{Complex, Float, Rational};
use std::collections::BTreeMap;

/// Places that determine the polynomial.
const FITTED: usize = 14;
/// The least number of places that test it.
const CHECKS: usize = 2;
/// Half of the length on which they lie, in units of `r`.
const REACH: u32 = 3;
/// Largest part of an entry that the places of the check may miss at a simple pole.
const SIMPLE: f64 = 1e-8;
/// Bits of the weights beyond those of the samples.
const MORE_BITS: u32 = 64;
/// Zeros closer than this many units `r` to the zero get a factor of their own.
const BESIDE: f64 = 1e6;
/// Terms of a series before it counts as endless.
const LONGEST_SERIES: usize = 2000;

type Pair64 = (f64, f64);

/// A sum that keeps a failure visible.
pub(super) fn add(sum: &mut f64, more: f64) {
    *sum += more;
    if sum.is_nan() {
        *sum = f64::INFINITY;
    }
}

fn size(value: Pair64) -> f64 {
    value.0.hypot(value.1)
}

/// `alpha`, `beta` and what the places of the check show of something else, for a function
/// or for an entry of the matrix.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Parts {
    pub(super) alpha: Pair64,
    pub(super) beta: Pair64,
    pub(super) rest: f64,
}

/// See the module.
pub(super) struct Close {
    zero: (Rational, Rational),
    /// Whether the conjugate is a zero too.
    paired: bool,
    /// The length `r`.
    unit: Rational,
    /// The other zeros next to it, `(z' - Re z) / r`.
    others: Vec<(Rational, Rational)>,
    /// Where the matrix is taken: those of the polynomial, then those of the check.
    pub(super) places: Vec<Rational>,
    /// To first order `alpha` adds `arc alpha`, `beta` adds `slope beta`.
    arc: f64,
    slope: f64,
    /// The same with moduli, over the parts of the cell.
    arcs: f64,
    slopes: f64,
    /// The same for an error of `N` at the zero, and its factor for `beta`.
    either: f64,
    flat: f64,
    /// Distance of the points around the zero over `r`.
    pub(super) gap: f64,
}

/// Where a zero lies in a cell.
pub(super) struct Place<'a> {
    pub(super) zero: &'a (Rational, Rational),
    /// Whether the conjugate is a zero too.
    pub(super) paired: bool,
    /// All zeros with the largest order that a pole there can have.
    pub(super) zeros: &'a BTreeMap<(Rational, Rational), usize>,
    /// The point of the cell that is next to it.
    pub(super) next: &'a Rational,
    /// The ends of the cell, and the points around the zero.
    pub(super) ends: [&'a Rational; 2],
    pub(super) around: [&'a Rational; 2],
    pub(super) influence: &'a Influence,
}

impl Close {
    /// With the length `unit`: the distance of the zero from the cell, or anything small for
    /// a real zero on the way, which has no length of its own.
    pub(super) fn new(place: &Place<'_>, unit: Rational) -> Self {
        let Place { zero, ends, .. } = place;
        // Poles of higher order at one of these zeros need more places to be seen.
        let mut hidden = place.zeros.get(*zero).map_or(0, |order| order - 1);
        let mut others = Vec::new();
        let limit = Float::with_val(53, &unit) * BESIDE;
        for (other, order) in place.zeros {
            let (re, im) = (Rational::from(&other.0 - &zero.0), &other.1);
            let up = Float::with_val(53, Rational::from(im - &zero.1));
            let conjugate = place.paired && re == 0 && Rational::from(im + &zero.1) == 0;
            if other != *zero && !conjugate && Float::with_val(53, &re).hypot(&up) < limit {
                hidden += order - 1;
                others.push((re / &unit, Rational::from(im / &unit)));
            }
        }
        // An interval of the length `2 REACH r` around the zero, inside of the cell.
        let reach = Rational::from(&unit * REACH);
        let low = Rational::from(place.next - &reach).max(ends[0].clone());
        let high = Rational::from(&low + &reach) + &reach;
        let high = high.min(ends[1].clone());
        let low = Rational::from(&high - &reach) - &reach;
        let low = low.max(ends[0].clone());
        // The zeros of a Chebyshev polynomial, rounded. Their number is even, so that none
        // of them is a real zero in the middle.
        let checks = CHECKS.max(2 * hidden);
        let count = FITTED + checks;
        let length = Rational::from(&high - &low);
        let at = |index: usize| {
            let angle = std::f64::consts::PI * (index as f64 + 0.5) / count as f64;
            let along = ((0.5 - 0.5 * angle.cos()) * 4096.0).round() as u32;
            Rational::from(&length * Rational::from((along, 4096))) + &low
        };
        // The check takes places from all parts of the interval.
        let is_check = |i: &usize| (0..checks).any(|c| (2 * c + 1) * count / (2 * checks) == *i);
        let fitted = (0..count).filter(|i| !is_check(i));
        let places = fitted.chain((0..count).filter(is_check)).map(at).collect();
        let k = Rational::from(&zero.1 / &unit).to_f64().abs();
        let Influence { whole, moduli } = place.influence;
        let (arc, arcs) = if zero.1 == 0 {
            (0.0, 1.0)
        } else {
            (whole.1 / k, moduli.1.max(whole.1.abs()) / k)
        };
        let gap = Rational::from(place.around[1] - place.around[0]) / &unit;
        let flat = if place.paired { 1.0 / k } else { 1.0 };
        Self {
            zero: (*zero).clone(),
            paired: place.paired,
            places,
            arc: if zero.1 < 0 { -arc } else { arc },
            slope: whole.0,
            arcs,
            slopes: moduli.0.max(whole.0.abs()),
            either: (moduli.0.max(whole.0.abs()) + moduli.1.max(whole.1.abs())) * flat,
            flat,
            gap: gap.to_f64(),
            unit,
            others,
        }
    }

    /// How much smaller powers of the denominator are at the zero than at the points around
    /// it, as a logarithm to the base 2, for the power 1.
    pub(super) fn depth(&self) -> f64 {
        let degree = if self.paired { 2.0 } else { 1.0 };
        degree * self.gap.max(1.0).log2()
    }

    /// The weights of samples at these points, which are the places or lie next to them.
    pub(super) fn fit(&self, points: &[&Rational], bits: u32) -> Fit {
        let bits = bits + MORE_BITS;
        let t = points
            .iter()
            .map(|x| Rational::from(*x - &self.zero.0) / &self.unit)
            .collect::<Vec<_>>();
        let k = Rational::from(&self.zero.1 / &self.unit);
        let at_zero = Complex::with_val(bits, (0, &k));
        let others = self
            .others
            .iter()
            .map(|other| Complex::with_val(bits, (&other.0, &other.1)));
        let others = others.collect::<Vec<_>>();
        // The product of the factors of the other zeros, 1 at the zero, or at its conjugate.
        let product = |at: &Complex, t: &Rational| {
            let one = Complex::with_val(bits, 1);
            others.iter().fold(one, |product, other| {
                let below = Complex::with_val(bits, at - other);
                product * (Complex::with_val(bits, t) - other) / below
            })
        };
        // From a value of the matrix to one of `N`.
        let own_factor = |t: &Rational| {
            if self.paired {
                let square = Rational::from(t * t) + Rational::from(&k * &k);
                Complex::with_val(bits, square * &self.unit)
            } else {
                (Complex::with_val(bits, t) - &at_zero) * &self.unit
            }
        };
        let factors = t.iter().map(|t| own_factor(t) * product(&at_zero, t));
        let factors = factors.collect::<Vec<_>>();
        let (fitted, checks) = t.split_at(FITTED);
        // Lagrange's polynomials by powers of `t - t_z`.
        let expanded = |i: usize| {
            let mut powers = vec![Complex::new(bits); POWERS + 1];
            powers[0] = Complex::with_val(bits, 1);
            for (_, other) in fitted.iter().enumerate().filter(|(j, _)| *j != i) {
                let shift = Complex::with_val(bits, &at_zero - Float::with_val(bits, other));
                let distance = Float::with_val(bits, Rational::from(&fitted[i] - other));
                for power in (0..=POWERS).rev() {
                    let mut value = Complex::with_val(bits, &powers[power] * &shift);
                    if power > 0 {
                        value += &powers[power - 1];
                    }
                    powers[power] = value / &distance;
                }
            }
            powers
        };
        let expanded = (0..FITTED).map(expanded).collect::<Vec<_>>();
        let growth = expanded.iter().map(|powers| modulus(&powers[0]).to_f64());
        let growth = growth.sum::<f64>().max(1.0);
        let orders = (0..=POWERS).map(|power| {
            let weights = expanded.iter().zip(&factors);
            let weights =
                weights.map(|(powers, factor)| Complex::with_val(bits, &powers[power] * factor));
            weights.collect::<Vec<_>>()
        });
        let orders = orders.collect::<Vec<_>>();
        // The polynomial at a place of the check minus the value there, as large as it can
        // be at the zero.
        let check = |index: usize| {
            let at = &checks[index];
            let weights = (0..FITTED).map(|i| {
                let others = fitted.iter().enumerate().filter(|(j, _)| *j != i);
                let value = others.fold(Rational::from(1), |product, (_, other)| {
                    product * Rational::from(at - other) / Rational::from(&fitted[i] - other)
                });
                Complex::with_val(bits, &factors[i] * &value) * (10.0 * growth)
            });
            let mut row = weights.collect::<Vec<_>>();
            row.resize(points.len(), Complex::new(bits));
            row[FITTED + index] =
                Complex::with_val(bits, -&factors[FITTED + index]) * (10.0 * growth);
            row
        };
        let rests = (0..checks.len()).map(check).collect();
        // One over the factors of the other zeros by powers of `t - t_z`, those of the
        // conjugate included, whose factor is not 1 there.
        let mut series = vec![Complex::new(bits); POWERS + 1];
        let conjugate = Complex::with_val(bits, (0, Rational::from(-&k)));
        series[0] = Complex::with_val(bits, 1);
        if self.paired {
            series[0] /= Complex::with_val(bits, &at_zero - &conjugate);
        }
        for other in others.iter().chain(self.paired.then_some(&conjugate)) {
            let below = Complex::with_val(bits, &at_zero - other);
            for power in 1..=POWERS {
                let lower = Complex::with_val(bits, &series[power - 1] / &below);
                series[power] -= lower;
            }
        }
        // `N` at the zero, and at the conjugate.
        let parts = expanded.iter().zip(fitted).zip(&orders[0]);
        let parts = parts.map(|((powers, t), at)| {
            if !self.paired {
                return (Complex::with_val(bits, at * &at_zero), at.clone());
            }
            let other = Complex::with_val(bits, powers[0].conj_ref()) * own_factor(t);
            let other = other * product(&conjugate, t);
            let beta =
                Complex::with_val(bits, at - &other) / Complex::with_val(bits, &at_zero * 2u32);
            (Complex::with_val(bits, at + &other) / 2u32, beta)
        });
        let (alpha, beta) = parts.unzip();
        Fit {
            factors,
            orders,
            series,
            alpha,
            beta,
            rests,
        }
    }

    /// The first orders of the equations at the zero for functions in units of their sizes,
    /// `2^scale[c]`. `at` are the samples at the places, `relative` the error of a sample.
    pub(super) fn expansion<'a>(
        &self,
        fit: &Fit,
        at: &[&SampleValues],
        entries: &'a [(u32, u32)],
        lane: usize,
        scale: &[i32],
        relative: &Float,
    ) -> Expansion<'a> {
        let mut orders = vec![Vec::with_capacity(entries.len()); POWERS + 1];
        let (mut misfit, mut rounding, mut simple) = (Float::new(53), Float::new(53), true);
        for (entry, &(row, column)) in entries.iter().enumerate() {
            let exponent = scale[column as usize] - scale[row as usize];
            let values = at.iter().map(|sample| sample.get(entry, lane) << exponent);
            let values = values.collect::<Vec<_>>();
            let of_n = fit.orders.iter().map(|weights| fit.sum(weights, &values));
            let of_n = of_n.collect::<Vec<_>>();
            for (order, all) in orders.iter_mut().enumerate() {
                let mut sum = Complex::new(of_n[0].prec());
                for (power, value) in of_n[..=order].iter().enumerate() {
                    sum += Complex::with_val(sum.prec(), value * &fit.series[order - power]);
                }
                all.push(sum);
            }
            let largest = fit.largest(&fit.factors, &values);
            for weights in &fit.rests {
                let rest = modulus(&fit.sum(weights, &values));
                let noise = fit.largest(weights, &values) * relative;
                simple &= rest <= noise || rest <= Float::with_val(53, &largest * SIMPLE);
                misfit = misfit.max(&rest);
                rounding = rounding.max(&noise);
            }
        }
        // What an error of `N` can be in the orders of the equations.
        let growth = fit.series.iter().map(modulus);
        let growth = growth
            .fold(Float::new(53), |a, b| a + b)
            .max(&Float::with_val(53, 1));
        misfit *= &growth;
        rounding *= &growth;
        Expansion {
            dimension: scale.len(),
            entries,
            orders,
            misfit,
            rounding,
            simple,
        }
    }

    /// The parts of the matrix by entry. `relative` is the error of a sample.
    pub(super) fn strength(
        &self,
        fit: &Fit,
        at: &[&SampleValues],
        entries: usize,
        lane: usize,
        relative: f64,
    ) -> Strength {
        let mut strength = Strength::default();
        for entry in 0..entries {
            let values = at.iter().map(|sample| sample.get(entry, lane));
            let values = values.collect::<Vec<_>>();
            let largest = |weights: &Vec<Complex>| fit.largest(weights, &values).to_f64();
            let rounding = fit.rests.iter().map(largest).fold(0.0, f64::max) * relative;
            let mut parts = fit.parts(&values);
            // What rounding alone can leave is no pole.
            let parts_with_factors = [(&mut parts.alpha, 1.0), (&mut parts.beta, self.flat)];
            for (part, factor) in parts_with_factors {
                if size(*part) <= factor * rounding {
                    *part = (0.0, 0.0);
                }
            }
            if parts.rest <= rounding {
                parts.rest = 0.0;
            }
            strength.first.push(self.change(&parts).1);
            strength.rounding.push(times(rounding, self.either));
            strength.parts.push(parts);
        }
        strength
    }

    /// What the parts of the rest of the equations add to the solution to first order, and
    /// a modulus that no cancellation of the parts makes smaller.
    pub(super) fn change(&self, parts: &Parts) -> (Pair64, f64) {
        let sum = |alpha: f64, beta: f64| -(self.arc * alpha + self.slope * beta);
        let jump = (
            sum(parts.alpha.0, parts.beta.0),
            sum(parts.alpha.1, parts.beta.1),
        );
        let mut modulus = times(self.arcs, size(parts.alpha));
        add(&mut modulus, times(self.slopes, size(parts.beta)));
        add(&mut modulus, times(self.either, parts.rest));
        (jump, modulus)
    }

    /// What the zero adds to a solution beyond the first order, by function. `first` are the
    /// parts of the rests of its equations, the matrix times the solution. The matrix acts on
    /// them once more with all signs; everything after that is estimated from the moduli.
    pub(super) fn beyond(
        &self,
        strength: &Strength,
        entries: &[(u32, u32)],
        first: &[Parts],
    ) -> Vec<f64> {
        let (arc, way, rest) = (self.arcs, self.slopes, self.either);
        let count = first.len();
        // `[alpha alpha, alpha beta, beta alpha, beta beta]` times the solution.
        let mut products = vec![[(0.0, 0.0); 4]; count];
        let mut second = vec![0.0; count];
        for (&(row, column), parts) in entries.iter().zip(&strength.parts) {
            let (row, on) = (row as usize, &first[column as usize]);
            let factors = [
                (parts.alpha, on.alpha),
                (parts.alpha, on.beta),
                (parts.beta, on.alpha),
                (parts.beta, on.beta),
            ];
            for (sum, (a, b)) in products[row].iter_mut().zip(factors) {
                sum.0 += times(a.0, b.0) - times(a.1, b.1);
                sum.1 += times(a.0, b.1) + times(a.1, b.0);
            }
            // Rounding of these sums, and what the check has shown.
            let matrix = arc * size(parts.alpha) + way * size(parts.beta);
            let solution = arc * size(on.alpha) + way * size(on.beta);
            add(&mut second[row], times(1e-14 * matrix, solution));
            add(&mut second[row], times(rest * parts.rest, solution));
            add(&mut second[row], times(matrix, rest * on.rest));
            add(&mut second[row], times(rest * parts.rest, rest * on.rest));
        }
        for (second, products) in second.iter_mut().zip(&products) {
            let factors = [0.5 * arc * arc, arc * way, arc * way, 0.5 * way * way];
            for (factor, product) in factors.into_iter().zip(products) {
                add(second, times(factor, size(*product)));
            }
        }
        // The terms of an exponential series of the moduli after the second one.
        let act = |factor: f64, on: &[f64]| {
            let mut result = vec![0.0; count];
            for (&(row, column), parts) in entries.iter().zip(&strength.parts) {
                let modulus = arc * size(parts.alpha) + way * size(parts.beta) + rest * parts.rest;
                add(
                    &mut result[row as usize],
                    times(factor * modulus, on[column as usize]),
                );
            }
            result
        };
        let mut sum = vec![0.0; count];
        let mut term = second;
        for order in 3..LONGEST_SERIES {
            sum.iter_mut()
                .zip(&term)
                .for_each(|(sum, term)| add(sum, *term));
            if sum.contains(&f64::INFINITY) {
                break;
            }
            if order > count + 2 && term.iter().zip(&sum).all(|(term, sum)| *term <= 1e-3 * sum) {
                return sum;
            }
            term = act(2.0 / order as f64, &term);
        }
        vec![f64::INFINITY; count]
    }
}

/// Product in which an exact zero wins over an infinite factor.
fn times(a: f64, b: f64) -> f64 {
    if a == 0.0 || b == 0.0 { 0.0 } else { a * b }
}

/// Weights of samples at the places of a [`Close`].
pub(super) struct Fit {
    /// From a value of the matrix to one of `N`.
    factors: Vec<Complex>,
    /// Of the orders of `N` at the zero.
    orders: Vec<Vec<Complex>>,
    /// The orders of one over the factors of the other zeros.
    series: Vec<Complex>,
    alpha: Vec<Complex>,
    beta: Vec<Complex>,
    /// By place of the check.
    rests: Vec<Vec<Complex>>,
}

impl Fit {
    fn sum(&self, weights: &[Complex], values: &[Complex]) -> Complex {
        let bits = weights[0].prec();
        let mut sum = Complex::new(bits);
        for (weight, value) in weights.iter().zip(values) {
            sum += Complex::with_val(bits, value * weight);
        }
        sum
    }

    /// The largest term of this sum.
    fn largest(&self, weights: &[Complex], values: &[Complex]) -> Float {
        let term = |(weight, value): (&Complex, &Complex)| modulus(value) * modulus(weight);
        let start = Float::new(53);
        weights
            .iter()
            .zip(values)
            .map(term)
            .fold(start, |a, b| a.max(&b))
    }

    /// The parts of a function with these values at the places.
    pub(super) fn parts(&self, values: &[Complex]) -> Parts {
        let short = |weights: &[Complex]| {
            let sum = self.sum(weights, values);
            (sum.real().to_f64(), sum.imag().to_f64())
        };
        let rests = self.rests.iter().map(|weights| size(short(weights)));
        Parts {
            alpha: short(&self.alpha),
            beta: short(&self.beta),
            rest: rests.fold(0.0, f64::max),
        }
    }

    /// The same weights in binary64 for values over `2^exponents`.
    pub(super) fn short(&self, exponents: &[i32]) -> ShortFit {
        let short = |weights: &Vec<Complex>| -> Vec<Pair64> {
            let weights = weights.iter().zip(exponents).map(|(weight, exponent)| {
                let part = |part: &Float| Float::with_val(53, part << *exponent).to_f64();
                (part(weight.real()), part(weight.imag()))
            });
            weights.collect()
        };
        ShortFit {
            alpha: short(&self.alpha),
            beta: short(&self.beta),
            rests: self.rests.iter().map(short).collect(),
        }
    }
}

/// A [`Fit`] in binary64.
pub(super) struct ShortFit {
    alpha: Vec<Pair64>,
    beta: Vec<Pair64>,
    rests: Vec<Vec<Pair64>>,
}

impl ShortFit {
    pub(super) fn parts(&self, values: &[Pair64]) -> Parts {
        let sum = |weights: &[Pair64]| {
            let mut sum = (0.0, 0.0);
            for (a, b) in weights.iter().zip(values) {
                sum.0 += times(a.0, b.0) - times(a.1, b.1);
                sum.1 += times(a.0, b.1) + times(a.1, b.0);
            }
            sum
        };
        let rests = self.rests.iter().map(|weights| size(sum(weights)));
        Parts {
            alpha: sum(&self.alpha),
            beta: sum(&self.beta),
            rest: rests.fold(0.0, f64::max),
        }
    }
}

/// The parts of the matrix at a zero by entry of the pattern.
#[derive(Default)]
pub(super) struct Strength {
    pub(super) parts: Vec<Parts>,
    /// What an error 1 of a function adds to the solution, to first order.
    pub(super) first: Vec<f64>,
    /// The same for the rounding error of a function relative to its size.
    pub(super) rounding: Vec<f64>,
}

impl Strength {
    /// Whether the matrix has a pole there at all.
    pub(super) fn is_pole(&self) -> bool {
        let none = |parts: &Parts| size(parts.alpha) + size(parts.beta) + parts.rest == 0.0;
        !self.parts.iter().all(none)
    }
}
