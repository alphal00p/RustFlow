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
//! first orders tell whether all solutions are regular there, see [`super::regular`].
//!
//! More places than the polynomial needs show a pole of higher order, or another zero close
//! by.
use super::SampleValues;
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
        let gap = Rational::from(place.around[1] - place.around[0]) / &unit;
        Self {
            zero: (*zero).clone(),
            paired: place.paired,
            places,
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
        Fit {
            factors,
            orders,
            series,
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
}

/// Weights of samples at the places of a [`Close`].
pub(super) struct Fit {
    /// From a value of the matrix to one of `N`.
    factors: Vec<Complex>,
    /// Of the orders of `N` at the zero.
    orders: Vec<Vec<Complex>>,
    /// The orders of one over the factors of the other zeros.
    series: Vec<Complex>,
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
}
