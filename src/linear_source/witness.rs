//! Singular surfaces without a formula: their zeros on one line, from values of the matrix.
//!
//! The polynomial of a surface of a high degree can have more than ten thousand terms, and
//! takes long to reconstruct. A transport does not need it. It needs the zeros on
//! its line, and there one entry of the matrix is a quotient `N(x) / D(x)` of polynomials in
//! one variable. Their degrees belong to the equations and not to the line: they are found
//! exactly, modulo a prime. So is the statement which surfaces `D` contains.
//!
//! With these degrees `n` and `d`, `n + d + 1` values of the entry determine `D` up to a factor,
//! and a few more test it. The values are taken with many more digits than a
//! transport has. Then
//!
//! * a pole that is too weak to be seen in the samples of a transport is still there, since the
//!   degree says how many zeros there must be;
//! * two zeros so close that their numbers look like one double zero are noticed, since the
//!   number of different zeros is known modulo the prime too;
//! * if a zero cancels on a line, the degrees are lower than on other lines with the same direction.
//!   Then the zeros count as not found;
//! * values that are not good enough do not pass the test.
//!
//! The denominator of the entry can also vanish on false surfaces, where all solutions are regular. Every
//! zero on the way itself is tested for this, from two values of the whole matrix next to it.
use super::coefficient::evaluate;
use super::sample::SystemLine;
use super::{Random, SystemSource};
use crate::collocation::LaneSet;
use crate::{Error, Result};
use rug::ops::{CompleteRound, Pow};
use rug::{Complex, Float, Rational};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use symbolica::atom::Symbol;

/// Values beyond those that determine the quotient.
pub(super) const TESTS: usize = 4;
/// Bits of the values, and how many at most; the samples hold 64 more. With up to some 600, losses
/// included, they have the fast arithmetic.
const BITS: (u32, u32) = (500, 960);
/// Zeros of two entries that are closer than `2^-SAME` are the same.
const SAME: u32 = 100;
/// Most steps of the search for zeros.
const STEPS: usize = 3000;
/// Numerators of the points are whole, over this prime.
const PRIME: u32 = 2_147_483_647;

/// An entry of the matrix whose denominator vanishes on surfaces that have no formula.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub(super) struct Witness {
    pub entry: usize,
    /// Degrees on a general line, without the `factors`.
    pub numerator: usize,
    pub denominator: usize,
    /// Highest order of the pole of any entry on these surfaces.
    pub order: usize,
    /// Surfaces with a formula in the denominator, by number, and with which power.
    pub factors: Vec<(usize, usize)>,
    /// Another entry with these surfaces in its denominator, and fewer of the false ones of this.
    pub second: Option<Box<Witness>>,
}

/// Zeros of two entries that are closer than `2^-BOTH` are taken for the same. It has to be far
/// above the errors: a false zero that stays costs samples only.
const BOTH: u32 = 30;
/// The matrix is taken at the distance `2^-APART` from a pole to see whether it is a false one.
const APART: u32 = 100;
/// Parts below `2^-REGULAR_BITS`, over the size of the whole, count as zero there.
const REGULAR_BITS: u32 = 160;

/// A zero, and the order of the pole.
pub(super) type Zero = ((Rational, Rational), usize);

impl SystemSource {
    /// The direction in which derivatives are taken for the witnesses. It is not that of the
    /// line, for which an entry can lose a pole.
    pub(super) fn direction(&self) -> Vec<u64> {
        let random = Random::new(self.stored.seed);
        let small = |index: u64| 2 + random.integer(&[40, index]) % 97;
        (0..self.variables.len() as u64).map(small).collect()
    }

    /// The zeros on a line of the surfaces that the witnesses stand for, and perhaps a few where only
    /// their matrix has a pole. `forms` are the surfaces with a formula on this line.
    pub(super) fn zeros_of(
        &self,
        witnesses: &[Witness],
        forms: &[&Vec<Rational>],
        from: &[Rational],
        step: &[Rational],
    ) -> Result<Vec<Zero>> {
        let all = witnesses.iter();
        let all = all.flat_map(|w| std::iter::once(w).chain(w.second.as_deref()));
        let all: Vec<&Witness> = all.collect();
        let mut zeros = self.zeros_of_entries(&all, forms, from, step)?.into_iter();
        let mut out: Vec<Zero> = vec![];
        for witness in witnesses {
            let mut own = zeros.next().unwrap_or_default();
            if witness.second.is_some() {
                let others = zeros.next().unwrap_or_default();
                own.retain(|zero| others.iter().any(|other| near(zero, other, BOTH)));
            }
            // Those of one entry are different, however close they are.
            let before = out.len();
            for zero in own {
                let known = out[..before].iter_mut();
                let mut same = known.filter(|(other, _)| near(other, &zero, SAME));
                match same.next() {
                    Some((_, order)) => *order = witness.order.max(*order),
                    None => out.push((zero, witness.order)),
                }
            }
        }
        self.without_false_poles(out, from, step)
    }

    /// Leave out the zeros on the way, from 0 to 1, at which all solutions on this line are regular.
    fn without_false_poles(
        &self,
        zeros: Vec<Zero>,
        from: &[Rational],
        step: &[Rational],
    ) -> Result<Vec<Zero>> {
        let on_way = |zero: &Zero| zero.0.1.is_zero() && zero.0.0 >= 0 && zero.0.0 <= 1;
        if !zeros.iter().any(on_way) {
            return Ok(zeros);
        }
        let line = self.line_of(
            &self.stored.program,
            from,
            step,
            step,
            &one_lane(self.parameter),
        )?;
        let mut out = vec![];
        for (index, zero) in zeros.iter().enumerate() {
            let mut others = zeros
                .iter()
                .enumerate()
                .filter(|(other, _)| *other != index);
            let alone = !others.any(|(_, other)| near(&other.0, &zero.0, BOTH));
            if !(on_way(zero) && alone && self.is_regular(&line, &zero.0.0)?) {
                out.push(zero.clone());
            }
        }
        Ok(out)
    }

    /// Whether all solutions are regular at a pole `z` of the matrix, as far as numbers tell.
    ///
    /// With `A = R / (x - z) + B + ...` they are if `R^2 = R` and `R B (1 - R) = 0`: the exponents are
    /// 0 and 1 then, and no logarithm joins them. Everything else counts as singular.
    /// A residue below the limit changes the solutions by no more than its size.
    fn is_regular(&self, line: &SystemLine<'_>, z: &Rational) -> Result<bool> {
        let bits = BITS.0;
        let apart = Rational::from((1, 1)) >> APART;
        let at = [Rational::from(z - &apart), Rational::from(z + &apart)];
        let Some([below, above]) = line.whole_matrix(&at, bits)? else {
            return Ok(false);
        };
        let size = self.functions().len();
        let (mut residue, mut rest) = (Sparse::new(size), Sparse::new(size));
        for (&(row, column), (below, above)) in
            self.pattern.entries().iter().zip(below.iter().zip(&above))
        {
            let place = (row as usize, column as usize);
            let half = |sum: Float| sum / 2u32;
            residue.set(place, half((above - below).complete(bits)) >> APART);
            rest.set(place, half((above + below).complete(bits)));
        }
        let small = |size: &Float| Float::with_val(64, size) >> REGULAR_BITS;
        let most = residue.largest().max(&Float::with_val(64, 1));
        let limit = small(&most);
        residue.drop_below(&limit);
        let mut square = residue.times(&residue, bits);
        square.subtract(&residue);
        if square.largest() > Float::with_val(64, &limit * &most) * size as u32 {
            return Ok(false);
        }
        let mut joined = residue.times(&rest, bits);
        let back = joined.times(&residue, bits);
        joined.subtract(&back);
        let most =
            Float::with_val(64, most.square_ref()) * rest.largest().max(&Float::with_val(64, 1));
        Ok(joined.largest() <= small(&most) * (size * size) as u32)
    }

    /// The zeros of the denominator of each of these entries. One elimination at a point serves
    /// for all of them.
    fn zeros_of_entries(
        &self,
        witnesses: &[&Witness],
        forms: &[&Vec<Rational>],
        from: &[Rational],
        step: &[Rational],
    ) -> Result<Vec<Vec<(Rational, Rational)>>> {
        let direction: Vec<Rational> = self.direction().into_iter().map(Rational::from).collect();
        let lanes = one_lane(self.parameter);
        let degrees = witnesses.iter().map(|w| self.degrees_on(w, from, step));
        let degrees = degrees.collect::<Result<Vec<_>>>()?;
        let size = |&i: &usize| degrees[i][0] + degrees[i][1];
        let mut open: Vec<usize> = (0..witnesses.len()).collect();
        let mut out = vec![vec![]; witnesses.len()];
        for bits in [BITS.0, BITS.1] {
            if open.is_empty() {
                break;
            }
            let entries: Vec<usize> = open.iter().map(|&i| witnesses[i].entry).collect();
            let count = open.iter().map(size).max().unwrap_or(0) + 1 + TESTS;
            let program = self.only(&entries);
            let line = self.line_of(&program, from, step, &direction, &lanes)?;
            let (points, values) = line.regular_values(count, bits)?;
            let mut left = vec![];
            for (index, mut values) in open.into_iter().zip(values) {
                for (x, value) in points.iter().zip(&mut values) {
                    for &(number, power) in &witnesses[index].factors {
                        let factor = Float::with_val(bits + 64, evaluate(forms[number], x));
                        (0..power).for_each(|_| *value *= &factor);
                    }
                }
                let [n, d, different] = degrees[index];
                let below = fit(&points, &values, (n, d), bits);
                let zeros = below.and_then(|below| roots(&below, bits));
                match zeros.and_then(|zeros| told_apart(&zeros, different, bits)) {
                    Some(zeros) => out[index] = places(zeros),
                    None => left.push(index),
                }
            }
            open = left;
        }
        match open.is_empty() {
            true => Ok(out),
            false => Err(Error::Accuracy(
                "the zeros of a denominator were not found: the values of an entry do not give \
                 them, or two are too close to each other"
                    .into(),
            )),
        }
    }
}

/// The one value of the parameter for all of this.
fn one_lane(parameter: Symbol) -> LaneSet {
    LaneSet {
        parameter,
        values: vec![Rational::from((7919, 104_729))],
    }
}

/// A square matrix by rows, without most of its zeros.
struct Sparse(Vec<BTreeMap<usize, Float>>);

impl Sparse {
    fn new(size: usize) -> Self {
        Self(vec![BTreeMap::new(); size])
    }

    fn set(&mut self, (row, column): (usize, usize), value: Float) {
        self.0[row].insert(column, value);
    }

    fn largest(&self) -> Float {
        let all = self.0.iter().flat_map(BTreeMap::values);
        all.fold(Float::new(64), |most, value| {
            most.max(&Float::with_val(64, value.abs_ref()))
        })
    }

    fn drop_below(&mut self, limit: &Float) {
        let more = |value: &Float| value.cmp_abs(limit) == Some(std::cmp::Ordering::Greater);
        self.0
            .iter_mut()
            .for_each(|row| row.retain(|_, value| more(value)));
    }

    fn times(&self, other: &Self, bits: u32) -> Self {
        let mut out = Self::new(self.0.len());
        for (row, out) in self.0.iter().zip(&mut out.0) {
            for (middle, left) in row {
                for (column, right) in &other.0[*middle] {
                    *out.entry(*column).or_insert_with(|| Float::new(bits)) += left * right;
                }
            }
        }
        out
    }

    fn subtract(&mut self, other: &Self) {
        for (row, other) in self.0.iter_mut().zip(&other.0) {
            for (column, value) in other {
                let own = row
                    .entry(*column)
                    .or_insert_with(|| Float::new(value.prec()));
                *own -= value;
            }
        }
    }
}

/// From `t = 2 x - 1` to `x`.
fn places(zeros: Vec<Complex>) -> Vec<(Rational, Rational)> {
    let number = |part: Float| part.to_rational().unwrap_or_default();
    let place = |zero: Complex| {
        let (re, im) = zero.into_real_imag();
        ((number(re) + 1u32) / 2u32, number(im) / 2u32)
    };
    zeros.into_iter().map(place).collect()
}

/// Points for a fit: number `index` of `count`, moved by `shift` small steps.
///
/// `t = 2 x - 1` is the tangent of half an angle, and the angles are spread evenly over the circle. So the
/// points cover the whole line, as the zeros do. Points on the way only, from 0 to 1, lose
/// about twice as many bits.
pub(super) fn point(index: usize, count: usize, shift: u32) -> Rational {
    let angle = std::f64::consts::PI * (index as f64 + 0.37) / count as f64;
    let place = (angle.tan() * f64::from(PRIME)).round() as i64;
    Rational::from((
        place + i64::from(PRIME) + 2 * i64::from(shift),
        2 * u64::from(PRIME),
    ))
}

/// Find the denominator of degree `d`, with a numerator of degree `n`, as powers of `t = 2 x - 1`.
/// `None` if the values do not belong to such a quotient, belong to one of lower
/// degrees too, or need more bits for the decision.
///
/// On the circle, `w = (1 + i t) / (1 - i t)`, the value is a quotient with the same degrees times
/// `(1 + w)^(d - n)`. Without this power `D(w) f(w)` is a polynomial of degree `n`, so that its
/// divided differences with more than `n + 1` points vanish. Each gives one equation for the
/// coefficients of `D(w)`.
fn fit(
    points: &[Rational],
    values: &[Float],
    (n, degree): (usize, usize),
    bits: u32,
) -> Option<Vec<Float>> {
    let long = bits + 64;
    let larger = |a: &Complex, b: &Complex| a.cmp_abs(b) == Some(std::cmp::Ordering::Greater);
    let circle = |x: &Rational| {
        let t = Float::with_val(long, Rational::from(x * 2u32) - 1u32);
        let above = Complex::with_val(long, (1, t));
        let below = above.clone().conj();
        above / below
    };
    let places: Vec<Complex> = points.iter().map(circle).collect();
    let mut terms = vec![];
    for (i, (w, value)) in places.iter().zip(values).enumerate() {
        let mut product = Complex::with_val(long, 1);
        for (_, other) in places.iter().enumerate().filter(|(j, _)| *j != i) {
            product *= Complex::with_val(long, w - other);
        }
        let power = Complex::with_val(long, w + 1u32).pow(n as i32 - degree as i32);
        terms.push(power * value / product);
    }
    let rows = points.len() - 1 - n;
    // Below this they all vanish, but for rounding.
    let size = |c: &Complex| Float::with_val(64, c.abs_ref());
    let small = |size: Float| Complex::with_val(64, size >> (bits / 8 * 5));
    let largest = terms.iter().map(size);
    let nothing = small(largest.fold(Float::new(64), |a, b| a.max(&b)));
    let mut least = None;
    let mut moments = vec![];
    for _ in 0..rows + degree {
        moments.push(Complex::with_val(long, Complex::sum(terms.iter())));
        for (term, x) in terms.iter_mut().zip(&places) {
            *term *= x;
        }
    }
    let mut matrix: Vec<Vec<Complex>> = (0..rows)
        .map(|row| moments[row..=row + degree].to_vec())
        .collect();
    let mut columns: Vec<usize> = (0..=degree).collect();
    for done in 0..=degree {
        let mut best = (done, done);
        for (r, row) in matrix.iter().enumerate().skip(done) {
            for (c, value) in row.iter().enumerate().skip(done) {
                if larger(value, &matrix[best.0][best.1]) {
                    best = (r, c);
                }
            }
        }
        let pivot = matrix[best.0][best.1].clone();
        let zero = !larger(&pivot, least.as_ref().unwrap_or(&nothing));
        least.get_or_insert_with(|| small(size(&pivot)));
        match (done == degree, zero) {
            (true, false) | (false, true) => return None,
            (true, true) => break,
            (false, false) => {}
        }
        matrix.swap(done, best.0);
        matrix.iter_mut().for_each(|row| row.swap(done, best.1));
        columns.swap(done, best.1);
        let own = matrix[done].clone();
        for (_, row) in matrix.iter_mut().enumerate().filter(|(r, _)| *r != done) {
            let factor = (&row[done] / &pivot).complete((long, long));
            for (value, own) in row.iter_mut().zip(&own).skip(done) {
                *value -= &factor * own;
            }
        }
    }
    let mut circle = vec![Complex::with_val(long, 1); degree + 1];
    for row in 0..degree {
        circle[columns[row]] = -(&matrix[row][degree] / &matrix[row][row]).complete((long, long));
    }
    on_the_line(&circle, bits)
}

/// The polynomial `(1 - i t)^d D((1 + i t) / (1 - i t))`, which is real but for a factor.
fn on_the_line(circle: &[Complex], bits: u32) -> Option<Vec<Float>> {
    let long = bits + 64;
    let degree = circle.len() - 1;
    // Times `1 + sign i t`.
    let times = |polynomial: &mut Vec<Complex>, sign: i32| {
        polynomial.push(Complex::new(long));
        for power in (1..polynomial.len()).rev() {
            let lower = polynomial[power - 1].clone().mul_i(sign < 0);
            polynomial[power] += lower;
        }
    };
    let mut sum = vec![Complex::with_val(long, &circle[degree])];
    let mut below = vec![Complex::with_val(long, 1)];
    for coefficient in circle[..degree].iter().rev() {
        times(&mut sum, 1);
        times(&mut below, -1);
        for (sum, below) in sum.iter_mut().zip(&below) {
            *sum += Complex::with_val(long, below * coefficient);
        }
    }
    let size = |c: &Complex| Float::with_val(64, c.abs_ref());
    let largest = sum
        .iter()
        .max_by(|a, b| size(a).total_cmp(&size(b)))?
        .clone();
    let real = |c: Complex| {
        let (real, imaginary) = (c / &largest).into_real_imag();
        let good = imaginary.get_exp().is_none_or(|e| e < -(bits as i32 / 4));
        good.then_some(real)
    };
    sum.into_iter().map(real).collect()
}

/// All zeros of a real polynomial, lowest power first, by the iteration of Aberth, as often as
/// they are there. `None` if they did not converge.
fn roots(polynomial: &[Float], bits: u32) -> Option<Vec<Complex>> {
    let long = bits + 64;
    let degree = polynomial.len() - 1;
    let last = &polynomial[degree];
    if last.is_zero() {
        return None;
    }
    let monic: Vec<Float> = polynomial[..=degree]
        .iter()
        .map(|c| (c / last).complete(long))
        .collect();
    let mut zeros: Vec<Complex> = (0..degree)
        .map(|k| {
            let angle = (2.0 * std::f64::consts::PI * k as f64 + 0.7) / degree as f64;
            Complex::with_val(long, (1.1 * angle.cos(), 1.1 * angle.sin()))
        })
        .collect();
    let small = |change: &Complex, zero: &Complex| {
        let size = |z: &Complex| z.real().get_exp().max(z.imag().get_exp());
        let goal = size(zero).unwrap_or(0).max(0) - bits as i32 / 4;
        size(change).is_none_or(|size| size < goal)
    };
    let mut settled = false;
    for _ in 0..STEPS {
        settled = true;
        for k in 0..degree {
            let z = zeros[k].clone();
            let mut value = Complex::with_val(long, 1);
            let mut slope = Complex::new(long);
            for c in monic[..degree].iter().rev() {
                slope = slope * &z + &value;
                value = value * &z + c;
            }
            if value.is_zero() {
                continue;
            }
            // Newton's step is the inverse of this; the others push away.
            let mut over = slope / value;
            for (_, other) in zeros.iter().enumerate().filter(|(j, _)| *j != k) {
                let mut apart = Complex::with_val(long, &z - other);
                if apart.is_zero() {
                    apart = Complex::with_val(long, 1) >> (bits / 2);
                }
                over -= apart.recip();
            }
            if over.is_zero() {
                settled = false;
                continue;
            }
            let change = over.recip();
            settled &= small(&change, &z);
            zeros[k] = z - change;
        }
        if settled {
            break;
        }
    }
    // The product has to be the polynomial: then no zero is missing or there twice.
    let mut product = vec![Complex::with_val(long, 1)];
    for zero in &zeros {
        product.insert(0, Complex::new(long));
        for power in 0..product.len() - 1 {
            let change = Complex::with_val(long, &product[power + 1] * zero);
            product[power] -= change;
        }
    }
    let size = monic
        .iter()
        .map(Float::get_exp)
        .max()
        .flatten()
        .unwrap_or(0);
    let same = product.iter().zip(&monic).all(|(a, b)| {
        let rest = Complex::with_val(64, a - b);
        let size_of = rest.real().get_exp().max(rest.imag().get_exp());
        size_of.is_none_or(|rest| rest < size - bits as i32 / 5)
    });
    if !settled || !same {
        return None;
    }
    Some(zeros)
}

/// The `different` zeros among those of a real polynomial, in conjugate pairs or real.
///
/// Zeros that are there more than once come out a little apart. The closest ones are joined until
/// their number is right. The others have to be much farther from each other, and farther than
/// numbers of this length tell safely. If not, two different zeros can be too close: `None`.
fn told_apart(zeros: &[Complex], different: usize, bits: u32) -> Option<Vec<Complex>> {
    let length = |z: &Complex| Float::with_val(64, z.abs_ref());
    let apart = |a: &Complex, b: &Complex| {
        let size = length(a).max(&length(b)) + 1u32;
        length(&Complex::with_val(a.prec(), a - b)) / size
    };
    let mut pairs = vec![];
    for (i, a) in zeros.iter().enumerate() {
        pairs.extend((0..i).map(|j| (apart(a, &zeros[j]), i, j)));
    }
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut group: Vec<usize> = (0..zeros.len()).collect();
    let mut left = zeros.len().checked_sub(different)?;
    let (mut inside, mut between) = (Float::new(64), None);
    for (distance, i, j) in pairs {
        let (one, other) = (group[i], group[j]);
        if one == other {
            continue;
        }
        if left == 0 {
            between = Some(distance);
            break;
        }
        group
            .iter_mut()
            .filter(|g| **g == one)
            .for_each(|g| *g = other);
        (inside, left) = (distance, left - 1);
    }
    let least = (Float::with_val(64, 1) >> (bits / 5)).max(&(inside << 20));
    if left > 0 || between.is_some_and(|between| between < least) {
        return None;
    }
    let mut middles = vec![];
    for own in 0..zeros.len() {
        let members = zeros.iter().zip(&group).filter(|(_, g)| **g == own);
        let members: Vec<&Complex> = members.map(|(z, _)| z).collect();
        if let Some(first) = members.first() {
            let sum = Complex::with_val(first.prec(), Complex::sum(members.iter().copied()));
            middles.push(sum / members.len() as u32);
        }
    }
    let partner = |z: &Complex| {
        let conjugate = z.clone().conj();
        let all = middles.iter().map(|other| apart(other, &conjugate));
        let all = all.enumerate();
        all.min_by(|a, b| a.1.total_cmp(&b.1))
            .map(|(index, _)| index)
    };
    let partners: Vec<usize> = middles.iter().map(partner).collect::<Option<_>>()?;
    let mut out = vec![];
    for (index, &partner) in partners.iter().enumerate() {
        if partners[partner] != index {
            return None;
        }
        let zero = &middles[index];
        if partner == index {
            out.push(Complex::with_val(zero.prec(), zero.real()));
        } else if partner > index {
            out.extend([zero.clone().conj(), zero.clone()]);
        }
    }
    Some(out)
}

/// Whether two places are closer than `2^-bits` in both parts, relative to their size outside
/// of the unit circle.
fn near(a: &(Rational, Rational), b: &(Rational, Rational), bits: u32) -> bool {
    let size = Rational::from(a.0.abs_ref()) + Rational::from(a.1.abs_ref()) + 1u32;
    let limit = size >> bits;
    let close = |a: &Rational, b: &Rational| Rational::from(a - b).abs() < limit;
    close(&a.0, &b.0) && close(&a.1, &b.1)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Values of `1 + weight / ((t - a)^2 + b^2)` with more poles far away.
    fn values(points: &[Rational], a: f64, b: f64, weight: f64, bits: u32) -> Vec<Float> {
        let number = |value: f64| Float::with_val(bits, value);
        let of = |x: &Rational| {
            let t = Float::with_val(bits, Rational::from(x * 2u32) - 1u32);
            let near = (t.clone() - a).square() + number(b).square();
            let far = (t.clone() + 3u32) * (t.clone() - 2.5f64);
            number(1.0) + number(weight) / near + t / far
        };
        points.iter().map(of).collect()
    }

    #[test]
    fn a_pole_of_any_weight_is_found_since_the_degree_is_known() {
        let bits = 560;
        let points: Vec<Rational> = (0..4 + 4 + 1 + TESTS).map(|i| point(i, 13, 0)).collect();
        let pairs = [
            (0.3, 1.0),
            (1e-3, 1e-20),
            (1e-9, 1e-30),
            (1e-15, 1e-40),
            (1e-30, 1.0),
        ];
        for (distance, weight) in pairs {
            let values = values(&points, 0.25, distance, weight, bits);
            let below = fit(&points, &values, (4, 4), bits).unwrap();
            let zeros = told_apart(&roots(&below, bits).unwrap(), 4, bits).unwrap();
            assert_eq!(zeros.len(), 4, "{distance}");
            let near = |z: &&Complex| (z.real().to_f64() - 0.25).abs() < 1e-12;
            let pair: Vec<f64> = zeros
                .iter()
                .filter(near)
                .map(|z| z.imag().to_f64())
                .collect();
            assert_eq!(pair.len(), 2);
            assert!(
                pair.iter().all(|y| (y.abs() / distance - 1.0).abs() < 1e-6),
                "{pair:?}"
            );
        }
    }

    #[test]
    fn a_wrong_degree_is_no_answer() {
        let bits = 560;
        let points: Vec<Rational> = (0..13).map(|i| point(i, 13, 0)).collect();
        let values = values(&points, 0.25, 0.1, 1.0, bits);
        // Too low: no quotient fits. Too high: many do, as if a zero had cancelled.
        assert!(fit(&points, &values, (4, 3), bits).is_none());
        assert!(fit(&points, &values, (3, 4), bits).is_none());
        assert!(fit(&points, &values, (5, 5), bits).is_none());
        let polynomial: Vec<Float> = points
            .iter()
            .map(|x| Float::with_val(bits, x).square())
            .collect();
        assert!(fit(&points, &polynomial, (2, 0), bits).is_some());
        assert!(fit(&points, &polynomial, (1, 0), bits).is_none());
        assert!(fit(&points, &polynomial, (3, 1), bits).is_none());
    }

    #[test]
    fn the_number_of_different_zeros_decides() {
        // (t^2 + 1/4)^2 (t - 1/2)
        let c = [-0.03125, 0.0625, -0.25, 0.5, -0.5, 1.0];
        let c: Vec<Float> = c.iter().map(|c| Float::with_val(600, c)).collect();
        let zeros = told_apart(&roots(&c, 560).unwrap(), 3, 560).unwrap();
        let size = |z: &Complex| Float::with_val(53, z.abs_ref()).to_f64();
        assert!(zeros.iter().all(|z| (size(z) - 0.5).abs() < 1e-15));
        assert_eq!(zeros.iter().filter(|z| z.imag().is_zero()).count(), 1);
        // (t^2 + d^2) (t - 1/2): a pair next to the real line is no double zero.
        for (power, found) in [(90, true), (150, false)] {
            let square: Float = Float::with_val(600, 1) >> (2 * power);
            let half = Float::with_val(600, 0.5);
            let last = Float::with_val(600, 1);
            let c = [-square.clone() / 2u32, square, -half, last];
            let zeros = told_apart(&roots(&c, 560).unwrap(), 3, 560);
            assert_eq!(zeros.is_some(), found);
            let pair = zeros.into_iter().flatten().filter(|z| !z.imag().is_zero());
            assert_eq!(pair.count(), if found { 2 } else { 0 });
        }
    }
}
