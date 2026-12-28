//! Whether all solutions of `dy/dx = A(x) y` are regular at a zero of a denominator.
//!
//! With the variable `s`, zero at the zero `z` of a denominator, and a simple pole there,
//!
//! ```text
//! s dy/ds = B(s) y,    B = B_0 + B_1 s + B_2 s^2 + ...
//! ```
//!
//! A regular solution `y_0 + y_1 s + ...` obeys, for every order `k`,
//!
//! ```text
//! (k - B_0) y_k = B_1 y_(k-1) + ... + B_k y_0.
//! ```
//!
//! Each of these systems leaves some numbers free and puts conditions on those that are free
//! already. If all conditions hold and the free numbers add up to the number of functions,
//! every solution is regular, however large the matrix is on the way past the zero and
//! however it mixes the functions. The points of a cell then see all that happens there.
use rug::{Complex, Float};

/// Highest power of the small denominator in a solution.
pub(super) const POWERS: usize = 4;
/// Precision of bounds.
const BOUND: u32 = 53;

/// `B` at a zero: its first [`POWERS`]` + 1` orders.
pub(super) struct Expansion<'a> {
    pub(super) dimension: usize,
    /// Row and column of every entry.
    pub(super) entries: &'a [(u32, u32)],
    /// `[order][entry]`, for functions in units of their sizes.
    pub(super) orders: Vec<Vec<Complex>>,
    /// What the places of the check do not have of the polynomial, and what the errors of
    /// the samples explain of it, both as large as they can be at the zero.
    pub(super) misfit: Float,
    pub(super) rounding: Float,
    /// Whether the misfit is small next to every entry: the pole is simple, and no other
    /// zero is so close that the polynomial does not hold.
    pub(super) simple: bool,
}

#[derive(Debug, PartialEq)]
pub(super) enum Solutions {
    /// All are regular. The highest power of the small denominator in one of them, and a
    /// bound of what is left in the conditions, for functions in units of their sizes.
    Regular { power: usize, left: Float },
    /// One of them is singular, or it cannot be told.
    Unknown,
}

pub(super) fn modulus(value: &Complex) -> Float {
    Float::with_val(BOUND, value.abs_ref())
}

/// A dense matrix by rows.
struct Dense {
    columns: usize,
    values: Vec<Complex>,
}

impl Dense {
    fn new(rows: usize, columns: usize, bits: u32) -> Self {
        Self {
            columns,
            values: vec![Complex::new(bits); rows * columns],
        }
    }

    fn at(&self, row: usize, column: usize) -> &Complex {
        &self.values[row * self.columns + column]
    }

    fn at_mut(&mut self, row: usize, column: usize) -> &mut Complex {
        &mut self.values[row * self.columns + column]
    }

    fn largest(&self) -> Float {
        let start = Float::new(BOUND);
        self.values
            .iter()
            .map(modulus)
            .fold(start, |a, b| a.max(&b))
    }

    /// `row += factor * other` for two rows, from a column on.
    fn add_row(&mut self, row: usize, factor: &Complex, other: usize) {
        for column in 0..self.columns {
            let change = Complex::with_val(factor.prec(), factor * self.at(other, column));
            *self.at_mut(row, column) += change;
        }
    }

    fn divide_row(&mut self, row: usize, by: &Complex) {
        for column in 0..self.columns {
            *self.at_mut(row, column) /= by;
        }
    }
}

impl Expansion<'_> {
    pub(super) fn solutions(&self) -> Solutions {
        let n = self.dimension;
        let Some(first) = self.orders[0].first() else {
            return Solutions::Regular {
                power: 0,
                left: Float::new(BOUND),
            };
        };
        let bits = first.prec().0;
        let one = Float::with_val(BOUND, 1);
        let size = self.orders.iter().flatten().map(modulus);
        let size = size.fold(one, |a, b| a.max(&b));
        // Below the first number a pivot is zero, above the second one it is not. Between
        // them nothing can be said.
        let error = self.misfit.clone().max(&self.rounding);
        let noise = Float::with_val(BOUND, &error * 1000u32) * &size;
        let sure = error.sqrt() * &size;
        if !size.is_finite() || noise >= sure {
            return Solutions::Unknown;
        }
        // The functions whose equations have a pole.
        let mut place = vec![None; n];
        for (value, &(row, _)) in self.orders[0].iter().zip(self.entries) {
            if modulus(value) > noise {
                place[row as usize] = Some(0);
            }
        }
        let singular = (0..n).filter(|&i| place[i].is_some()).collect::<Vec<_>>();
        for (index, &function) in singular.iter().enumerate() {
            place[function] = Some(index);
        }
        // `y_k` by function and free number.
        let mut known = Vec::<Dense>::new();
        let mut free = 0;
        let mut left = Float::new(BOUND);
        let mut allowed = noise.clone();
        for order in 0..=POWERS {
            let mut right = Dense::new(n, free, bits);
            for (lower, y) in known.iter().enumerate() {
                for (value, &(row, column)) in self.orders[order - lower].iter().zip(self.entries) {
                    for number in 0..y.columns {
                        let change = Complex::with_val(bits, value * y.at(column as usize, number));
                        *right.at_mut(row as usize, number) += change;
                    }
                }
            }
            // Without a pole `k y_k` is known; for `k = 0` this leaves `y_0` free.
            let columns = if order == 0 {
                (0..n).collect::<Vec<_>>()
            } else {
                for function in (0..n).filter(|&i| place[i].is_none()) {
                    for number in 0..free {
                        *right.at_mut(function, number) /= order as u32;
                    }
                }
                singular.clone()
            };
            let mut column_of = vec![None; n];
            for (index, &function) in columns.iter().enumerate() {
                column_of[function] = Some(index);
            }
            let mut matrix = Dense::new(singular.len(), columns.len(), bits);
            let mut rest = Dense::new(singular.len(), free, bits);
            for (row, &function) in singular.iter().enumerate() {
                if let Some(column) = column_of[function] {
                    *matrix.at_mut(row, column) += order as u32;
                }
                for number in 0..free {
                    *rest.at_mut(row, number) = right.at(function, number).clone();
                }
            }
            for (value, &(row, column)) in self.orders[0].iter().zip(self.entries) {
                let (Some(row), column) = (place[row as usize], column as usize) else {
                    continue;
                };
                if let Some(column) = column_of[column] {
                    *matrix.at_mut(row, column) -= value;
                } else {
                    for number in 0..free {
                        let change = Complex::with_val(bits, value * right.at(column, number));
                        *rest.at_mut(row, number) += change;
                    }
                }
            }
            let Some(pivots) = eliminate(&mut matrix, &mut rest, &noise, &sure) else {
                return Solutions::Unknown;
            };
            // What the other rows leave are conditions on the free numbers.
            let grown = known.iter().map(Dense::largest);
            let grown = grown.fold(Float::with_val(BOUND, 1), |a, b| a.max(&b));
            allowed *= &size;
            let bound = Float::with_val(BOUND, &allowed * &grown);
            for row in (0..singular.len()).filter(|row| !pivots.iter().any(|p| p.0 == *row)) {
                for number in 0..free {
                    if modulus(rest.at(row, number)) > bound {
                        return Solutions::Unknown;
                    }
                }
            }
            left = left.max(&bound);
            let new = (0..columns.len()).filter(|c| !pivots.iter().any(|p| p.1 == *c));
            let new = new.collect::<Vec<_>>();
            if free + new.len() > n {
                return Solutions::Unknown;
            }
            let mut y = Dense::new(n, free + new.len(), bits);
            for function in (0..n).filter(|&i| column_of[i].is_none()) {
                for number in 0..free {
                    *y.at_mut(function, number) = right.at(function, number).clone();
                }
            }
            for &(row, column) in &pivots {
                let function = columns[column];
                for number in 0..free {
                    *y.at_mut(function, number) = rest.at(row, number).clone();
                }
                for (number, &other) in new.iter().enumerate() {
                    *y.at_mut(function, free + number) =
                        Complex::with_val(bits, -matrix.at(row, other));
                }
            }
            for (number, &column) in new.iter().enumerate() {
                *y.at_mut(columns[column], free + number) = Complex::with_val(bits, 1);
            }
            free += new.len();
            known.push(y);
            if free == n {
                return Solutions::Regular { power: order, left };
            }
        }
        Solutions::Unknown
    }

    /// The highest power of the small denominator in a solution of a block of functions alone,
    /// zero if one of them is not regular. `inside` are the row, the column and the number of
    /// the entries of the block.
    pub(super) fn power_of(&self, dimension: usize, inside: &[(usize, usize, usize)]) -> usize {
        let entries = inside
            .iter()
            .map(|&(row, column, _)| (row as u32, column as u32));
        let entries = entries.collect::<Vec<_>>();
        let of_order = |values: &Vec<Complex>| {
            let values = inside.iter().map(|&(.., entry)| values[entry].clone());
            values.collect()
        };
        let alone = Expansion {
            dimension,
            entries: &entries,
            orders: self.orders.iter().map(of_order).collect(),
            misfit: self.misfit.clone(),
            rounding: self.rounding.clone(),
            simple: self.simple,
        };
        match alone.solutions() {
            Solutions::Regular { power, .. } => power,
            Solutions::Unknown => 0,
        }
    }
}

/// Gauss and Jordan's elimination with the largest pivots: row and column of each, or
/// `None` if one of them is neither safely zero nor safely something else.
fn eliminate(
    matrix: &mut Dense,
    right: &mut Dense,
    noise: &Float,
    sure: &Float,
) -> Option<Vec<(usize, usize)>> {
    let mut pivots = Vec::<(usize, usize)>::new();
    let rows = if matrix.columns == 0 {
        0
    } else {
        matrix.values.len() / matrix.columns
    };
    while pivots.len() < rows.min(matrix.columns) {
        let mut best: Option<(Float, usize, usize)> = None;
        for row in (0..rows).filter(|row| !pivots.iter().any(|p| p.0 == *row)) {
            for column in (0..matrix.columns).filter(|c| !pivots.iter().any(|p| p.1 == *c)) {
                let size = modulus(matrix.at(row, column));
                if best.as_ref().is_none_or(|best| size > best.0) {
                    best = Some((size, row, column));
                }
            }
        }
        let (size, row, column) = best?;
        if size <= *noise {
            break;
        } else if size <= *sure {
            return None;
        }
        let pivot = matrix.at(row, column).clone();
        matrix.divide_row(row, &pivot);
        right.divide_row(row, &pivot);
        for other in (0..rows).filter(|other| *other != row) {
            let factor = Complex::with_val(pivot.prec(), -matrix.at(other, column));
            if !factor.is_zero() {
                matrix.add_row(other, &factor, row);
                right.add_row(other, &factor, row);
            }
        }
        pivots.push((row, column));
    }
    Some(pivots)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The solutions of `s y' = B(s) y` with `B` given as `(order, row, column, value)`, and
    /// with errors of `10^-misfit`.
    fn solutions(dimension: usize, terms: &[(usize, u32, u32, f64)], misfit: i32) -> Solutions {
        let n = dimension as u32;
        let entries = (0..n).flat_map(|row| (0..n).map(move |column| (row, column)));
        let entries = entries.collect::<Vec<_>>();
        let mut orders = vec![vec![Complex::new(400); entries.len()]; POWERS + 1];
        for &(order, row, column, value) in terms {
            orders[order][(row * n + column) as usize] += value;
        }
        let power = Float::with_val(BOUND, -misfit);
        Expansion {
            dimension,
            entries: &entries,
            orders,
            misfit: power.exp10(),
            rounding: Float::new(BOUND),
            simple: true,
        }
        .solutions()
    }

    fn power(dimension: usize, terms: &[(usize, u32, u32, f64)]) -> Option<usize> {
        match solutions(dimension, terms, 40) {
            Solutions::Regular { power, left } => {
                // It starts at `10^-37` and grows by the size of the matrix, at most 84
                // here, with every order.
                assert!(left < 1e-25, "{left}");
                Some(power)
            }
            Solutions::Unknown => None,
        }
    }

    #[test]
    fn powers_up_to_the_fourth_are_regular() {
        // y = S diag(s^p, 1) c with S = ((1, 2), (3, 7)).
        for p in 0..=5 {
            let mixed = [(0, 0, 7.0), (0, 1, -2.0), (1, 0, 21.0), (1, 1, -6.0)];
            let mixed = mixed.map(|(row, column, value)| (0, row, column, p as f64 * value));
            assert_eq!(power(2, &mixed), (p <= POWERS).then_some(p), "power {p}");
        }
        // Three of them at once: diag(s, s^3, s^4).
        let three = [(0, 0, 0, 1.0), (0, 1, 1, 3.0), (0, 2, 2, 4.0)];
        assert_eq!(power(3, &three), Some(4));
    }

    #[test]
    fn other_powers_and_logarithms_are_not() {
        for exponent in [0.5, -1.0, -2.0, 1.5, 3.0 + 1e-6] {
            assert_eq!(power(1, &[(0, 0, 0, exponent)]), None, "s^{exponent}");
        }
        // y1 = log s.
        assert_eq!(power(2, &[(0, 0, 1, 1.0)]), None);
        // y1 = s log s, although the lowest order is that of y1 = s.
        assert_eq!(power(2, &[(0, 0, 0, 1.0), (1, 0, 1, 1.0)]), None);
        // y1 = s + s^2.
        assert_eq!(power(2, &[(0, 0, 0, 1.0), (2, 0, 1, 1.0)]), Some(1));
        // y1 = s^2 log s from y2 = s, and y1 = -s + c s^2 from y2 = 1.
        let from_first = [(0, 0, 0, 2.0), (0, 1, 1, 1.0), (1, 0, 1, 1.0)];
        assert_eq!(power(2, &from_first), None);
        assert_eq!(power(2, &[(0, 0, 0, 2.0), (1, 0, 1, 1.0)]), Some(2));
    }

    #[test]
    fn functions_without_a_pole_enter_the_conditions() {
        // y3 = c + s, and s y1' = 2 y1 + s y3 has s^2 log s, unless a term s^2 y2 takes it.
        let terms = [
            (0, 0, 0, 2.0),
            (1, 0, 2, 1.0),
            (1, 2, 1, 1.0),
            (2, 0, 1, -1.0),
        ];
        assert_eq!(power(3, &terms[..3]), None);
        assert_eq!(power(3, &terms), Some(2));
    }

    #[test]
    fn nothing_is_said_about_pivots_close_to_the_errors() {
        // Errors of 1e-20: above 1e-10 a number is not zero, below 1e-17 it is.
        let kernel = |value| solutions(2, &[(0, 0, 0, 1.0), (0, 0, 1, 1.0), (1, 0, 1, value)], 20);
        assert_eq!(kernel(1e-6), Solutions::Unknown);
        assert!(matches!(kernel(0.0), Solutions::Regular { power: 1, .. }));
        let pivot = |value| solutions(1, &[(0, 0, 0, 1.0), (0, 0, 0, value)], 20);
        assert!(matches!(pivot(1e-19), Solutions::Regular { power: 1, .. }));
        for value in [1e-15, 1e-12, 1e-6] {
            assert_eq!(pivot(value), Solutions::Unknown, "{value}");
        }
        assert_eq!(solutions(1, &[(0, 0, 0, 1.0)], 5), Solutions::Unknown);
    }
}
