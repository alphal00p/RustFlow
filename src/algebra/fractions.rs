//! Exact rational functions of at most one symbol with rational coefficients.
//!
//! For such a function the atom `f.together().cancel()` depends only on the
//! function: `together` writes the numerator over the fully factored common
//! denominator and `cancel` removes the common factors. Matrix products whose
//! every result is normalized this way can therefore run on Symbolica's
//! normalized fractions, and write only their results as atoms, instead of
//! converting each intermediate sum and product between atoms and
//! polynomials. Entries with another symbol, a function, or a non-rational
//! coefficient keep the arithmetic on atoms.
use std::sync::Arc;
use symbolica::prelude::*;

#[cfg(test)]
#[path = "fraction_tests.rs"]
mod tests;

// 32-bit exponents: a power beyond the exponent type panics in Symbolica,
// and Fuchsian shearing alone allows powers up to 10000.
pub(crate) type Fraction = RationalPolynomial<IntegerRing, u32>;

/// The rational functions of one symbol (or of none) with rational
/// coefficients, all with the same variable list.
pub(crate) struct Fractions {
    variables: Arc<Vec<PolyVariable>>,
    field: RationalPolynomialField<IntegerRing, u32>,
}

impl Fractions {
    /// The common domain of every entry of `matrices`, if they have at most
    /// one symbol among them. Whether each entry is a rational function with
    /// rational coefficients is decided when it is read.
    pub(crate) fn of(matrices: &[&[Vec<Atom>]]) -> Option<Self> {
        let symbol = Self::symbol(matrices, None)?;
        Some(Self::new(symbol.map(PolyVariable::Symbol).into_iter().collect()))
    }

    /// The domain of the symbol `x`, if no entry has another symbol.
    pub(crate) fn of_symbol(matrices: &[&[Vec<Atom>]], x: Symbol) -> Option<Self> {
        Self::symbol(matrices, Some(x))?;
        Some(Self::new(vec![PolyVariable::Symbol(x)]))
    }

    /// The domain of the symbol `x`, if `a` has no other symbol.
    pub(crate) fn of_entry(a: &Atom, x: Symbol) -> Option<Self> {
        a.get_all_symbols(true)
            .into_iter()
            .all(|symbol| symbol == x)
            .then(|| Self::new(vec![PolyVariable::Symbol(x)]))
    }

    /// The order of `f` at zero of the domain's symbol, the exponent of its
    /// lowest Laurent term: the lowest power of the numerator less that of
    /// the denominator. None for zero.
    pub(crate) fn order_at_zero(f: &Fraction) -> Option<i64> {
        fn lowest(p: &symbolica::poly::polynomial::MultivariatePolynomial<IntegerRing, u32>) -> Option<i64> {
            p.exponents_iter()
                .map(|e| e.first().map_or(0, |&e| i64::from(e)))
                .min()
        }
        Some(lowest(&f.numerator)? - lowest(&f.denominator)?)
    }

    /// The only symbol of the entries, starting from `known`, if any.
    fn symbol(matrices: &[&[Vec<Atom>]], mut known: Option<Symbol>) -> Option<Option<Symbol>> {
        for entry in matrices.iter().flat_map(|matrix| matrix.iter().flatten()) {
            if let AtomView::Num(_) = entry.as_view() {
                continue;
            }
            for found in entry.get_all_symbols(true) {
                match known {
                    None => known = Some(found),
                    Some(symbol) if symbol == found => {}
                    Some(_) => return None,
                }
            }
        }
        Some(known)
    }

    fn new(variables: Vec<PolyVariable>) -> Self {
        Self {
            variables: Arc::new(variables),
            field: RationalPolynomialField::new(Z),
        }
    }

    pub(crate) fn zero(&self) -> Fraction {
        Fraction::new(&Z, self.variables.clone())
    }

    pub(crate) fn one(&self) -> Fraction {
        let zero = self.zero();
        Fraction {
            numerator: zero.denominator.clone(),
            denominator: zero.denominator,
        }
    }

    /// The fraction of `a`, if it is a rational function of the domain's
    /// symbol with rational coefficients: a non-real coefficient fails to
    /// convert, and any other symbol, function or non-integer power would
    /// add a variable.
    pub(crate) fn read(&self, a: &Atom) -> Option<Fraction> {
        let fraction: Fraction = a
            .try_to_rational_polynomial(&Q, &Z, Some(self.variables.clone()))
            .ok()?;
        (fraction.numerator.variables() == &self.variables
            && fraction.denominator.variables() == &self.variables)
            .then_some(fraction)
    }

    pub(crate) fn read_matrix(&self, a: &[Vec<Atom>]) -> Option<Vec<Vec<Fraction>>> {
        a.iter()
            .map(|row| row.iter().map(|entry| self.read(entry)).collect())
            .collect()
    }

    /// The normalized atom `f.together().cancel()` of the function `f`. A
    /// constant is written as its number, which `together` and `cancel`
    /// leave as it is.
    pub(crate) fn write(f: &Fraction) -> Atom {
        if f.is_constant() {
            return f.to_expression();
        }
        f.to_expression().together().cancel()
    }

    pub(crate) fn write_matrix(a: &[Vec<Fraction>]) -> Vec<Vec<Atom>> {
        a.iter()
            .map(|row| row.iter().map(Self::write).collect())
            .collect()
    }

    pub(crate) fn sub(&self, a: &Fraction, b: &Fraction) -> Fraction {
        self.field.sub(a, b)
    }

    #[cfg(test)]
    pub(crate) fn add(&self, a: &Fraction, b: &Fraction) -> Fraction {
        self.field.add(a, b)
    }

    pub(crate) fn mul(&self, a: &Fraction, b: &Fraction) -> Fraction {
        self.field.mul(a, b)
    }

    /// `sum += a * b`.
    pub(crate) fn add_mul_assign(&self, sum: &mut Fraction, a: &Fraction, b: &Fraction) {
        self.field.add_mul_assign(sum, a, b);
    }

    /// The exact derivative in the domain's symbol; zero without one.
    pub(crate) fn derivative(&self, a: &Fraction) -> Fraction {
        if self.variables.is_empty() {
            self.zero()
        } else {
            a.derivative(0)
        }
    }

    /// The exact product, skipping exact zeros.
    pub(crate) fn matmul(&self, a: &[Vec<Fraction>], b: &[Vec<Fraction>]) -> Vec<Vec<Fraction>> {
        let columns = b.first().map_or(0, Vec::len);
        a.iter()
            .map(|row| {
                let mut out = vec![self.zero(); columns];
                for (left, right) in row.iter().zip(b) {
                    if left.is_zero() {
                        continue;
                    }
                    for (sum, value) in out.iter_mut().zip(right) {
                        if !value.is_zero() {
                            self.field.add_mul_assign(sum, left, value);
                        }
                    }
                }
                out
            })
            .collect()
    }

    /// The exact determinant (fraction-free elimination), or None if `a` is
    /// not square.
    pub(crate) fn determinant(&self, a: Vec<Vec<Fraction>>) -> Option<Fraction> {
        symbolica::tensors::matrix::Matrix::from_nested_vec(a, self.field.clone())
            .ok()?
            .det()
            .ok()
    }

    /// The exact inverse by Gauss-Jordan elimination, or None if `a` is
    /// singular. Only its values matter: a caller writes atoms only for
    /// normalized products of it.
    pub(crate) fn inverse(&self, mut a: Vec<Vec<Fraction>>) -> Option<Vec<Vec<Fraction>>> {
        let n = a.len();
        let mut inverse = (0..n)
            .map(|i| {
                (0..n)
                    .map(|j| if i == j { self.one() } else { self.zero() })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        for column in 0..n {
            let pivot = (column..n).find(|&row| !a[row][column].is_zero())?;
            a.swap(column, pivot);
            inverse.swap(column, pivot);
            let scale = self.field.inv(&a[column][column]);
            for value in a[column].iter_mut().skip(column) {
                if !value.is_zero() {
                    *value = self.field.mul(&*value, &scale);
                }
            }
            for value in &mut inverse[column] {
                if !value.is_zero() {
                    *value = self.field.mul(&*value, &scale);
                }
            }
            let (pivot_row, pivot_inverse) = (a[column].clone(), inverse[column].clone());
            for row in 0..n {
                if row == column || a[row][column].is_zero() {
                    continue;
                }
                let factor = a[row][column].clone();
                for (value, pivot) in a[row].iter_mut().zip(&pivot_row).skip(column) {
                    if !pivot.is_zero() {
                        self.field.sub_mul_assign(value, &factor, pivot);
                    }
                }
                for (value, pivot) in inverse[row].iter_mut().zip(&pivot_inverse) {
                    if !pivot.is_zero() {
                        self.field.sub_mul_assign(value, &factor, pivot);
                    }
                }
            }
        }
        Some(inverse)
    }
}

#[cfg(test)]
#[path = "fraction_adversarial_tests.rs"]
mod adversarial_tests;
