//! Exact coefficients: polynomials in the variables and the lane parameter, at
//! residues and on a line.
use super::SystemPolynomial;
use super::record::Residue;
use crate::{Error, Result};
use rug::{Integer, Rational};
use serde::{Deserialize, Serialize};
use symbolica::domains::{
    Field, Ring, RingOps,
    finite_field::{FiniteFieldCore, Zp64},
};
use symbolica::poly::PolyVariable;
use symbolica::prelude::{Atom, AtomCore, Symbol};

/// One term: factor, exponents by variable, exponent of the lane parameter.
#[derive(Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
struct Term {
    #[serde(with = "exact")]
    factor: Rational,
    powers: Vec<(u32, u16)>,
    lane: u16,
}

/// A polynomial with rational coefficients.
#[derive(Clone, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub(crate) struct Coefficient(Vec<Term>);

impl Coefficient {
    pub(crate) fn is_zero(&self) -> bool {
        self.0.is_empty()
    }
}

/// Exact numbers in files, as text.
mod exact {
    use rug::Rational;
    use serde::{Deserialize, Deserializer, Serializer, de::Error};

    pub(super) fn serialize<S: Serializer>(value: &Rational, to: S) -> Result<S::Ok, S::Error> {
        to.serialize_str(&value.to_string_radix(32))
    }

    pub(super) fn deserialize<'d, D: Deserializer<'d>>(from: D) -> Result<Rational, D::Error> {
        let text = String::deserialize(from)?;
        Rational::from_str_radix(&text, 32).map_err(D::Error::custom)
    }
}

/// A rational number modulo the prime of the field; `None` if the prime divides
/// the denominator.
pub(crate) fn residue(field: &Zp64, value: &Rational) -> Option<Residue> {
    let prime = Integer::from(field.get_prime());
    let reduce = |value: &Integer| {
        let value = Integer::from(value.modulo_ref(&prime));
        field.to_element(value.to_u64().expect("a residue has at most 64 bits"))
    };
    let denominator = reduce(value.denom());
    (!field.is_zero(&denominator))
        .then(|| field.mul(reduce(value.numer()), field.inv(&denominator)))
}

fn power(field: &Zp64, base: Residue, exponent: u16) -> Residue {
    (0..exponent).fold(field.one(), |product, _| field.mul(product, base))
}

/// Sums and products of polynomials in one variable, lowest power first.
pub(crate) type Univariate = Vec<Rational>;

fn multiply(a: &Univariate, b: &Univariate) -> Univariate {
    let mut out = vec![Rational::new(); (a.len() + b.len()).saturating_sub(1)];
    for (i, a) in a.iter().enumerate() {
        for (j, b) in b.iter().enumerate() {
            out[i + j] += Rational::from(a * b);
        }
    }
    out
}

fn accumulate(sum: &mut Univariate, scale: &Rational, term: &Univariate) {
    if sum.len() < term.len() {
        sum.resize(term.len(), Rational::new());
    }
    for (sum, term) in sum.iter_mut().zip(term) {
        *sum += Rational::from(scale * term);
    }
}

pub(crate) fn evaluate(polynomial: &Univariate, x: &Rational) -> Rational {
    polynomial
        .iter()
        .rev()
        .fold(Rational::new(), |sum, coefficient| sum * x + coefficient)
}

/// A coefficient on a line: one polynomial for all lanes, or one for each.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub(crate) struct OnLine(pub Vec<Univariate>);

impl OnLine {
    pub(crate) fn lane(&self, lane: usize) -> &Univariate {
        &self.0[if self.0.len() == 1 { 0 } else { lane }]
    }

    /// `sum += scale * other`.
    pub(crate) fn add(&mut self, scale: &Rational, other: &Self) {
        let lanes = self.0.len().max(other.0.len());
        if self.0.len() < lanes {
            let first = self.0.pop().unwrap_or_default();
            self.0.resize(lanes, first);
        }
        for (lane, sum) in self.0.iter_mut().enumerate() {
            accumulate(sum, scale, other.lane(lane));
        }
    }

    /// Whether the value is the same at every point.
    pub(crate) fn is_fixed(&self) -> bool {
        let mut higher = self
            .0
            .iter()
            .flat_map(|polynomial| polynomial.iter().skip(1));
        higher.all(|coefficient| *coefficient == 0)
    }
}

impl Coefficient {
    pub(crate) fn new(
        polynomial: &SystemPolynomial,
        variables: &[Symbol],
        parameter: Symbol,
    ) -> Result<Self> {
        let mut places = vec![];
        for (index, variable) in polynomial.variables().iter().enumerate() {
            let used = polynomial.degree(index) > 0;
            let PolyVariable::Symbol(symbol) = variable else {
                if used {
                    return Err(Error::Unsupported(format!(
                        "coefficient in {variable}; only symbols can be variables"
                    )));
                }
                places.push(None);
                continue;
            };
            let place = variables.iter().position(|known| known == symbol);
            if used && place.is_none() && *symbol != parameter {
                return Err(Error::InvalidInput(format!(
                    "coefficient in {symbol}, which is neither a variable nor the lane parameter"
                )));
            }
            places.push(Some(place));
        }
        let mut terms = vec![];
        for monomial in polynomial.into_iter() {
            let part = |value: symbolica::prelude::Integer| value.to_multi_prec().into_raw();
            let mut term = Term {
                factor: Rational::from((
                    part(monomial.coefficient.numerator()),
                    part(monomial.coefficient.denominator()),
                )),
                powers: vec![],
                lane: 0,
            };
            for (&exponent, place) in monomial.exponents.iter().zip(&places) {
                match place {
                    _ if exponent == 0 => {}
                    Some(Some(variable)) => term.powers.push((*variable as u32, exponent)),
                    Some(None) => term.lane = exponent,
                    None => {}
                }
            }
            term.powers.sort_unstable();
            terms.push(term);
        }
        terms.sort_unstable_by(|a, b| (&a.powers, a.lane).cmp(&(&b.powers, b.lane)));
        Ok(Self(terms))
    }

    /// Every term at residues: factor, exponents by variable, exponent of the lane
    /// parameter; `None` if the prime divides a denominator.
    #[expect(clippy::type_complexity)]
    pub(crate) fn terms_modulo(
        &self,
        field: &Zp64,
    ) -> Option<Vec<(Residue, Vec<(u32, u16)>, u16)>> {
        let term = |term: &Term| {
            residue(field, &term.factor).map(|factor| (factor, term.powers.clone(), term.lane))
        };
        self.0.iter().map(term).collect()
    }

    /// The polynomial in these variables; the lane parameter must not occur.
    pub(crate) fn to_atom(&self, variables: &[Symbol]) -> Atom {
        let term = |term: &Term| {
            let powers = term.powers.iter();
            powers.fold(Atom::num(term.factor.clone()), |product, &(v, power)| {
                product * Atom::var(variables[v as usize]).pow(i64::from(power))
            })
        };
        self.0
            .iter()
            .map(term)
            .fold(Atom::new(), |sum, term| sum + term)
    }

    /// The largest number of a variable, for the check of files.
    pub(crate) fn variables(&self) -> impl Iterator<Item = u32> + '_ {
        let powers = self.0.iter().flat_map(|term| &term.powers);
        powers.map(|(variable, _)| *variable)
    }

    /// Whether the value is the same at every point.
    pub(crate) fn is_fixed(&self) -> bool {
        self.variables().next().is_none()
    }

    /// The value at residues of the variables and the parameter; `None` if the
    /// prime divides a denominator.
    pub(crate) fn residue(&self, field: &Zp64, at: &[Residue], lane: Residue) -> Option<Residue> {
        let mut sum = field.zero();
        for term in &self.0 {
            let mut value = residue(field, &term.factor)?;
            for &(variable, exponent) in &term.powers {
                value = field.mul(value, power(field, at[variable as usize], exponent));
            }
            value = field.mul(value, power(field, lane, term.lane));
            sum = field.add(sum, value);
        }
        Some(sum)
    }

    /// The value at a complex point for one value of the parameter, rounded to `bits` bits,
    /// with the exponent of its largest term.
    pub(super) fn complex(
        &self,
        point: &[super::complex::Pair],
        lane: &rug::Float,
        bits: u32,
    ) -> (super::complex::Pair, Option<i32>) {
        let (mut sum, mut largest) = (super::complex::zero(bits), None);
        for term in &self.0 {
            let mut factor = rug::Float::with_val(bits, &term.factor);
            for _ in 0..term.lane {
                factor *= lane;
            }
            let mut value = [factor, rug::Float::new(bits)];
            for &(variable, exponent) in &term.powers {
                for _ in 0..exponent {
                    value = super::complex::product(&value, &point[variable as usize]);
                }
            }
            largest = largest.max(super::complex::size(&value));
            sum[0] += &value[0];
            sum[1] += &value[1];
        }
        (sum, largest)
    }

    /// The exact value at a complex point for one value of the parameter.
    pub(super) fn complex_exactly(
        &self,
        point: &[[Rational; 2]],
        lane: &Rational,
    ) -> [Rational; 2] {
        let mut sum = <[Rational; 2]>::default();
        for term in &self.0 {
            let mut value = [Rational::from(&term.factor), Rational::new()];
            for _ in 0..term.lane {
                value[0] *= lane;
            }
            for &(variable, exponent) in &term.powers {
                for _ in 0..exponent {
                    value = super::complex::exact_product(&value, &point[variable as usize]);
                }
            }
            sum[0] += &value[0];
            sum[1] += &value[1];
        }
        sum
    }

    /// The value on the line `from + x step` for every lane.
    pub(crate) fn on_line(
        &self,
        from: &[Rational],
        step: &[Rational],
        lanes: &[Rational],
    ) -> OnLine {
        let lanes = if self.0.iter().any(|term| term.lane > 0) {
            lanes
        } else {
            &lanes[..1]
        };
        let mut out = vec![Univariate::new(); lanes.len()];
        for term in &self.0 {
            let mut product = vec![Rational::from(1)];
            for &(variable, exponent) in &term.powers {
                let variable = variable as usize;
                let factor = vec![from[variable].clone(), step[variable].clone()];
                for _ in 0..exponent {
                    product = multiply(&product, &factor);
                }
            }
            for (sum, lane) in out.iter_mut().zip(lanes) {
                let mut scale = term.factor.clone();
                for _ in 0..term.lane {
                    scale *= lane;
                }
                accumulate(sum, &scale, &product);
            }
        }
        for polynomial in &mut out {
            while polynomial.last().is_some_and(|last| *last == 0) {
                polynomial.pop();
            }
        }
        OnLine(out)
    }
}
