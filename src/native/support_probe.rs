//! Bounded finite-field witnesses for native rational substitution plans.

use crate::{CancellationToken, Error, Integral, Result, reduction::LinearCombination};
use ahash::HashMap;
use std::collections::{BTreeMap, BTreeSet, hash_map::Entry};
use symbolica::{domains::finite_field::ToFiniteField, prelude::*};

// A point is evidence only for a nonzero path sum. Zero images always go
// through exact substitution before they can affect the search frontier.
const PRIMES: [u64; 3] = [2_147_483_647, 1_000_000_007, 1_000_000_009];
const MAX_STAGE_WORK: usize = 24_000_000;
const MAX_INVOCATION_WORK: usize = 96_000_000;
const MAX_NODES: usize = 65_536;
const MAX_EDGES: usize = 320_000;
const MAX_GUARDS: usize = 262_144;
const MAX_VALUES: usize = 131_072;
const MAX_SYMBOLS: usize = 64;
const MAX_ATOM_BYTES: usize = 16_384;
const MAX_ATOM_DEPTH: usize = 32;
const MAX_ATOM_DEGREE: usize = 1024;
const MAX_PROOF_ROOT_WORK: usize = 200_000;
const MAX_PROOF_EDGE_BYTES: usize = 512 * 1024;
const MAX_PROOF_TERMS: usize = 1024;
const MAX_PROOF_BITS: usize = 16_384;
const MAX_PROOF_OPERATION_BYTES: usize = 512 * 1024;
const MAX_PROOF_STAGE_BYTES: usize = 64 * 1024 * 1024;
const MAX_PROOF_INVOCATION_BYTES: usize = 256 * 1024 * 1024;
const MAX_PROOF_STAGE_WORK: usize = 64_000_000;
const MAX_PROOF_INVOCATION_WORK: usize = 256_000_000;

pub(super) struct ProbeBudget {
    remaining: usize,
    stage: usize,
    ticks: usize,
    #[cfg(test)]
    decline: Option<Decline>,
    proof: ProofBudget,
}

impl Default for ProbeBudget {
    fn default() -> Self {
        Self {
            remaining: MAX_INVOCATION_WORK,
            stage: 0,
            ticks: 0,
            #[cfg(test)]
            decline: None,
            proof: ProofBudget {
                stage_bytes: 0,
                stage_work: 0,
                remaining_bytes: MAX_PROOF_INVOCATION_BYTES,
                remaining_work: MAX_PROOF_INVOCATION_WORK,
            },
        }
    }
}

impl ProbeBudget {
    fn begin_stage(&mut self) {
        self.stage = MAX_STAGE_WORK;
        #[cfg(test)]
        {
            self.decline = None;
        }
        self.proof.stage_bytes = MAX_PROOF_STAGE_BYTES;
        self.proof.stage_work = MAX_PROOF_STAGE_WORK;
    }

    fn charge(&mut self, units: usize, cancellation: &CancellationToken) -> ProbeResult<()> {
        self.ticks += 1;
        if self.ticks & 255 == 0 && cancellation.is_cancelled() {
            return Err(Decline::Cancelled);
        }
        let stage = self
            .stage
            .checked_sub(units)
            .ok_or(Decline::Limit("stage probe work"))?;
        let remaining = charge_invocation(&mut self.remaining, units)
            .ok_or(Decline::Limit("total probe work"))?;
        self.stage = stage;
        self.remaining = remaining;
        Ok(())
    }

    pub(super) fn proof(&mut self) -> &mut ProofBudget {
        &mut self.proof
    }

    #[cfg(test)]
    pub(super) fn usage(&self) -> (usize, usize, usize, Option<Decline>) {
        (
            MAX_STAGE_WORK - self.stage,
            MAX_PROOF_STAGE_BYTES - self.proof.stage_bytes,
            MAX_PROOF_STAGE_WORK - self.proof.stage_work,
            self.decline,
        )
    }

    #[cfg(test)]
    pub(super) fn limit_proof_work(&mut self, work: usize) {
        self.proof.remaining_work = work;
    }

    #[cfg(test)]
    pub(super) fn limit_probe_work(&mut self, work: usize) {
        self.remaining = work;
    }
}

fn charge_invocation(remaining: &mut usize, units: usize) -> Option<usize> {
    match remaining.checked_sub(units) {
        Some(left) => Some(left),
        None => {
            *remaining = 0;
            None
        }
    }
}

pub(super) struct ProofBudget {
    stage_bytes: usize,
    stage_work: usize,
    remaining_bytes: usize,
    remaining_work: usize,
}

type ExactValue = FactorizedRationalPolynomial<IntegerRing, u16>;

#[derive(Clone, Copy, Default)]
struct PolynomialSize {
    degree: usize,
    bits: usize,
    variables: u64,
}

impl PolynomialSize {
    fn product(self, rhs: Self) -> Self {
        Self {
            degree: self.degree.saturating_add(rhs.degree),
            bits: self.bits.saturating_add(rhs.bits),
            variables: self.variables | rhs.variables,
        }
    }

    fn sum(self, rhs: Self) -> Self {
        Self {
            degree: self.degree.max(rhs.degree),
            bits: self.bits.max(rhs.bits).saturating_add(1),
            variables: self.variables | rhs.variables,
        }
    }

    fn power(self, exponent: usize) -> Self {
        Self {
            degree: self.degree.saturating_mul(exponent),
            bits: self.bits.saturating_mul(exponent),
            variables: self.variables,
        }
    }

    fn from_polynomial(poly: &MultivariatePolynomial<IntegerRing, u16>) -> Option<Self> {
        if poly.nterms() > MAX_PROOF_TERMS || poly.nvars() > MAX_SYMBOLS {
            return None;
        }
        let mut size = Self {
            bits: poly
                .coefficients
                .iter()
                .map(Integer::significant_bits)
                .max()
                .unwrap_or(0) as usize
                + poly.nterms().next_power_of_two().trailing_zeros() as usize,
            ..Self::default()
        };
        if poly.nvars() > 0 {
            for powers in poly.exponents_iter() {
                let mut degree = 0usize;
                for (index, &power) in powers.iter().enumerate().filter(|&(_, &power)| power > 0) {
                    degree += usize::from(power);
                    size.variables |= 1 << index;
                }
                size.degree = size.degree.max(degree);
            }
        }
        Some(size)
    }

    fn terms(self) -> Option<usize> {
        // A degree-d polynomial in n active variables has at most (d+n choose n) terms.
        if self.degree > MAX_ATOM_DEGREE || self.bits > MAX_PROOF_BITS {
            return None;
        }
        let mut terms = 1;
        for variable in 1..=self.variables.count_ones() as usize {
            terms = terms * (self.degree + variable) / variable;
            if terms > MAX_PROOF_TERMS {
                return None;
            }
        }
        Some(terms)
    }
}

#[derive(Clone, Copy, Default)]
struct RationalSize {
    numerator: PolynomialSize,
    denominator: PolynomialSize,
}

impl RationalSize {
    fn product(&self, rhs: &Self) -> Self {
        Self {
            numerator: self.numerator.product(rhs.numerator),
            denominator: self.denominator.product(rhs.denominator),
        }
    }

    fn sum(&self, rhs: &Self) -> Self {
        Self {
            numerator: self
                .numerator
                .product(rhs.denominator)
                .sum(rhs.numerator.product(self.denominator)),
            denominator: self.denominator.product(rhs.denominator),
        }
    }
}

#[derive(Default)]
struct FactorSize {
    degree: usize,
    bytes: usize,
    division_work: usize,
}

#[derive(Default)]
struct TrialDivisor(Option<PolynomialSize>);

impl TrialDivisor {
    fn include(&mut self, size: PolynomialSize) {
        if size.degree == 0 {
            return;
        }
        self.0 = Some(match self.0 {
            None => size,
            Some(old) => PolynomialSize {
                degree: old.degree.min(size.degree),
                bits: old.bits.max(size.bits),
                variables: old.variables | size.variables,
            },
        });
    }

    fn temporary_bytes(
        &self,
        dividend: PolynomialSize,
        variables: usize,
    ) -> std::result::Result<usize, &'static str> {
        let Some(divisor) = self.0 else {
            return Ok(0);
        };
        let Some(quotient_degree) = dividend.degree.checked_sub(divisor.degree) else {
            return Ok(0);
        };
        if (dividend.variables | divisor.variables).count_ones() > 1 {
            return Err("proof multivariate division");
        }

        let bytes = (|| {
            // Successful univariate quotients are integer factors of the
            // original dividend. The factor height bound allows an extra
            // dividend degree in bits before every subsequent trial.
            //
            // In a trial quotient, each eliminated monomial can add at
            // most the divisor height plus one to the largest coefficient.
            // This includes the dense quotient even when the remainder
            // ultimately makes the division fail.
            let steps = quotient_degree.checked_add(1)?;
            let growth = steps.checked_mul(divisor.bits.checked_add(1)?)?;
            let bits = dividend
                .bits
                .checked_add(dividend.degree)?
                .checked_add(growth)?;
            let slots = dividend.degree.checked_add(1)?.checked_mul(3)?;
            slots.checked_mul(term_bytes(bits, variables))
        })()
        .ok_or("proof division temporary bytes")?;
        if bytes > MAX_PROOF_OPERATION_BYTES {
            return Err("proof division temporary bytes");
        }
        Ok(bytes)
    }
}

impl FactorSize {
    fn record(
        &mut self,
        base: &MultivariatePolynomial<IntegerRing, u16>,
        power: usize,
        divisions: usize,
    ) -> std::result::Result<PolynomialSize, &'static str> {
        let size = PolynomialSize::from_polynomial(base).ok_or("proof denominator factor")?;
        size.terms().ok_or("proof denominator factor size")?;
        self.degree = self
            .degree
            .saturating_add(size.degree.saturating_mul(power));
        self.bytes = self
            .bytes
            .saturating_add(64 + base.nterms() * term_bytes(size.bits, base.nvars()));
        self.division_work = self.division_work.saturating_add(
            base.nterms()
                .saturating_mul(divisions)
                .saturating_mul(size.bits.div_ceil(128).max(1)),
        );
        Ok(size)
    }
}

fn term_bytes(bits: usize, variables: usize) -> usize {
    32 + variables * size_of::<u16>() + bits.div_ceil(8)
}

impl ProofBudget {
    fn charge(
        &mut self,
        size: &RationalSize,
        variables: usize,
    ) -> std::result::Result<(), &'static str> {
        let numerator_terms = size.numerator.terms().ok_or("proof numerator size")?;
        let denominator_terms = size.denominator.terms().ok_or("proof denominator size")?;
        let terms = numerator_terms + denominator_terms;
        // Reserve for the cleared numerator and denominator, factor
        // coefficients, and simultaneous copies used by exact arithmetic.
        let bits = size.numerator.bits.max(size.denominator.bits) + size.denominator.degree + 1;
        let bytes = 4 * terms * (64 + variables * size_of::<u16>() + bits.div_ceil(8));
        let work = terms * terms * bits.div_ceil(128).max(1);
        let mut trial = TrialDivisor::default();
        let mut dividend = size.numerator.product(size.denominator);
        if size.denominator.degree > 0 {
            // Raw conversion can cancel a numerator or divide out a
            // denominator factor during normalization. Bound these from
            // the entire input before converting it to a polynomial.
            let mut factor = dividend;
            factor.degree = 1;
            factor.bits = factor
                .bits
                .checked_add(dividend.degree)
                .ok_or("proof input factor height")?;
            trial.include(factor);
        } else {
            dividend = size.numerator;
        }
        let temporary = bytes
            .checked_add(trial.temporary_bytes(dividend, variables)?)
            .ok_or("proof operation bytes")?;
        self.reserve(bytes, temporary, work)
    }

    fn reserve(
        &mut self,
        bytes: usize,
        temporary_bytes: usize,
        work: usize,
    ) -> std::result::Result<(), &'static str> {
        if temporary_bytes > MAX_PROOF_OPERATION_BYTES {
            return Err("proof operation bytes");
        }
        let stage_bytes = self
            .stage_bytes
            .checked_sub(bytes)
            .ok_or("stage proof bytes")?;
        let stage_work = self
            .stage_work
            .checked_sub(work)
            .ok_or("stage proof work")?;
        let remaining_bytes =
            charge_invocation(&mut self.remaining_bytes, bytes).ok_or("total proof bytes")?;
        let remaining_work =
            charge_invocation(&mut self.remaining_work, work).ok_or("total proof work")?;
        self.stage_bytes = stage_bytes;
        self.stage_work = stage_work;
        self.remaining_bytes = remaining_bytes;
        self.remaining_work = remaining_work;
        Ok(())
    }

    fn exhausted(&self) -> Option<&'static str> {
        if self.remaining_bytes == 0 {
            Some("total proof bytes")
        } else if self.remaining_work == 0 {
            Some("total proof work")
        } else {
            None
        }
    }

    pub(super) fn check_operation(
        &mut self,
        a: &ExactValue,
        b: &ExactValue,
        add: bool,
    ) -> std::result::Result<(), &'static str> {
        if a.get_variables() != b.get_variables() {
            return Err("proof variable maps");
        }
        let variables = a.get_variables().len();
        if a.denominators.len().saturating_add(b.denominators.len()) > MAX_PROOF_TERMS {
            return Err("proof denominator factors");
        }
        let mut left =
            PolynomialSize::from_polynomial(&a.numerator).ok_or("proof left operand size")?;
        let mut right =
            PolynomialSize::from_polynomial(&b.numerator).ok_or("proof right operand size")?;
        left.bits += a.numer_coeff.significant_bits() as usize;
        right.bits += b.numer_coeff.significant_bits() as usize;
        let scalar_a = a.denom_coeff.significant_bits() as usize;
        let scalar_b = b.denom_coeff.significant_bits() as usize;
        let scalar_bits = if add && a.denom_coeff == b.denom_coeff {
            scalar_a
        } else {
            if add {
                // Clearing the scalar denominator uses integer GCD. Bounds
                // may use the full scalars without computing that GCD twice.
                left.bits = left.bits.saturating_add(scalar_b);
                right.bits = right.bits.saturating_add(scalar_a);
            }
            scalar_a.saturating_add(scalar_b)
        };
        let mut factors = FactorSize::default();
        let mut left_trial = TrialDivisor::default();
        let mut right_trial = TrialDivisor::default();
        let mut sum_trial = TrialDivisor::default();
        let mut lift_work = 0usize;
        for (base, power) in &a.denominators {
            let other = b
                .denominators
                .iter()
                .find(|(candidate, _)| candidate == base)
                .map_or(0, |(_, power)| *power);
            let stored_power = if add {
                (*power).max(other)
            } else {
                power.saturating_add(other)
            };
            let divisions = if add || other == 0 { stored_power } else { 0 };
            let size = factors.record(base, stored_power, divisions)?;
            if add {
                sum_trial.include(size);
                let extra = power.abs_diff(other);
                if extra > 0 {
                    let target = if *power > other {
                        &mut right
                    } else {
                        &mut left
                    };
                    lift_work = lift_work.saturating_add(lift(target, size, extra)?);
                }
            } else if other == 0 {
                right_trial.include(size);
            }
        }
        for (base, power) in &b.denominators {
            if a.denominators
                .iter()
                .any(|(candidate, _)| candidate == base)
            {
                continue;
            }
            let size = factors.record(base, *power, *power)?;
            if add {
                sum_trial.include(size);
                lift_work = lift_work.saturating_add(lift(&mut left, size, *power)?);
            } else {
                left_trial.include(size);
            }
        }
        if factors.degree > MAX_ATOM_DEGREE || scalar_bits > MAX_PROOF_BITS {
            return Err("proof factored denominator size");
        }
        let numerator = if add {
            left.sum(right)
        } else {
            left.product(right)
        };
        let terms = numerator.terms().ok_or("proof numerator size")?;
        let bits = numerator.bits.saturating_add(numerator.degree);
        let numerator_work = if add {
            terms.saturating_add(lift_work)
        } else {
            left.terms().ok_or("proof left operand size")?
                * right.terms().ok_or("proof right operand size")?
        };
        let work = numerator_work
            .saturating_add(terms.saturating_mul(factors.division_work))
            .saturating_mul(bits.max(scalar_bits).div_ceil(128).max(1));
        // The integer field retains factor polynomials and their powers.
        // No expanded product of the shared bases is allocated by addition
        // or multiplication. Reserve temporary copies independently.
        let bytes = 128usize
            .saturating_add(terms * term_bytes(bits, variables))
            .saturating_add(factors.bytes)
            .saturating_add(scalar_bits.div_ceil(8));
        let division_bytes = if add {
            sum_trial.temporary_bytes(numerator, variables)?
        } else {
            left_trial
                .temporary_bytes(left, variables)?
                .max(right_trial.temporary_bytes(right, variables)?)
        };
        let temporary = bytes
            .checked_mul(4)
            .and_then(|bytes| bytes.checked_add(division_bytes))
            .ok_or("proof operation bytes")?;
        self.reserve(bytes, temporary, work)
    }
}

fn lift(
    numerator: &mut PolynomialSize,
    factor: PolynomialSize,
    power: usize,
) -> std::result::Result<usize, &'static str> {
    let factor = factor.power(power);
    let terms = factor.terms().ok_or("proof denominator lift")?;
    *numerator = numerator.product(factor);
    Ok(terms * numerator.terms().ok_or("proof lifted numerator")?)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Decline {
    Singular,
    Unsupported,
    Limit(&'static str),
    Cancelled,
}

type ProbeResult<T> = std::result::Result<T, Decline>;

fn optional<T>(
    result: ProbeResult<Option<T>>,
    _budget: &mut ProbeBudget,
    cancellation: &CancellationToken,
) -> Result<Option<T>> {
    cancellation.check()?;
    match result {
        Ok(value) => Ok(value),
        Err(Decline::Cancelled) => Err(Error::Cancelled),
        Err(_reason) => {
            #[cfg(test)]
            {
                _budget.decline = Some(_reason);
            }
            Ok(None)
        }
    }
}

type Residue = <Zp64 as Set>::Element;

#[derive(Clone, Copy)]
struct Image {
    residue: Residue,
    size: RationalSize,
}

impl Image {
    fn constant(residue: Residue) -> Self {
        Self {
            residue,
            size: RationalSize::default(),
        }
    }

    fn checked(self) -> ProbeResult<Self> {
        // Bound the unreduced degrees, including powers in flat expressions.
        if self.size.numerator.degree.max(self.size.denominator.degree) > MAX_ATOM_DEGREE {
            return Err(Decline::Limit("atom degree"));
        }
        Ok(self)
    }
}

struct Point<'a> {
    field: Zp64,
    symbols: HashMap<Symbol, Image>,
    budget: &'a mut ProbeBudget,
    cancellation: &'a CancellationToken,
}

impl Point<'_> {
    /// Fix `symbol` at the image of an exact rational value.
    fn pin(&mut self, symbol: Symbol, value: &Rational) -> ProbeResult<()> {
        let numerator = value.numerator_ref().to_finite_field(&self.field);
        let denominator = value.denominator_ref().to_finite_field(&self.field);
        let inverse = self.field.try_inv(&denominator).ok_or(Decline::Singular)?;
        let image = Image {
            residue: self.field.mul(&numerator, &inverse),
            size: RationalSize {
                numerator: PolynomialSize {
                    bits: value.numerator_ref().significant_bits() as usize,
                    ..PolynomialSize::default()
                },
                denominator: PolynomialSize {
                    bits: value.denominator_ref().significant_bits() as usize,
                    ..PolynomialSize::default()
                },
            },
        };
        self.symbols.insert(symbol, image);
        Ok(())
    }

    fn coordinate(&mut self, symbol: Symbol) -> ProbeResult<Image> {
        if let Some(value) = self.symbols.get(&symbol) {
            return Ok(*value);
        }
        if symbol.is_builtin() || symbol.get_evaluation_info().is_some() {
            return Err(Decline::Unsupported);
        }
        let name = symbol.get_name();
        if self.symbols.len() == MAX_SYMBOLS || name.len() > MAX_ATOM_BYTES {
            return Err(Decline::Limit("probe symbols"));
        }
        self.budget.charge(name.len(), self.cancellation)?;
        let prime = self.field.get_prime();
        let mut hash = blake3::Hasher::new();
        hash.update(b"rustflow-native-support-v1");
        hash.update(&prime.to_le_bytes());
        hash.update(name.as_bytes());
        let bytes = hash.finalize();
        let coordinate = u64::from_le_bytes(bytes.as_bytes()[..8].try_into().unwrap());
        let value = Image {
            residue: self.field.to_element(coordinate % (prime - 1) + 1),
            size: RationalSize {
                numerator: PolynomialSize {
                    degree: 1,
                    bits: 1,
                    variables: 1 << self.symbols.len(),
                },
                denominator: PolynomialSize::default(),
            },
        };
        self.symbols.insert(symbol, value);
        Ok(value)
    }

    fn eval(&mut self, atom: AtomView<'_>, depth: usize) -> ProbeResult<Image> {
        self.budget.charge(1, self.cancellation)?;
        if depth > MAX_ATOM_DEPTH {
            return Err(Decline::Limit("atom nesting"));
        }
        let image = match atom {
            AtomView::Num(_) => {
                let rational = rational_literal(atom)?;
                let numerator = rational.numerator_ref().to_finite_field(&self.field);
                let residue = if rational.is_integer() {
                    numerator
                } else {
                    let denominator = rational.denominator_ref().to_finite_field(&self.field);
                    let inverse = self.field.try_inv(&denominator).ok_or(Decline::Singular)?;
                    self.field.mul(&numerator, &inverse)
                };
                Image {
                    residue,
                    size: RationalSize {
                        numerator: PolynomialSize {
                            bits: rational.numerator_ref().significant_bits() as usize,
                            ..PolynomialSize::default()
                        },
                        denominator: PolynomialSize {
                            bits: rational.denominator_ref().significant_bits() as usize,
                            ..PolynomialSize::default()
                        },
                    },
                }
            }
            AtomView::Var(var) => self.coordinate(var.get_symbol())?,
            AtomView::Add(add) => {
                let mut sum = Image::constant(self.field.zero());
                for term in add.iter() {
                    let term = self.eval(term, depth + 1)?;
                    sum = Image {
                        residue: self.field.add(&sum.residue, &term.residue),
                        size: sum.size.sum(&term.size),
                    }
                    .checked()?;
                }
                sum
            }
            AtomView::Mul(mul) => {
                let mut product = Image::constant(self.field.one());
                for factor in mul.iter() {
                    let factor = self.eval(factor, depth + 1)?;
                    product = Image {
                        residue: self.field.mul(&product.residue, &factor.residue),
                        size: product.size.product(&factor.size),
                    }
                    .checked()?;
                }
                product
            }
            AtomView::Pow(pow) => {
                let (base, exponent) = pow.get_base_exp();
                let exponent = rational_literal(exponent)?;
                if !exponent.is_integer() {
                    return Err(Decline::Unsupported);
                }
                let exponent = exponent
                    .numerator_ref()
                    .to_i64()
                    .ok_or(Decline::Limit("atom power"))?;
                let power = exponent.unsigned_abs();
                if power > MAX_ATOM_DEGREE as u64 {
                    return Err(Decline::Limit("atom power"));
                }
                self.budget.charge(16, self.cancellation)?;
                let mut base = self.eval(base, depth + 1)?;
                if exponent < 0 {
                    base.residue = self.field.try_inv(&base.residue).ok_or(Decline::Singular)?;
                    std::mem::swap(&mut base.size.numerator, &mut base.size.denominator);
                }
                Image {
                    residue: self.field.pow(&base.residue, power),
                    size: RationalSize {
                        numerator: base.size.numerator.power(power as usize),
                        denominator: base.size.denominator.power(power as usize),
                    },
                }
            }
            AtomView::Fun(_) => return Err(Decline::Unsupported),
        };
        image.checked()
    }

    fn value<'a>(
        &mut self,
        atom: &'a Atom,
        values: &mut HashMap<&'a Atom, Image>,
    ) -> ProbeResult<Image> {
        let bytes = atom.as_view().get_data().len();
        if bytes > MAX_ATOM_BYTES {
            return Err(Decline::Limit("atom bytes"));
        }
        // Charge every lookup for the size of the borrowed key, and charge
        // arithmetic separately when computing an uncached value.
        self.budget.charge(bytes + 1, self.cancellation)?;
        let allow_insert = values.len() < MAX_VALUES;
        match values.entry(atom) {
            Entry::Occupied(entry) => Ok(*entry.get()),
            Entry::Vacant(entry) if allow_insert => {
                Ok(*entry.insert(self.eval(atom.as_view(), 0)?))
            }
            Entry::Vacant(_) => Err(Decline::Limit("distinct probe atoms")),
        }
    }
}

fn rational_literal(atom: AtomView<'_>) -> ProbeResult<Rational> {
    if let AtomView::Num(num) = atom
        && let Coefficient::Complex(value) = num.get_coeff_view().to_owned()
        && value.im.is_zero()
    {
        return Ok(value.re);
    }
    Err(Decline::Unsupported)
}

struct Edge<'a> {
    child: usize,
    coefficient: &'a Atom,
}

struct Graph<'a> {
    // The exact planner's order has each child before its parents.
    nodes: Vec<&'a Integral>,
    offsets: Vec<usize>,
    edges: Vec<Edge<'a>>,
    rule_sizes: Vec<usize>,
    roots: Vec<(usize, u64)>,
    terminals: Vec<usize>,
}

impl<'a> Graph<'a> {
    fn new(
        rules: &'a BTreeMap<Integral, LinearCombination>,
        roots: &[Integral],
        order: &'a [Integral],
        retained: &BTreeSet<Integral>,
        budget: &mut ProbeBudget,
        cancellation: &CancellationToken,
    ) -> ProbeResult<Self> {
        if order.len() > MAX_NODES || roots.len() > MAX_NODES {
            return Err(Decline::Limit("probe graph nodes or roots"));
        }
        let mut nodes = Vec::with_capacity(retained.len());
        let mut ids = HashMap::with_capacity_and_hasher(retained.len(), Default::default());
        for node in order {
            budget.charge(node.0.len() + 1, cancellation)?;
            if retained.contains(node) {
                ids.insert(node, nodes.len());
                nodes.push(node);
            }
        }
        let mut graph = Self {
            offsets: Vec::with_capacity(nodes.len() + 1),
            nodes,
            edges: Vec::new(),
            rule_sizes: Vec::new(),
            roots: Vec::new(),
            terminals: Vec::new(),
        };
        for (index, root) in roots.iter().enumerate() {
            budget.charge(root.0.len() + 1, cancellation)?;
            if let Some(&id) = ids.get(root) {
                graph.roots.push((id, index as u64 + 1));
            }
        }
        let mut scans = 0;
        for (index, node) in graph.nodes.iter().enumerate() {
            budget.charge(1, cancellation)?;
            graph.offsets.push(graph.edges.len());
            if let Some(terms) = rules.get(*node) {
                graph.rule_sizes.push(terms.len());
                scans += terms.len();
                if scans > MAX_EDGES {
                    return Err(Decline::Limit("probe graph edges"));
                }
                for (child, coefficient) in terms {
                    budget.charge(child.0.len() + 1, cancellation)?;
                    if let Some(&id) = ids.get(child) {
                        graph.edges.push(Edge {
                            child: id,
                            coefficient,
                        });
                    }
                }
            } else {
                graph.rule_sizes.push(0);
                graph.terminals.push(index);
            }
        }
        graph.offsets.push(graph.edges.len());
        budget.charge(
            lane_work(1, graph.nodes.len(), graph.edges.len()),
            cancellation,
        )?;
        Ok(graph)
    }

    fn children(&self, node: usize) -> std::ops::Range<usize> {
        self.offsets[node]..self.offsets[node + 1]
    }

    fn witness(&self, guards: &[Atom], point: &mut Point<'_>) -> ProbeResult<Vec<bool>> {
        let mut values = HashMap::default();
        for guard in guards {
            let value = point.value(guard, &mut values)?.residue;
            if point.field.is_zero(&value) {
                return Err(Decline::Singular);
            }
        }
        // Check edges once per image, including edges whose root weights
        // happen to vanish at this point.
        let weights = self
            .edges
            .iter()
            .map(|edge| Ok(point.value(edge.coefficient, &mut values)?.residue))
            .collect::<ProbeResult<Vec<_>>>()?;
        drop(values);
        let mut row = vec![point.field.zero(); self.nodes.len()];
        for &(root, weight) in &self.roots {
            row[root] = point.field.add(&row[root], &point.field.to_element(weight));
        }
        // A nonzero linear combination witnesses at least one nonzero root
        // coefficient. A canceled combination still requires an exact check.
        for node in (0..self.nodes.len()).rev() {
            if node & 255 == 0 && point.cancellation.is_cancelled() {
                return Err(Decline::Cancelled);
            }
            if !point.field.is_zero(&row[node]) {
                for edge in self.children(node) {
                    if edge & 255 == 0 && point.cancellation.is_cancelled() {
                        return Err(Decline::Cancelled);
                    }
                    let child = self.edges[edge].child;
                    let product = point.field.mul(&row[node], &weights[edge]);
                    row[child] = point.field.add(&row[child], &product);
                }
            }
        }
        Ok(row
            .into_iter()
            .map(|value| !point.field.is_zero(&value))
            .collect())
    }

    fn project(
        &self,
        include: impl Fn(usize) -> bool,
        for_proof: Option<(u64, usize)>,
        budget: &mut ProbeBudget,
        cancellation: &CancellationToken,
    ) -> ProbeResult<Projection> {
        let mut keep = vec![false; self.nodes.len()];
        for &terminal in &self.terminals {
            budget.charge(1, cancellation)?;
            keep[terminal] = include(terminal);
        }
        let mut nodes = 0usize;
        let mut edges = 0usize;
        let mut scans = 0usize;
        let mut bytes = 0usize;
        let mut seen = ahash::HashSet::default();
        let mut proof_atoms = Vec::new();
        for node in 0..self.nodes.len() {
            budget.charge(1, cancellation)?;
            for edge in self.children(node) {
                budget.charge(1, cancellation)?;
                let edge = &self.edges[edge];
                if keep[edge.child] {
                    keep[node] = true;
                    edges += 1;
                    if for_proof.is_some() {
                        bytes += edge.coefficient.as_view().get_data().len();
                        if bytes > MAX_PROOF_EDGE_BYTES {
                            return Err(Decline::Limit("proof raw edge bytes"));
                        }
                        if edges > self.edges.len() / 4 {
                            return Err(Decline::Limit("proof edge share"));
                        }
                        if seen.insert(edge.coefficient) {
                            proof_atoms.push(edge.coefficient);
                        }
                    }
                }
            }
            if keep[node] {
                nodes += 1;
                scans += self.rule_sizes[node];
            }
        }
        if let Some((prime, variables)) = for_proof {
            let mut roots = 0;
            for &(root, _) in &self.roots {
                budget.charge(1, cancellation)?;
                roots += usize::from(keep[root]);
            }
            if lane_work(roots, nodes, scans + edges) > MAX_PROOF_ROOT_WORK {
                return Err(Decline::Limit("proof root work"));
            }
            if variables > MAX_SYMBOLS {
                return Err(Decline::Limit("proof variables"));
            }
            let mut point = Point {
                field: Zp64::new(prime),
                symbols: HashMap::default(),
                budget,
                cancellation,
            };
            for atom in proof_atoms {
                let size = point.eval(atom.as_view(), 0)?.size;
                point
                    .budget
                    .proof
                    .charge(&size, variables)
                    .map_err(Decline::Limit)?;
            }
        }
        let mut order = Vec::with_capacity(nodes);
        let mut retained = BTreeSet::new();
        for (&node, keep) in self.nodes.iter().zip(keep) {
            if keep {
                budget.charge(2 * node.0.len() + 2, cancellation)?;
                order.push(node.clone());
                retained.insert(node.clone());
            }
        }
        Ok(Projection { order, retained })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn atom(text: &str) -> Atom {
        Atom::parse(text, "native_support_probe", Default::default()).unwrap()
    }

    fn integral(index: i16) -> Integral {
        Integral(vec![index])
    }

    fn point<'a>(
        prime: u64,
        budget: &'a mut ProbeBudget,
        cancellation: &'a CancellationToken,
    ) -> Point<'a> {
        budget.begin_stage();
        Point {
            field: Zp64::new(prime),
            symbols: HashMap::default(),
            budget,
            cancellation,
        }
    }

    #[test]
    fn large_trial_quotient_is_declined_before_multiplication() {
        use std::sync::Arc;
        use symbolica::domains::factorized_rational_polynomial::FromNumeratorAndFactorizedDenominator;

        let x = atom("x");
        let variables = Arc::new(vec![PolyVariable::Symbol(x.get_symbol().unwrap())]);
        let exact = |atom: Atom| {
            let value: RationalPolynomial<IntegerRing, u16> = atom
                .try_to_rational_polynomial(&Q, &Z, Some(variables.clone()))
                .unwrap();
            ExactValue::from_num_den(value.numerator, vec![(value.denominator, 1)], &Z, true)
        };
        let numerator = exact(x.clone().pow(300));
        let constant = Atom::num(Z.pow(&Integer::from(2), 2048));
        let tall_divisor = exact(Atom::num(1) / (&x - constant));
        let small_divisor = exact(Atom::num(1) / (&x - Atom::num(2)));
        let mut budget = ProbeBudget::default();
        budget.begin_stage();
        assert!(
            budget
                .proof()
                .check_operation(&numerator, &small_divisor, false)
                .is_ok()
        );
        let before = budget.usage();
        assert_eq!(
            budget
                .proof()
                .check_operation(&numerator, &tall_divisor, false),
            Err("proof division temporary bytes")
        );
        assert_eq!(budget.usage(), before);
    }

    #[test]
    fn cumulative_exhaustion_declines_before_another_graph_scan() {
        let token = CancellationToken::default();
        let roots = [integral(1)];
        let retained = BTreeSet::from(roots.clone());
        let rules = BTreeMap::new();
        let mut budget = ProbeBudget::default();
        budget.remaining = 1;
        for repeat in 0..2 {
            let ticks = budget.ticks;
            assert!(
                Witness::probe(
                    &rules,
                    &[],
                    &roots,
                    &roots,
                    &retained,
                    None,
                    &mut budget,
                    &token
                )
                .unwrap()
                .is_none()
            );
            assert_eq!(budget.usage().3, Some(Decline::Limit("total probe work")));
            assert_eq!(budget.ticks - ticks, usize::from(repeat == 0));
        }
        let mut budget = ProbeBudget::default();
        assert_eq!(
            budget.charge(1, &token),
            Err(Decline::Limit("stage probe work"))
        );
        budget.begin_stage();
        assert_eq!(budget.charge(1, &token), Ok(()));
        budget.limit_proof_work(0);
        let witness = Witness::probe(
            &rules,
            &[],
            &roots,
            &roots,
            &retained,
            None,
            &mut budget,
            &token,
        )
        .unwrap()
        .unwrap();
        assert!(
            witness
                .proof_cone(0, &mut budget, &token)
                .unwrap()
                .unwrap()
                .order
                .is_empty()
        );
    }

    #[test]
    fn literal_poles_and_unsupported_atoms_decline() {
        let mut budget = ProbeBudget::default();
        let token = CancellationToken::default();
        let mut probe = point(PRIMES[0], &mut budget, &token);
        assert_eq!(
            probe.eval(atom("1/2147483647").as_view(), 0).map(|_| ()),
            Err(Decline::Singular)
        );
        for expression in ["x^(1/2)", "f(x)", "0.5", "symbolica::pi"] {
            assert_eq!(
                probe.eval(atom(expression).as_view(), 0).map(|_| ()),
                Err(Decline::Unsupported),
                "{expression}"
            );
        }
        assert_eq!(
            probe.eval(Atom::i().as_view(), 0).map(|_| ()),
            Err(Decline::Unsupported)
        );
        assert_eq!(
            probe.eval(atom("(1+x)^1025").as_view(), 0).map(|_| ()),
            Err(Decline::Limit("atom power"))
        );
        let value = probe.eval(atom("-3/2 + 1/2").as_view(), 0).unwrap().residue;
        assert_eq!(value, probe.field.to_element(PRIMES[0] - 1));
    }

    #[test]
    fn a_guard_only_symbol_can_invalidate_the_first_image() {
        let mut budget = ProbeBudget::default();
        let token = CancellationToken::default();
        let variable = atom("guard_only");
        let prime = PRIMES[0];
        let mut probe = point(prime, &mut budget, &token);
        let value = probe.coordinate(variable.get_symbol().unwrap()).unwrap();
        let guard = variable - Atom::num(probe.field.from_element(&value.residue));
        let order = [integral(1)];
        let retained = BTreeSet::from(order.clone());
        let rules = BTreeMap::new();
        let graph = Graph::new(&rules, &order, &order, &retained, &mut budget, &token).unwrap();
        let mut first = point(prime, &mut budget, &token);
        assert_eq!(
            graph.witness(std::slice::from_ref(&guard), &mut first),
            Err(Decline::Singular)
        );
        let witness = Witness::probe(
            &rules,
            &[guard],
            &order,
            &order,
            &retained,
            None,
            &mut budget,
            &token,
        )
        .unwrap()
        .unwrap();
        assert_eq!(witness.support(), retained);
    }

    #[test]
    fn edges_with_zero_incoming_weight_still_check_for_poles() {
        let [leaf, intermediate, root] = [integral(1), integral(2), integral(3)];
        let order = [leaf.clone(), intermediate.clone(), root.clone()];
        let retained = BTreeSet::from(order.clone());
        let rules = BTreeMap::from([
            (
                intermediate.clone(),
                BTreeMap::from([(leaf, atom("1/2147483647"))]),
            ),
            (
                root.clone(),
                BTreeMap::from([(intermediate, atom("2147483647"))]),
            ),
        ]);
        let token = CancellationToken::default();
        let mut budget = ProbeBudget::default();
        budget.begin_stage();
        let graph = Graph::new(&rules, &[root], &order, &retained, &mut budget, &token).unwrap();
        assert_eq!(
            graph.witness(&[], &mut point(PRIMES[0], &mut budget, &token)),
            Err(Decline::Singular)
        );
    }

    #[test]
    fn mixed_root_witness_and_unwitnessed_nonzero_edges() {
        let [leaf, hidden, zero, positive, negative] = [1, 2, 3, 4, 5].map(integral);
        let vanish = PRIMES
            .iter()
            .fold(Integer::from(1), |n, &prime| n * Integer::from(prime));
        let order = [
            leaf.clone(),
            hidden.clone(),
            zero.clone(),
            positive.clone(),
            negative.clone(),
        ];
        let rules = BTreeMap::from([
            (
                positive.clone(),
                BTreeMap::from([
                    (leaf.clone(), atom("1")),
                    (hidden.clone(), Atom::num(vanish)),
                ]),
            ),
            (
                negative.clone(),
                BTreeMap::from([(leaf.clone(), atom("-1"))]),
            ),
            (zero.clone(), BTreeMap::new()),
        ]);
        let mut budget = ProbeBudget::default();
        let token = CancellationToken::default();
        let roots = [positive.clone(), negative, zero];
        let retained = order
            .iter()
            .filter(|i| **i != integral(3))
            .cloned()
            .collect();
        let witness = Witness::probe(
            &rules,
            &[],
            &roots,
            &order,
            &retained,
            None,
            &mut budget,
            &token,
        )
        .unwrap()
        .unwrap();
        assert_eq!(witness.support(), BTreeSet::from([leaf]));
        let projection = witness
            .graph
            .project(|id| !witness.witnessed[id], None, &mut budget, &token)
            .unwrap();
        assert_eq!(projection.retained, BTreeSet::from([hidden, positive]));
    }

    #[test]
    fn mixed_root_cancellation_keeps_both_roots_in_the_proof_cone() {
        let [leaf, first, second] = [1, 2, 3].map(integral);
        let order = [leaf.clone(), first.clone(), second.clone()];
        let roots = [first.clone(), second.clone()];
        let retained = BTreeSet::from(order.clone());
        let rules = BTreeMap::from([
            (first, BTreeMap::from([(leaf.clone(), atom("-2"))])),
            (second, BTreeMap::from([(leaf, atom("1"))])),
        ]);
        let token = CancellationToken::default();
        let mut budget = ProbeBudget::default();
        let witness = Witness::probe(
            &rules,
            &[],
            &roots,
            &order,
            &retained,
            None,
            &mut budget,
            &token,
        )
        .unwrap()
        .unwrap();
        assert!(witness.support().is_empty());
        // Both roots' exact coefficients must be checked. A full-size cone
        // takes the regular exact path under the proof admission budget.
        let cone = witness
            .graph
            .project(|id| !witness.witnessed[id], None, &mut budget, &token)
            .unwrap();
        assert_eq!(cone.retained, retained);
        assert!(
            witness
                .proof_cone(0, &mut budget, &token)
                .unwrap()
                .is_none()
        );
    }

    #[test]
    fn repeated_root_weights_are_added_and_all_singular_images_decline() {
        let [leaf, a, b] = [1, 2, 3].map(integral);
        let order = [leaf.clone(), a.clone(), b.clone()];
        let roots = [a.clone(), a.clone(), b.clone()];
        let retained = BTreeSet::from(order.clone());
        let rules = BTreeMap::from([
            (a, BTreeMap::from([(leaf.clone(), atom("1"))])),
            (b, BTreeMap::from([(leaf, atom("-1"))])),
        ]);
        let token = CancellationToken::default();
        let mut budget = ProbeBudget::default();
        let witness = Witness::probe(
            &rules,
            &[],
            &roots,
            &order,
            &retained,
            None,
            &mut budget,
            &token,
        )
        .unwrap()
        .unwrap();
        assert!(witness.support().is_empty());

        let singular_guard = PRIMES
            .iter()
            .fold(Integer::from(1), |n, &prime| n * Integer::from(prime));
        assert!(
            Witness::probe(
                &rules,
                &[Atom::num(singular_guard)],
                &roots,
                &order,
                &retained,
                None,
                &mut budget,
                &token
            )
            .unwrap()
            .is_none()
        );
        assert_eq!(budget.usage().3, Some(Decline::Singular));
    }

    #[test]
    fn rejects_a_small_unwitnessed_set_with_a_large_ancestor_cone() {
        let [present, hidden, root] = [1, 2, 16].map(integral);
        let order: Vec<_> = (1..=16).map(integral).collect();
        let retained = order.iter().cloned().collect();
        let mut rules = BTreeMap::from([(
            root.clone(),
            BTreeMap::from([
                (present.clone(), atom("1")),
                (integral(15), atom("2147483647")),
            ]),
        )]);
        for index in 3..16 {
            rules.insert(
                integral(index),
                BTreeMap::from([(integral(index - 1), atom("1"))]),
            );
        }
        let token = CancellationToken::default();
        let mut budget = ProbeBudget::default();
        let roots = [root];
        let witness = Witness::probe(
            &rules,
            &[],
            &roots,
            &order,
            &retained,
            None,
            &mut budget,
            &token,
        )
        .unwrap()
        .unwrap();
        assert_eq!(witness.support(), BTreeSet::from([present]));
        assert!(
            witness
                .proof_cone(0, &mut budget, &token)
                .unwrap()
                .is_none()
        );
        assert!(
            witness
                .output_cone(&BTreeSet::from([hidden]), &mut budget, &token)
                .unwrap()
                .is_some()
        );
        token.cancel();
        assert!(matches!(
            Witness::probe(
                &rules,
                &[],
                &roots,
                &order,
                &retained,
                None,
                &mut budget,
                &token
            ),
            Err(Error::Cancelled)
        ));
    }
}

fn lane_work(roots: usize, nodes: usize, edges: usize) -> usize {
    roots.saturating_mul(nodes.saturating_mul(3).saturating_add(edges))
}

pub(super) struct Projection {
    pub order: Vec<Integral>,
    pub retained: BTreeSet<Integral>,
}

pub(super) struct Witness<'a> {
    graph: Graph<'a>,
    witnessed: Vec<bool>,
    prime: u64,
}

impl<'a> Witness<'a> {
    /// `pinned` fixes one symbol (a sampled regulator) at an exact rational
    /// value in every image, so a witness certifies support on that fiber.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn probe(
        rules: &'a BTreeMap<Integral, LinearCombination>,
        guards: &[Atom],
        roots: &[Integral],
        order: &'a [Integral],
        retained: &BTreeSet<Integral>,
        pinned: Option<(Symbol, &Rational)>,
        budget: &mut ProbeBudget,
        cancellation: &CancellationToken,
    ) -> Result<Option<Self>> {
        cancellation.check()?;
        budget.begin_stage();
        let result = (|| {
            if budget.remaining == 0 {
                return Err(Decline::Limit("total probe work"));
            }
            if guards.len() > MAX_GUARDS {
                return Err(Decline::Limit("probe guard count"));
            }
            let graph = Graph::new(rules, roots, order, retained, budget, cancellation)?;
            for prime in PRIMES {
                let mut point = Point {
                    field: Zp64::new(prime),
                    symbols: HashMap::default(),
                    budget,
                    cancellation,
                };
                if let Some((symbol, value)) = pinned {
                    match point.pin(symbol, value) {
                        Ok(()) => {}
                        Err(Decline::Singular) => continue,
                        Err(error) => return Err(error),
                    }
                }
                match graph.witness(guards, &mut point) {
                    Ok(witnessed) => {
                        return Ok(Some(Self {
                            graph,
                            witnessed,
                            prime,
                        }));
                    }
                    Err(Decline::Singular) => continue,
                    Err(error) => return Err(error),
                }
            }
            Err(Decline::Singular)
        })();
        optional(result, budget, cancellation)
    }

    pub(super) fn support(&self) -> BTreeSet<Integral> {
        self.graph
            .terminals
            .iter()
            .filter(|&&id| self.witnessed[id])
            .map(|&id| self.graph.nodes[id].clone())
            .collect()
    }

    pub(super) fn proof_cone(
        &self,
        variables: usize,
        budget: &mut ProbeBudget,
        cancellation: &CancellationToken,
    ) -> Result<Option<Projection>> {
        let uncertain = self
            .graph
            .terminals
            .iter()
            .filter(|&&id| !self.witnessed[id])
            .count();
        if uncertain == 0 {
            cancellation.check()?;
            return Ok(Some(Projection {
                order: Vec::new(),
                retained: BTreeSet::new(),
            }));
        }
        if let Some(reason) = budget.proof.exhausted() {
            return optional(Err(Decline::Limit(reason)), budget, cancellation);
        }
        if uncertain < self.graph.terminals.len().div_ceil(8) {
            cancellation.check()?;
            #[cfg(test)]
            {
                budget.decline = Some(Decline::Limit("unwitnessed terminal share"));
            }
            return Ok(None);
        }
        optional(
            self.graph
                .project(
                    |id| !self.witnessed[id],
                    Some((self.prime, variables)),
                    budget,
                    cancellation,
                )
                .map(Some),
            budget,
            cancellation,
        )
    }

    pub(super) fn output_cone(
        &self,
        support: &BTreeSet<Integral>,
        budget: &mut ProbeBudget,
        cancellation: &CancellationToken,
    ) -> Result<Option<Projection>> {
        optional(
            self.graph
                .project(
                    |id| support.contains(self.graph.nodes[id]),
                    None,
                    budget,
                    cancellation,
                )
                .map(Some),
            budget,
            cancellation,
        )
    }
}
