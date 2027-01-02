//! Relations between the functions of a system.
//!
//! A function that the equations express by others has no place in the matrix of
//! a connection: the matrix would not be unique, and could have false poles on
//! the way that the functions themselves do not feel but errors of the start
//! values do. The record leaves such functions out. Their relations test the
//! start values, and give their values at any point.
use super::program::Target;
use super::record::Residue;
use super::sample::{LaneRow, Word};
use super::{ModularPoint, Random, SystemSource};
use crate::collocation::{
    ConnectionSource, ExactPoint, LaneBoundary, LaneSet, error_number, long_modulus as modulus,
};
use crate::{Error, Result};
use rug::{Complex, Float};
use symbolica::domains::{Ring, finite_field::Zp64};

/// What the relations say about start values.
#[derive(Clone, Debug, PartialEq)]
pub struct StartReport {
    /// Relative decimal digits that the supplier of the values states.
    pub stated: u32,
    /// For every function in
    /// [`RecordReport::dependent_free`](super::RecordReport::dependent_free) the
    /// smallest relative error of the values that explains how far they miss its
    /// relation, in the worst lane. It is relative to the sum of the moduli of
    /// all terms: a function that is a small remainder of large terms may miss
    /// its relation by far more relative to its own size, which proves nothing
    /// about its digits.
    pub violations: Vec<f64>,
    /// Digits that the largest violation leaves. The values may be worse, but not
    /// all of them can be better. `None` without relations.
    pub measured: Option<f64>,
    /// Digits that the errors of the start values were set to: the smaller of
    /// both.
    pub digits: f64,
}

impl StartReport {
    /// Whether the relations contradict the stated accuracy.
    pub fn stated_too_much(&self) -> bool {
        self.digits < f64::from(self.stated)
    }

    /// Refuse start values that contradict their stated accuracy by more than `digits`
    /// digits: they belong to another point, another normalisation or another integral more
    /// often than their errors were stated a little too small.
    ///
    /// Without relations nothing is tested, and that is an error too: ask [`Self::measured`]
    /// before.
    pub fn refuse_contradiction(&self, digits: f64) -> Result<()> {
        if self.measured.is_none() {
            return Err(Error::InvalidInput(
                "nothing tested: the system has no relations between the start values".into(),
            ));
        }
        let missing = f64::from(self.stated) - self.digits;
        if missing <= digits {
            return Ok(());
        }
        Err(Error::InvalidInput(format!(
            "the start values are stated to {} digits, but the relations between them hold to \
             {:.1} digits only",
            self.stated, self.digits
        )))
    }
}

/// Values of all functions of a [`LinearSystem`](super::LinearSystem) at one
/// point, in the order of its list `free`.
#[derive(Clone, Debug)]
pub struct AllValues {
    /// `values[lane][function]`.
    pub values: Vec<Vec<Complex>>,
    /// Absolute errors. Zero means exact: an error below the range of these numbers is
    /// the smallest normal one.
    pub errors: Vec<Vec<f64>>,
}

/// The dependent function in one lane from the independent `values`, and the sum
/// of the moduli of its terms, each times a weight.
fn sum<'a>(
    row: &LaneRow,
    lane: usize,
    values: impl Iterator<Item = (&'a Complex, Float)>,
    bits: u32,
) -> (Complex, Float) {
    let (mut sum, mut size) = (Complex::new(bits), Float::new(53));
    for (factors, (value, weight)) in row.values.iter().zip(values) {
        let term = Complex::with_val(bits, value * &factors[lane]);
        size += Float::with_val(53, factors[lane].abs_ref()) * weight;
        sum += term;
    }
    (sum, size)
}

impl SystemSource {
    /// The functions of the connection by their unknowns, in the order of its
    /// rows: the free unknowns of the system without the dependent ones.
    pub fn functions(&self) -> &[u32] {
        let program = &self.stored.program;
        &self.stored.unknowns[program.pivots..program.pivots + program.free]
    }

    /// Start values from values of all free unknowns of the system,
    /// `values[lane][function]`, that are stated to be good to `digits` relative
    /// digits.
    ///
    /// The values are put into the relations between the functions. The largest
    /// violation is a bound from below for their error. If it is larger than
    /// stated, the errors of the start values are set to it, and
    /// [`StartReport::stated_too_much`] is true; that is no reason to refuse.
    pub fn start(
        &self,
        point: &ExactPoint,
        lanes: &LaneSet,
        values: &[Vec<Complex>],
        digits: u32,
    ) -> Result<(LaneBoundary, StartReport)> {
        let functions = &self.stored.functions;
        if values.len() != lanes.values.len() || values.iter().any(|v| v.len() != functions.len()) {
            return Err(Error::InvalidInput(format!(
                "start values are needed for every lane and for all {} free unknowns",
                functions.len()
            )));
        }
        let finite = |value: &Complex| value.real().is_finite() && value.imag().is_finite();
        for (lane, values) in values.iter().enumerate() {
            if let Some(function) = values.iter().position(|value| !finite(value)) {
                return Err(Error::InvalidInput(format!(
                    "the start value of unknown {} in lane {lane} is not finite",
                    functions[function]
                )));
            }
        }
        let place = |unknown: &u32| functions.iter().position(|u| u == unknown);
        let place =
            |unknowns: &[u32]| -> Vec<usize> { unknowns.iter().filter_map(place).collect() };
        let independent = place(self.functions());
        let dependent = place(&self.stored.report.dependent_free);
        let bits = ((f64::from(digits) * std::f64::consts::LOG2_10) as u32).saturating_add(32);
        let rows = self.dependent_rows(point, lanes, bits)?;
        let mut violations = vec![];
        for (row, &function) in rows.iter().zip(&dependent) {
            let mut worst = 0.0_f64;
            for (lane, values) in values.iter().enumerate() {
                let known = independent
                    .iter()
                    .map(|&f| (&values[f], modulus(&values[f])));
                let bits = bits.max(values[function].prec().0) + 32;
                let (expected, size) = sum(row, lane, known, bits);
                let missing = modulus(&(expected - &values[function]));
                if !missing.is_zero() {
                    let share = missing / (size + modulus(&values[function]));
                    worst = worst.max(share.to_f64());
                }
            }
            violations.push(worst);
        }
        let largest = violations.iter().copied().reduce(f64::max);
        let measured = largest.map(|error| -error.log10());
        let used = measured.map_or(f64::from(digits), |measured| measured.min(digits.into()));
        let relative = Float::with_val(53, -used).exp10();
        let chosen: Vec<Vec<Complex>> = values
            .iter()
            .map(|lane| independent.iter().map(|&f| lane[f].clone()).collect())
            .collect();
        let mut boundary =
            LaneBoundary::supplied(self, point.clone(), lanes.clone(), chosen, digits);
        for (errors, values) in boundary.errors.iter_mut().zip(&boundary.values) {
            for (error, value) in errors.iter_mut().zip(values) {
                *error = error_number(&(&relative * modulus(value)));
            }
        }
        let report = StartReport {
            stated: digits,
            violations,
            measured,
            digits: used,
        };
        Ok((boundary, report))
    }

    /// Values of all free unknowns of the system at the point of `boundary`, for
    /// example at the end of a transport. The dependent ones follow from their
    /// relations.
    pub fn all_values(&self, boundary: &LaneBoundary) -> Result<AllValues> {
        let refuse = |why: &str| Err(Error::InvalidInput(why.into()));
        if boundary.identity != self.identity() {
            return refuse("the values belong to different equations");
        }
        let count = self.functions().len();
        let fits = boundary.values.len() == boundary.lanes.values.len()
            && boundary.errors.len() == boundary.values.len()
            && boundary.values.iter().all(|lane| lane.len() == count)
            && boundary.errors.iter().all(|lane| lane.len() == count);
        if !fits {
            return refuse("values and errors are needed for every lane and function");
        }
        let bits = boundary.values.iter().flatten().map(|v| v.prec().0).max();
        let bits = bits.unwrap_or(64);
        let rows = self.dependent_rows(&boundary.point, &boundary.lanes, bits)?;
        let place = |unknowns: &[u32], unknown: &u32| unknowns.iter().position(|u| u == unknown);
        let mut all = AllValues {
            values: vec![vec![]; boundary.values.len()],
            errors: vec![vec![]; boundary.values.len()],
        };
        for unknown in &self.stored.functions {
            let independent = place(self.functions(), unknown);
            let dependent = place(&self.stored.report.dependent_free, unknown);
            for (lane, (values, errors)) in boundary.values.iter().zip(&boundary.errors).enumerate()
            {
                let (value, error) = match (independent, dependent) {
                    (Some(f), _) => (values[f].clone(), errors[f]),
                    (None, Some(d)) => {
                        // The factors have rounding errors of this size.
                        let known = values.iter().zip(errors).map(|(value, error)| {
                            let rounding = modulus(value) >> (bits - 4);
                            (value, rounding + error)
                        });
                        let (value, error) = sum(&rows[d], lane, known, bits);
                        (value, error_number(&error))
                    }
                    (None, None) => return refuse("a function that the record does not know"),
                };
                all.values[lane].push(value);
                all.errors[lane].push(error);
            }
        }
        Ok(all)
    }

    /// The dependent functions in terms of the others.
    fn dependent_rows(&self, at: &ExactPoint, lanes: &LaneSet, bits: u32) -> Result<Vec<LaneRow>> {
        let dependent = &self.stored.report.dependent_free;
        if dependent.is_empty() {
            return Ok(vec![]);
        }
        let word = |&unknown: &u32| Word(vec![(unknown, vec![1.into()])]);
        let words: Vec<Word> = dependent.iter().map(word).collect();
        let rows = self.reduce_words(at, lanes, &words, bits)?;
        rows.into_iter().collect()
    }

    /// Number of relations by block of the pattern, found at one random point.
    pub(super) fn relations_by_block(
        &self,
        field: &Zp64,
        random: &Random,
        at: &ModularPoint,
    ) -> Result<Vec<u32>> {
        let stored = &self.stored;
        let blocks = self.pattern.blocks();
        let mut count = vec![0; blocks.len()];
        if stored.report.dependent_free.is_empty() {
            return Ok(count);
        }
        let mut block_of = vec![0; stored.program.free];
        for (block, functions) in blocks.iter().enumerate() {
            for &function in functions {
                block_of[function as usize] = block;
            }
        }
        let mut numbers: Vec<Residue> = at
            .values(field, &stored.coefficients, &stored.derived)
            .ok_or_else(super::unlucky)?;
        let one = numbers.len() as u32;
        numbers.push(field.one());
        let targets = stored.report.dependent_free.iter().map(|&unknown| {
            let known = &stored.unknowns[..stored.program.known()];
            let column = known.iter().position(|&u| u == unknown).map(|c| c as u32);
            let target = column.map(|column| stored.program.reduction(vec![(column, one)]));
            target.and_then(|target| target.ok()).ok_or_else(|| {
                Error::Reduction(format!("the record lost the relation of unknown {unknown}"))
            })
        });
        let targets = targets.collect::<Result<Vec<Target>>>()?;
        let program = stored.program.with_targets(&targets);
        let factor = |target: usize| random.residue(field, &[11, target as u64]);
        let zero = super::control::ModularReplay::new(field, &program, &numbers, &numbers);
        if !zero.is_complete(field, &program, &numbers, factor) {
            return Err(Error::Numerical(
                "the record does not reproduce the relations modulo a prime".into(),
            ));
        }
        let mut zero = zero.vanishing(field).into_iter();
        for target in targets {
            let mut last = 0;
            for column in target.entries {
                if zero.next() == Some(false) {
                    let function = (column as usize).checked_sub(stored.program.pivots);
                    let block = function.and_then(|function| block_of.get(function));
                    last = last.max(*block.ok_or_else(|| {
                        Error::Reduction("a relation contains more than functions".into())
                    })?);
                }
            }
            count[last] += 1;
        }
        Ok(count)
    }
}
