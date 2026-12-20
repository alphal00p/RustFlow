#![allow(clippy::needless_range_loop)] // Matrix row/column indexing mirrors the recurrence equations.
//! Generalized power/logarithm series at regular singular points.
use crate::algebra;
use crate::family::substitute;
use crate::numeric::solve;
use crate::ode::{polynomial_coefficients, quotient_series};
pub(crate) mod defect;
mod endpoint_support;
mod evaluate;
pub(crate) mod exact;
#[cfg(test)]
mod projection_order_tests;
#[cfg(test)]
mod reuse_tests;
#[cfg(all(test, feature = "native"))]
mod solve_any_tests;
#[cfg(all(test, feature = "native"))]
mod solve_any_adversarial_tests;
#[cfg(test)]
mod exact_zero_tests;
#[cfg(test)]
mod prep_bench;
#[cfg(test)]
mod typed_preparation_tests;
#[cfg(test)]
mod reuse_adversarial_tests;
#[cfg(test)]
mod projection_tests;
#[cfg(test)]
mod report_tests;
#[cfg(test)]
mod block_preparation_tests;
#[cfg(test)]
mod resonant_tests;
mod recurrence;
mod resonant;
#[cfg(feature = "native")]
pub(crate) use resonant::factor_cache_limit as resonant_cache_bytes;
use resonant::solve_any;
#[cfg(test)]
use resonant::solve_any_allocating;
pub(crate) mod stream;
mod streaming;
pub use exact::{ExactEliminationMode, ExactFrobeniusBasis, ExactFrobeniusLimits};

use crate::{
    ComplexFloat as C, DifferentialSystem, Error, Precision, Progress, Result, RunContext,
};
use std::collections::BTreeMap;
use symbolica::domains::float::Float;
use symbolica::prelude::*;

#[derive(Clone, Debug)]
pub struct FrobeniusColumn {
    /// Symbolic exponent, retained to distinguish dimensional-regulator regions.
    pub exponent: Atom,
    /// coefficients[power][log_power][component]
    pub coefficients: Vec<Vec<Vec<C>>>,
}

#[derive(Clone, Debug)]
pub struct FrobeniusBasis {
    pub columns: Vec<FrobeniusColumn>,
    pub precision: Precision,
}

/// Parameter-independent, exact preparation of a regular-singular system.
///
/// Normalization, indicial factorization and generalized eigenspaces are computed
/// once with Symbolica's exact algebra. Numerical evaluations can then use any
/// precision, admissible generic parameter sample and truncation order without specializing the
/// symbolic exponents or sharing mutable numerical workspaces.
#[derive(Clone, Debug)]
pub struct PreparedFrobenius {
    source: DifferentialSystem,
    normal: DifferentialSystem,
    transformation: Vec<Vec<Atom>>,
    blocks: Vec<Vec<usize>>,
    eigenspaces: Vec<PreparedEigenspace>,
    nonzero_conditions: Vec<Atom>,
    /// The exact finite source rows, built by the first numerical evaluation.
    rows: ExactRowsCell,
    /// The exact rank structures of resonant orders, built when needed.
    resonant: resonant::ResonantCache,
}

/// The exact finite rows `x·M(x)` of the normal system with their storage
/// estimates. They depend only on the preparation, so every numerical
/// evaluation of it (planning prefix, complete basis, precision checks and
/// refinements) reads the same rows.
struct ExactRows {
    prepared: crate::ode::prepared::PreparedRows,
    /// Four times the dense polynomial storage of the rows.
    source_values: u128,
    /// The longest coefficient list of a nonzero condition.
    condition_values: u128,
}

/// A lock-free, write-once slot for [`ExactRows`]. Concurrent first readers
/// each build the same rows and the first stored copy is kept, so no reader
/// waits for another. A failed or cancelled build stores nothing.
#[derive(Clone, Default)]
struct ExactRowsCell(std::sync::OnceLock<std::sync::Arc<ExactRows>>);

impl std::fmt::Debug for ExactRowsCell {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        // Derived data; the preparation's identity is its exact fields.
        f.write_str("ExactRowsCell")
    }
}

#[derive(Clone, Debug)]
struct PreparedEigenspace {
    exponent: Atom,
    /// columns[generalized eigenvector][log power][component]
    leading: Vec<Vec<Vec<Atom>>>,
}

/// A start time for the `elapsed_ms` of the preparation's progress
/// messages. The browser build has no monotonic clock and reports zero.
#[derive(Clone, Copy)]
pub(crate) struct Clock(#[cfg(not(target_arch = "wasm32"))] std::time::Instant);

impl Clock {
    pub(crate) fn start() -> Self {
        Self(
            #[cfg(not(target_arch = "wasm32"))]
            std::time::Instant::now(),
        )
    }

    pub(crate) fn elapsed_ms(&self) -> u128 {
        #[cfg(not(target_arch = "wasm32"))]
        return self.0.elapsed().as_millis();
        #[cfg(target_arch = "wasm32")]
        0
    }
}

#[cfg(test)]
thread_local! {
    /// Whether preparations on this thread take the atom path for the
    /// residue's eigenvalues and eigenspaces even on rational numbers: the
    /// reference of the tests and benchmarks that compare the two.
    pub(crate) static ATOM_EIGENSPACES: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Whether a preparation may build eigenvalues and eigenspaces of a
/// rational residue on rational numbers.
fn typed_eigenspaces() -> bool {
    #[cfg(test)]
    if ATOM_EIGENSPACES.with(|flag| flag.get()) {
        return false;
    }
    true
}

/// Whether an evaluation of `n` masters that took `elapsed_ms` reports its
/// time: large systems, and slow evaluations of small ones.
fn reports_evaluation(n: usize, elapsed_ms: u128) -> bool {
    n >= 16 || elapsed_ms >= 50
}

fn phase(context: &RunContext, name: impl Into<String>) -> Result<()> {
    context.emit(Progress::Stage { name: name.into() })?;
    // A progress callback can request cancellation before the next exact owner call.
    context.cancellation.check()
}

#[cfg(test)]
mod high_order_memory_tests {
    use super::*;

    #[test]
    fn exact_log_width_admits_semisimple_high_precision_but_bounds_resonances() -> Result<()> {
        let x = symbol!("frobenius_memory::x");
        let prepare = |matrix| {
            DifferentialSystem {
                variable: x,
                matrix,
            }
            .prepare_frobenius(&RunContext::default())
        };
        let p = Precision::decimal(24_000)?;
        let simple = prepare(vec![vec![Atom::new(); 4]; 4])?;
        assert!(
            simple.estimated_numerical_peak_bytes(p, 27_000, false)
                < crate::series_limits::MAX_ESTIMATED_BYTES
        );
        assert!(
            simple.estimated_numerical_peak_bytes(p, 27_000, true)
                > crate::series_limits::MAX_ESTIMATED_BYTES
        );
        let mut resonant = vec![vec![Atom::new(); 4]; 4];
        for (i, row) in resonant.iter_mut().enumerate() {
            row[i] = Atom::num(i as i64) / Atom::var(x);
        }
        let resonant = prepare(resonant)?;
        // Per-column widths for eigenvalues 0, 1, 2, 3 are 4 + 3 + 2 + 1 = 10,
        // strictly tighter than a single 4x4 Jordan block (16) yet still bounded
        // once order pushes total columns past the 32 GiB cap.
        assert!(
            resonant.estimated_numerical_peak_bytes(p, 27_000, false)
                < prepare(vec![vec![Atom::new(); 4]; 4])?.estimated_numerical_peak_bytes(p, 27_000, true)
        );
        assert!(
            simple.estimated_numerical_peak_bytes(p, 45_000, false)
                < crate::series_limits::MAX_ESTIMATED_BYTES
        );
        assert!(
            resonant.estimated_numerical_peak_bytes(p, 45_000, false)
                > crate::series_limits::MAX_ESTIMATED_BYTES
        );
        let mut jordan = vec![vec![Atom::new(); 4]; 4];
        for (i, row) in jordan.iter_mut().enumerate().take(3) {
            row[i + 1] = Atom::one() / Atom::var(x);
        }
        let jordan = prepare(jordan)?;
        assert!(
            jordan.estimated_numerical_peak_bytes(p, 27_000, false)
                > crate::series_limits::MAX_ESTIMATED_BYTES
        );
        Ok(())
    }

    #[test]
    fn large_sparse_resonance_system_admits_without_inflating_span_or_nonresonant_columns() -> Result<()> {
        let x = symbol!("frobenius_memory::large_sparse");
        let inv = Atom::one() / Atom::var(x);
        let n = 60;
        let mut matrix = vec![vec![Atom::new(); n]; n];
        // One resonant chain of length 6 (eigenvalues 0..=5), 54 semisimple nonresonant columns at 1/3.
        for (i, row) in matrix.iter_mut().enumerate().take(6) {
            row[i] = Atom::num(i as i64) * &inv;
        }
        for (i, row) in matrix.iter_mut().enumerate().skip(6) {
            row[i] = &inv / Atom::num(3);
        }
        let prepared = DifferentialSystem {
            variable: x,
            matrix,
        }
        .prepare_frobenius(&RunContext::default())?;
        let p = Precision::decimal(150)?;
        assert_eq!(prepared.transform_span(80), 0);
        // Resonant chain widths: 6+5+4+3+2+1 = 21, plus 54 semisimple columns of width 1 = 75
        // (vs n * max_width = 60 * 6 = 360).
        let total: u128 = prepared
            .eigenspace_log_widths(80, false)
            .into_iter()
            .map(|(cols, w)| (cols as u128) * (w as u128))
            .sum();
        assert_eq!(total, 75);
        let est = prepared.estimated_numerical_peak_bytes(p, 80, false);
        assert!(est < 512 * 1024 * 1024, "unexpectedly large estimate: {est}");
        Ok(())
    }

    #[test]
    fn sparse_high_degree_source_is_admitted_before_dense_float_conversion() -> Result<()> {
        let x = symbol!("frobenius_source_memory::x");
        let prepared = DifferentialSystem {
            variable: x,
            matrix: vec![vec![Atom::var(x).pow(60000); 4]; 4],
        }
        .prepare_frobenius(&RunContext::default())?;
        let p = Precision::decimal(24_000)?;
        // The solution/solver estimate fits, but the dense connection would
        // exceed the budget. Refuse before allocating those float vectors.
        assert!(
            prepared.estimated_numerical_peak_bytes(p, 27_000, false)
                < crate::series_limits::MAX_ESTIMATED_BYTES
        );
        assert!(matches!(
            prepared.evaluate(p, &Default::default(), 27_000, &RunContext::default()),
            Err(Error::Limit(_))
        ));
        Ok(())
    }

    #[test]
    fn resonance_width_uses_only_reachable_orders_and_jordan_chains() -> Result<()> {
        let x = symbol!("frobenius_memory::reachable");
        let inv = Atom::one() / Atom::var(x);
        let mut matrix = vec![vec![Atom::new(); 6]; 6];
        // The eigenvalue 1 has a size-two Jordan block. Three semisimple
        // columns at 1/3 lie outside the resonance class of 0 and 1.
        for i in 1..=2 {
            matrix[i][i] = inv.clone();
        }
        matrix[1][2] = inv.clone();
        for (i, row) in matrix.iter_mut().enumerate().skip(3) {
            row[i] = &inv / Atom::num(3);
        }
        let prepared = DifferentialSystem {
            variable: x,
            matrix,
        }
        .prepare_frobenius(&RunContext::default())?;
        assert_eq!(prepared.full_log_width(0, false), 2);
        assert_eq!(prepared.full_log_width(1, false), 3);
        assert_eq!(prepared.full_log_width(1, true), 6);
        Ok(())
    }

    #[test]
    fn full_basis_admits_small_resonance_and_guards_actual_dense_retries() -> Result<()> {
        let mut admission = FullBasisAdmission {
            p: Precision::decimal(116)?,
            order: 80,
            transform_span: 0,
            dimension: 66,
            retained_solvers: 81 * (66 * 66 + 66),
            log_width: std::cell::Cell::new(2),
            total_log_columns: std::cell::Cell::new(2 * 66),
            source_values: 0,
        };
        admission.matrix(2 * 66)?;
        assert!(matches!(admission.matrix(66 * 66), Err(Error::Limit(_))));
        // A source and a coupled solve can each fit separately yet exceed
        // the cap once the retained full basis and solvers are charged.
        let bytes = crate::series_limits::complex_bytes(admission.p);
        let spare = crate::series_limits::MAX_ESTIMATED_BYTES - admission.peak_bytes(0);
        admission.source_values = spare / bytes;
        assert!(matches!(admission.matrix(30 * 66), Err(Error::Limit(_))));
        assert!(matches!(admission.column(3), Err(Error::Limit(_))));
        Ok(())
    }
}

/// Reject parameter specialization that changes the symbolic resonance pattern.
pub(crate) fn ensure_generic_exponents(
    exponents: &[&Atom],
    p: Precision,
    parameters: &ahash::HashMap<Atom, C>,
) -> Result<()> {
    for (i, a) in exponents.iter().enumerate() {
        for b in &exponents[..i] {
            let difference = (*a - *b).together().cancel();
            if difference.to_string().parse::<i64>().is_ok() {
                continue;
            }
            let value = p.eval(&difference, parameters)?;
            // Raw MPFR and Astro integer conversions have different rounding
            // semantics. Bound the binary exponent before using their shared
            // exact rational rounding owner: tiny dyadics need no denominator,
            // and large values cannot produce an i64 candidate.
            let integer = match value.re.as_raw().get_exp() {
                None => value.re.is_zero().then_some(0),
                Some(exponent) if exponent < 0 => Some(0),
                Some(exponent) if exponent > 64 => None,
                Some(_) => value
                    .re
                    .to_rational()
                    .round_to_nearest_integer()
                    .to_string()
                    .parse::<i64>()
                    .ok(),
            };
            if let Some(integer) = integer
                && p.close(&value, &p.i(integer), p.bits / 5)
            {
                return Err(Error::Unsupported("parameter specialization introduces an additional indicial resonance; choose a generic sample or prepare the exactly specialized system".into()));
            }
        }
    }
    Ok(())
}

pub(crate) fn valuation(a: &Atom, x: Symbol) -> Result<i64> {
    if a.is_zero() {
        return Ok(i64::MAX / 4);
    }
    // A rational function's trailing exponent, without expanding it.
    if let Some(order) = algebra::rational_valuation(a, x) {
        return Ok(order);
    }
    series_valuation(a, x)
}

/// [`valuation`] of a nonzero atom by its Laurent series.
pub(crate) fn series_valuation(a: &Atom, x: Symbol) -> Result<i64> {
    let s = a
        .series(x, 0, 1)
        .map_err(|e| Error::Unsupported(e.to_string()))?;
    s.get_trailing_exponent()
        .to_string()
        .parse()
        .map_err(|_| Error::Unsupported("noninteger matrix valuation".into()))
}

/// The leading Jordan chains of the generalized eigenspace of `lambda` of
/// a residue of rational numbers, as [`atom_leading`] writes them: kernels
/// from unique reduced echelon forms and exact products, so the same values.
fn rational_leading(
    residue: &[Vec<Rational>],
    lambda: &Rational,
    multiplicity: usize,
    context: &RunContext,
) -> Result<Vec<Vec<Vec<Atom>>>> {
    use algebra::rational_eigen as q;
    let mut nilpotent = residue.to_vec();
    for (i, row) in nilpotent.iter_mut().enumerate() {
        row[i] = &row[i] - lambda;
    }
    let mut power = nilpotent.clone();
    let mut generalized = Vec::new();
    for depth in 1..=multiplicity {
        context.cancellation.check()?;
        generalized = q::nullspace(power.clone());
        if generalized.len() == multiplicity {
            break;
        }
        if depth < multiplicity {
            power = q::matmul(&power, &nilpotent);
        }
    }
    if generalized.len() != multiplicity {
        return Err(Error::Numerical(
            "generalized eigenspace dimension mismatch".into(),
        ));
    }
    let mut leading = Vec::new();
    for vector in generalized {
        let mut column = Vec::new();
        let mut v = vector;
        for k in 0..multiplicity {
            context.cancellation.check()?;
            column.push(q::write_vector(&v));
            let scale = Rational::from((1, (k + 1) as i64));
            v = q::apply(&nilpotent, &v)
                .into_iter()
                .map(|value| &value * &scale)
                .collect();
            if v.iter().all(Rational::is_zero) {
                break;
            }
        }
        leading.push(column);
    }
    Ok(leading)
}

/// The leading Jordan chains of the generalized eigenspace of `lambda`,
/// on atoms.
fn atom_leading(
    residue: &[Vec<Atom>],
    lambda: &Atom,
    multiplicity: usize,
    context: &RunContext,
) -> Result<Vec<Vec<Vec<Atom>>>> {
    let n = residue.len();
    let mut nilpotent = residue.to_vec();
    for (i, row) in nilpotent.iter_mut().enumerate() {
        context.cancellation.check()?;
        row[i] = (&row[i] - lambda).together().cancel();
    }
    let mut power = nilpotent.clone();
    let mut generalized = Vec::new();
    // Once the kernel reaches the algebraic multiplicity it is the full
    // generalized eigenspace. Large repeated eigenvalues need not have
    // equally long Jordan chains.
    for depth in 1..=multiplicity {
        context.cancellation.check()?;
        generalized = algebra::nullspace(power.clone());
        if generalized.len() == multiplicity {
            break;
        }
        if depth < multiplicity {
            context.cancellation.check()?;
            power = algebra::matmul(&power, &nilpotent);
        }
    }
    if generalized.len() != multiplicity {
        return Err(Error::Numerical(
            "generalized eigenspace dimension mismatch".into(),
        ));
    }
    let mut leading = Vec::new();
    for vector in generalized {
        let mut column = Vec::new();
        let mut v = vector;
        for k in 0..multiplicity {
            context.cancellation.check()?;
            column.push(v.clone());
            v = (0..n)
                .map(|i| {
                    context.cancellation.check()?;
                    Ok(
                        ((0..n).fold(Atom::new(), |s, j| s + &nilpotent[i][j] * &v[j])
                            / Atom::num((k + 1) as i64))
                        .together()
                        .cancel(),
                    )
                })
                .collect::<Result<Vec<_>>>()?;
            if v.iter().all(|entry| entry.is_zero()) {
                break;
            }
        }
        leading.push(column);
    }
    Ok(leading)
}


impl DifferentialSystem {
    /// Remove higher poles when a diagonal integer-power shearing suffices.
    /// Returns shifts s such that original_y[i] = x^s[i] * normalized_y[i].
    pub fn diagonal_fuchsian_form(&self) -> Result<(Self, Vec<i64>)> {
        self.validate()?;
        let n = self.matrix.len();
        let orders = self
            .matrix
            .iter()
            .map(|row| {
                row.iter()
                    .map(|a| {
                        if a.is_zero() {
                            Ok(None)
                        } else {
                            valuation(a, self.variable).map(Some)
                        }
                    })
                    .collect::<Result<Vec<_>>>()
            })
            .collect::<Result<Vec<_>>>()?;
        let mut shifts = crate::integer_shearing::integer_potentials(&orders, 1, 10000, None)?;
        let minimum = *shifts.iter().min().unwrap();
        for s in &mut shifts {
            *s -= minimum;
        }
        if shifts.iter().any(|&s| s > 10000) {
            return Err(Error::Limit(
                "Fuchsian shearing exceeds 10000 powers".into(),
            ));
        }
        let x = Atom::var(self.variable);
        let transformation = (0..n)
            .map(|i| {
                (0..n)
                    .map(|j| {
                        if i == j {
                            x.clone().pow(shifts[i])
                        } else {
                            Atom::new()
                        }
                    })
                    .collect()
            })
            .collect::<Vec<Vec<_>>>();
        Ok((self.change_basis(&transformation)?, shifts))
    }
    /// Constant similarity built from the kernel filtration of the leading
    /// nilpotent coefficient. This exposes hidden triangular higher poles
    /// before integer-power shearing.
    pub fn nilpotent_leading_rotation(&self) -> Result<Vec<Vec<Atom>>> {
        self.validate()?;
        let n = self.matrix.len();
        let order = self
            .matrix
            .iter()
            .flatten()
            .map(|a| valuation(a, self.variable))
            .collect::<Result<Vec<_>>>()?
            .into_iter()
            .min()
            .unwrap();
        if order >= -1 {
            return Err(Error::InvalidInput("rotation needs a higher pole".into()));
        }
        let leading = self
            .matrix
            .iter()
            .map(|r| {
                r.iter()
                    .map(|a| {
                        Ok(a.series(self.variable, 0, order + 1)
                            .map_err(|e| Error::Unsupported(e.to_string()))?
                            .coefficient(Rational::from(order))
                            .unwrap_or_default())
                    })
                    .collect::<Result<Vec<_>>>()
            })
            .collect::<Result<Vec<_>>>()?;
        let mut power = leading.clone();
        let mut vectors = Vec::new();
        for _ in 0..n {
            for v in algebra::nullspace(power.clone()) {
                let mut trial = vectors.clone();
                trial.push(v.clone());
                if algebra::rref(trial).1.len() > vectors.len() {
                    vectors.push(v);
                }
            }
            if vectors.len() == n {
                break;
            }
            power = algebra::matmul(&power, &leading);
        }
        if vectors.len() != n {
            return Err(Error::Unsupported(
                "nonnilpotent irregular singularity".into(),
            ));
        }
        Ok((0..n)
            .map(|i| vectors.iter().map(|v| v[i].clone()).collect())
            .collect())
    }

    pub fn invert_variable(&self, new_variable: Symbol) -> Self {
        let z = Atom::var(new_variable);
        let rules = BTreeMap::from([(Atom::var(self.variable), z.clone().pow(-1))]);
        Self {
            variable: new_variable,
            matrix: self
                .matrix
                .iter()
                .map(|row| {
                    row.iter()
                        // Preserve original denominator domains until preparation
                        // collects them; normalization can cancel afterward.
                        .map(|a| -substitute(a, &rules) / z.clone().pow(2))
                        .collect()
                })
                .collect(),
        }
    }
    /// Exact residue for a system already in regular-singular form.
    pub fn residue(&self) -> Result<Vec<Vec<Atom>>> {
        self.residue_with_context(&RunContext::default())
    }

    fn residue_with_context(&self, context: &RunContext) -> Result<Vec<Vec<Atom>>> {
        self.validate()?;
        // Rational functions of the variable with rational coefficients: the
        // order and the coefficient of 1/x read from their fractions, the
        // same values (and atoms) as the series below give.
        if typed_eigenspaces()
            && let Some(fractions) = crate::normalize::fractions(self)
        {
            return fractions
                .iter()
                .map(|row| {
                    context.cancellation.check()?;
                    row.iter()
                        .map(|f| {
                            if crate::normalize::order_of(f) < -1 {
                                return Err(Error::Unsupported(
                                    "matrix needs a nontrivial Fuchsian basis transformation"
                                        .into(),
                                ));
                            }
                            Ok(crate::normalize::laurent(f, -1))
                        })
                        .collect()
                })
                .collect();
        }
        self.matrix
            .iter()
            .map(|row| {
                context.cancellation.check()?;
                row.iter()
                    .map(|a| {
                        if valuation(a, self.variable)? < -1 {
                            return Err(Error::Unsupported(
                                "matrix needs a nontrivial Fuchsian basis transformation".into(),
                            ));
                        }
                        let expansion = a
                            .series(self.variable, 0, 1)
                            .map_err(|e| Error::Unsupported(e.to_string()))?;
                        Ok(expansion
                            .coefficient(Rational::from(-1))
                            .unwrap_or_default())
                    })
                    .collect()
            })
            .collect()
    }

    /// Perform the exact work shared by numerical epsilon samples and precision
    /// refinements. Failed or cancelled preparations return no partial object.
    pub fn prepare_frobenius(&self, context: &RunContext) -> Result<PreparedFrobenius> {
        phase(context, "normalizing the exact Frobenius system")?;
        let clock = Clock::start();
        self.validate()?;
        let expressions = self.matrix.iter().flatten().cloned().collect::<Vec<_>>();
        let variables = expressions
            .iter()
            .flat_map(|a| a.get_all_symbols(true))
            .collect();
        // Collect before normalization so cancellable factors retain their domain.
        let nonzero_conditions =
            crate::physical_conditions::rational_denominator_conditions(&expressions, &variables)?;
        phase(
            context,
            format!(
                "collected the exact Frobenius denominator conditions ({} conditions, elapsed_ms: {})",
                nonzero_conditions.len(),
                clock.elapsed_ms()
            ),
        )?;
        let (normal, transformation) = self.fuchsian_form_with_context(None, context)?;
        phase(
            context,
            format!(
                "normalized the exact Frobenius system ({} masters, elapsed_ms: {})",
                self.matrix.len(),
                clock.elapsed_ms()
            ),
        )?;
        phase(context, "extracting the exact Frobenius residue")?;
        let clock = Clock::start();
        let residue = normal.residue_with_context(context)?;
        let n = residue.len();
        let blocks = normal.blocks()?;
        // At a fixed regulator sample the residue is a matrix of rational
        // numbers: its eigenvalues and eigenspaces are then built on rational
        // numbers ([`algebra::rational_eigen`]), the same values as the atom
        // path below writes, without its symbolic determinant.
        let numbers = typed_eigenspaces()
            .then(|| algebra::rational_eigen::read(&residue))
            .flatten();
        let mut roots = BTreeMap::new();
        for (index, block) in blocks.iter().enumerate() {
            phase(
                context,
                format!(
                    "factoring exact Frobenius indicial block {}/{}",
                    index + 1,
                    blocks.len()
                ),
            )?;
            if let Some(numbers) = &numbers {
                let diagonal = block
                    .iter()
                    .map(|&i| block.iter().map(|&j| numbers[i][j].clone()).collect())
                    .collect::<Vec<_>>();
                for (root, multiplicity) in algebra::rational_eigen::eigenvalues(&diagonal)? {
                    *roots.entry(Atom::num(root)).or_insert(0) += multiplicity;
                }
                continue;
            }
            let diagonal = block
                .iter()
                .map(|&i| block.iter().map(|&j| residue[i][j].clone()).collect())
                .collect::<Vec<_>>();
            for (root, multiplicity) in algebra::eigenvalues_on_atoms(&diagonal)? {
                *roots.entry(root).or_insert(0) += multiplicity;
            }
        }
        phase(
            context,
            format!(
                "factored the exact Frobenius indicial blocks ({} blocks, {} roots, {} path, elapsed_ms: {})",
                blocks.len(),
                roots.len(),
                if numbers.is_some() { "rational" } else { "atom" },
                clock.elapsed_ms()
            ),
        )?;
        let clock = Clock::start();
        let mut eigenspaces = Vec::new();
        for (index, (lambda, multiplicity)) in roots.iter().enumerate() {
            phase(
                context,
                format!(
                    "constructing exact Frobenius eigenspace {}/{}",
                    index + 1,
                    roots.len()
                ),
            )?;
            let leading = match &numbers {
                Some(numbers) => {
                    let lambda = Rational::try_from(lambda.as_view())
                        .map_err(|_| Error::Numerical("nonrational indicial root".into()))?;
                    rational_leading(numbers, &lambda, *multiplicity, context)?
                }
                None => atom_leading(&residue, lambda, *multiplicity, context)?,
            };
            eigenspaces.push(PreparedEigenspace {
                exponent: lambda.clone(),
                leading,
            });
        }
        phase(
            context,
            format!(
                "constructed the exact Frobenius eigenspaces ({n} masters, elapsed_ms: {})",
                clock.elapsed_ms()
            ),
        )?;
        context.cancellation.check()?;
        Ok(PreparedFrobenius {
            source: self.clone(),
            normal,
            transformation,
            blocks,
            eigenspaces,
            nonzero_conditions,
            rows: ExactRowsCell::default(),
            resonant: Default::default(),
        })
    }

    /// Construct all power/logarithm solutions. Rational indicial roots are kept
    /// exact; integer resonances use a coupled logarithmic recurrence.
    /// For repeated samples, use [`Self::prepare_frobenius`] once instead.
    pub fn frobenius(
        &self,
        p: Precision,
        values: &ahash::HashMap<Atom, C>,
        order: usize,
    ) -> Result<FrobeniusBasis> {
        let context = RunContext::default();
        self.prepare_frobenius(&context)?
            .evaluate(p, values, order, &context)
    }
}

/// Per-evaluation budget for the materialized basis. Keep the greatest
/// observed log width across all columns, since earlier columns stay live.
pub(super) struct FullBasisAdmission {
    p: Precision,
    order: usize,
    transform_span: usize,
    dimension: u128,
    retained_solvers: u128,
    log_width: std::cell::Cell<usize>,
    total_log_columns: std::cell::Cell<u128>,
    source_values: u128,
}

impl FullBasisAdmission {
    pub(super) fn new(prepared: &PreparedFrobenius, p: Precision, order: usize, strict: bool) -> Self {
        let n = prepared.source.matrix.len() as u128;
        let blocks = prepared
            .blocks
            .iter()
            .map(|b| (b.len() as u128).saturating_pow(2))
            .sum::<u128>();
        let mut solvers = n.saturating_pow(2).saturating_add(blocks);
        if prepared
            .eigenspaces
            .iter()
            .any(|space| space.leading.len() > 1)
        {
            solvers = solvers.saturating_mul(order as u128 + 1);
        }
        let widths = prepared.eigenspace_log_widths(order, strict);
        let max_width = widths.iter().map(|&(_, w)| w).max().unwrap_or(1);
        let total_log_columns: u128 = widths
            .iter()
            .map(|&(cols, w)| (cols as u128).saturating_mul(w as u128))
            .sum();
        Self {
            p,
            order,
            transform_span: prepared.transform_span(order),
            dimension: n,
            retained_solvers: solvers,
            log_width: std::cell::Cell::new(max_width),
            total_log_columns: std::cell::Cell::new(total_log_columns),
            source_values: 0,
        }
    }

    /// 'coupled' is the actual flattened dimension for the imminent dense
    /// singular solve. RREF retries may exceed the exact log bound due to
    /// numerical rank decisions, so never use that bound to admit a matrix.
    fn peak_bytes(&self, coupled: usize) -> u128 {
        let n = self.dimension;
        let matrix = n.saturating_pow(2);
        let span = self.transform_span as u128;
        let length = (self.order as u128).saturating_add(1).saturating_add(span);
        let column = length
            .saturating_mul(n)
            .saturating_mul(self.log_width.get() as u128);
        let all_columns = length
            .saturating_mul(n)
            .saturating_mul(self.total_log_columns.get());
        let solve = (coupled as u128)
            .saturating_pow(2)
            .saturating_mul(8)
            .max(matrix.saturating_mul(2));
        let recurrence = self.retained_solvers.saturating_add(solve);
        let transformation = if span == 0 {
            0
        } else {
            column.saturating_add(matrix.saturating_mul(span.saturating_add(1)))
        };
        self.source_values
            .saturating_add(all_columns)
            .saturating_add(recurrence.max(transformation))
            .saturating_mul(crate::series_limits::complex_bytes(self.p))
    }

    fn matrix(&self, size: usize) -> Result<()> {
        crate::series_limits::admit_bytes(
            self.order,
            self.peak_bytes(size),
            "full Frobenius resonant workspace",
        )
    }

    fn column(&self, logs: usize) -> Result<()> {
        if logs > self.log_width.get() {
            let previous_width = self.log_width.replace(logs);
            let extra = (logs - previous_width) as u128;
            let previous_total = self.total_log_columns.replace(
                self.total_log_columns
                    .get()
                    .saturating_add(extra.saturating_mul(self.dimension)),
            );
            if let Err(error) = crate::series_limits::admit_bytes(
                self.order,
                self.peak_bytes(0),
                "full Frobenius log growth",
            ) {
                self.log_width.set(previous_width);
                self.total_log_columns.set(previous_total);
                return Err(error);
            }
        }
        Ok(())
    }
}

impl PreparedFrobenius {
    fn identity_transformation(&self) -> bool {
        self.transformation.iter().enumerate().all(|(i, row)| {
            row.iter().enumerate().all(|(j, entry)| {
                if i == j {
                    entry.is_one()
                } else {
                    entry.is_zero()
                }
            })
        })
    }

    /// Exact power span `high - low` of the basis transformation truncated at
    /// `order`, capped at 256 (matching `TransformTerms::span`). Avoids
    /// expanding huge series when `order > 256` by falling back to 256 if any
    /// entry reaches power 256.
    fn transform_span(&self, order: usize) -> usize {
        if self.identity_transformation() {
            return 0;
        }
        let probe_order = order.min(256);
        let (mut low, mut high) = (0_i64, 0_i64);
        for row in &self.transformation {
            for entry in row.iter().filter(|entry| !entry.is_zero()) {
                let Ok(series) = entry.series(self.source.variable, 0, probe_order as i64 + 1)
                else {
                    return 256;
                };
                for (power, _) in series.terms() {
                    let Ok(shift) = power.to_string().parse::<i64>() else {
                        return 256;
                    };
                    if order > 256 && shift >= 256 {
                        return 256;
                    }
                    low = low.min(shift);
                    high = high.max(shift);
                    if high - low >= 256 {
                        return 256;
                    }
                }
            }
        }
        (high - low) as usize
    }

    /// Per-eigenspace `(columns, reachable_log_width)` bounds up to `order`.
    fn eigenspace_log_widths(&self, order: usize, strict: bool) -> Vec<(usize, usize)> {
        if strict {
            // Strict endpoint evaluation does not enforce generic exponents.
            let n = self.source.matrix.len();
            return self
                .eigenspaces
                .iter()
                .map(|space| (space.leading.len(), n))
                .collect();
        }
        let widths = self
            .eigenspaces
            .iter()
            .map(|space| space.leading.iter().map(Vec::len).max().unwrap_or(1))
            .collect::<Vec<_>>();
        self.eigenspaces
            .iter()
            .zip(&widths)
            .map(|(space, &initial)| {
                let width = self
                    .eigenspaces
                    .iter()
                    .zip(&widths)
                    .filter(|(other, _)| {
                        let offset = (&other.exponent - &space.exponent).together().cancel();
                        offset
                            .to_string()
                            .parse::<usize>()
                            .is_ok_and(|k| k > 0 && k <= order)
                    })
                    .fold(initial, |width, (_, &additional)| {
                        width.saturating_add(additional)
                    });
                (space.leading.len(), width)
            })
            .collect()
    }

    /// At a positive resonant order k, forcing a Jordan block of size m at
    /// lambda+k can add at most m logarithms: solving (d/dlog(x)+N)y=f
    /// requires at most m integrations before N^m vanishes. Nonresonant
    /// orders cannot increase polynomial log degree. The prepared leading
    /// vectors span each generalized eigenspace, hence their maximal log
    /// width is the block's nilpotency index. This bounds the retained basis;
    /// each actual coupled allocation is checked as well, including retries.
    #[cfg_attr(not(test), allow(dead_code))]
    fn full_log_width(&self, order: usize, strict: bool) -> usize {
        self.eigenspace_log_widths(order, strict)
            .into_iter()
            .map(|(_, w)| w)
            .max()
            .unwrap_or(1)
    }

    #[cfg(test)]
    fn estimated_numerical_peak_bytes(&self, p: Precision, order: usize, strict: bool) -> u128 {
        FullBasisAdmission::new(self, p, order, strict).peak_bytes(0)
    }

    /// Original exact connection, including expressions before rational cancellation.
    pub fn system(&self) -> &DifferentialSystem {
        &self.source
    }

    /// Fuchsian connection used by the recurrence.
    pub fn normalized_system(&self) -> &DifferentialSystem {
        &self.normal
    }

    /// Exact transformation with original_y = T * normalized_y.
    pub fn basis_transformation(&self) -> &[Vec<Atom>] {
        &self.transformation
    }

    /// Original rational denominator restrictions. A singular expansion center
    /// is allowed; a parameter sample must not annihilate a whole restriction.
    pub fn nonzero_conditions(&self) -> &[Atom] {
        &self.nonzero_conditions
    }

    /// Distinct exact indicial exponents before the final basis transformation.
    pub fn exponents(&self) -> impl ExactSizeIterator<Item = &Atom> {
        self.eigenspaces.iter().map(|space| &space.exponent)
    }

    /// Evaluate with a fresh numerical workspace. The exact preparation can be
    /// shared concurrently across epsilon samples, precisions and series orders.
    pub fn evaluate(
        &self,
        p: Precision,
        values: &ahash::HashMap<Atom, C>,
        order: usize,
        context: &RunContext,
    ) -> Result<FrobeniusBasis> {
        self.evaluate_with_policy(p, values, order, context, false, false)
    }

    /// [`Self::evaluate`] with the recurrence's right-hand sides summed in
    /// fixed-width arithmetic where they fit. The coefficients are as
    /// accurate but round differently: one that `evaluate` leaves an exact
    /// zero can be a nonzero below the rounding. For a basis whose readers
    /// judge coefficients against tolerances or a refined basis, never for
    /// one read by an exact-zero test such as [`project_limit`]'s, nor for
    /// the refined basis itself ([`Self::evaluate_refined`]).
    pub(crate) fn evaluate_with_fixed_sums(
        &self,
        p: Precision,
        values: &ahash::HashMap<Atom, C>,
        order: usize,
        context: &RunContext,
    ) -> Result<FrobeniusBasis> {
        self.evaluate_with_policy(p, values, order, context, false, true)
    }

    /// The basis a refined check of [`project_limit_terms`] reads: the MPFR
    /// sums of [`Self::evaluate`]. The check judges an analytically zero
    /// entry by how it shrinks with the precision, and the MPFR sums leave
    /// one at an exact zero or at a residual that shrinks with `p`. The
    /// fixed-width sums' residuals need not: D2603's 109-master single-mass
    /// flow (`4c931b753bc1`, power -4, log 1) had one entry at 1.5e-458 at
    /// 518 bits and 9.0e-477 at 777 on them, and 2.2e-693 at 777 on the
    /// MPFR sums.
    pub(crate) fn evaluate_refined(
        &self,
        p: Precision,
        values: &ahash::HashMap<Atom, C>,
        order: usize,
        context: &RunContext,
    ) -> Result<FrobeniusBasis> {
        self.evaluate(p, values, order, context)
    }

    /// Endpoint admission must not erase a small divergent logarithmic sector.
    /// Keep every nonzero numerical row and test no exponent for a numerical
    /// near-resonance. Resonant equations take the zero tests of
    /// [`resonant`] as in [`Self::evaluate`]: an exact-zero test on rounded
    /// values takes every residue of the rounding for a pivot or an
    /// inconsistency, and an undecided test is `InsufficientPrecision`.
    /// Independent profiles remain necessary: this strict policy is not an
    /// exact arithmetic certificate.
    pub(crate) fn evaluate_endpoint(
        &self,
        p: Precision,
        values: &ahash::HashMap<Atom, C>,
        order: usize,
        context: &RunContext,
    ) -> Result<FrobeniusBasis> {
        self.evaluate_with_policy(p, values, order, context, true, false)
    }

    fn evaluate_with_policy(
        &self,
        p: Precision,
        values: &ahash::HashMap<Atom, C>,
        order: usize,
        context: &RunContext,
        strict: bool,
        fixed_sums: bool,
    ) -> Result<FrobeniusBasis> {
        crate::path_ledger::count(crate::path_ledger::Path::BasisFull);
        let clock = Clock::start();
        let mut admission = FullBasisAdmission::new(self, p, order, strict);
        let (rows, source_values) =
            self.numerical_rows(p, values, order, context, strict, Some(&admission))?;
        admission.source_values = source_values;
        let basis = self.numerical_recurrence(
            p,
            values,
            order,
            context,
            strict,
            fixed_sums,
            &rows.prepared,
            &admission,
        )?;
        let (n, elapsed_ms) = (self.source.matrix.len(), clock.elapsed_ms());
        // Report only evaluations worth a line: a fit evaluates small
        // systems thousands of times. The basis is finished, so this is no
        // point to cancel at: a cancellation requested now is the caller's
        // to honour at its next step, and must not discard the basis.
        if reports_evaluation(n, elapsed_ms) {
            let _ = context.emit(Progress::Stage {
                name: format!(
                    "evaluated the prepared Frobenius recurrence ({n} masters, order {order}, elapsed_ms: {elapsed_ms})"
                ),
            });
        }
        Ok(basis)
    }

    fn numerical_rows(
        &self,
        p: Precision,
        values: &ahash::HashMap<Atom, C>,
        order: usize,
        context: &RunContext,
        strict: bool,
        full_basis: Option<&FullBasisAdmission>,
    ) -> Result<(std::sync::Arc<ExactRows>, u128)> {
        phase(context, "evaluating the prepared Frobenius recurrence")?;
        let solution_peak = if let Some(admission) = full_basis {
            admission.peak_bytes(0)
        } else {
            streaming::StreamingAdmission::estimated_column_bytes(
                p,
                self.source.matrix.len(),
                order,
                self.eigenspaces
                    .iter()
                    .flat_map(|space| &space.leading)
                    .map(Vec::len)
                    .max()
                    .unwrap_or(1),
                self.identity_transformation(),
            )
        };
        crate::series_limits::admit_bytes(order, solution_peak, "Frobenius expansion")?;
        // Reuse the finite-row owner for a dense source-storage estimate before
        // any high-precision coefficient conversion. Sparse high polynomial
        // powers can otherwise dwarf the retained solution series.
        let rows = self.exact_rows(context)?;
        let (source_values, condition_values) = (rows.source_values, rows.condition_values);
        crate::series_limits::admit_bytes(
            order,
            solution_peak.saturating_add(
                source_values
                    .saturating_add(condition_values)
                    .saturating_mul(crate::series_limits::complex_bytes(p)),
            ),
            "Frobenius expansion with finite source rows",
        )?;
        for condition in &self.nonzero_conditions {
            context.cancellation.check()?;
            let coefficients = polynomial_coefficients(condition, self.source.variable, p, values)?;
            if coefficients
                .iter()
                .all(|coefficient| coefficient == &p.zero())
            {
                return Err(Error::Numerical(
                    "parameter sample annihilates an original Frobenius denominator condition"
                        .into(),
                ));
            }
        }
        if !strict {
            ensure_generic_exponents(&self.exponents().collect::<Vec<_>>(), p, values)?;
        }
        Ok((rows, source_values.saturating_add(condition_values)))
    }

    /// The exact rows of [`Self::numerical_rows`], built once per preparation.
    fn exact_rows(&self, context: &RunContext) -> Result<std::sync::Arc<ExactRows>> {
        if let Some(rows) = self.rows.0.get() {
            return Ok(rows.clone());
        }
        let x = Atom::var(self.normal.variable);
        let rows = self
            .normal
            .matrix
            .iter()
            .map(|row| {
                row.iter()
                    .map(|entry| (entry * &x).together().cancel())
                    .collect()
            })
            .collect::<Vec<Vec<_>>>();
        let prepared = crate::ode::prepared::PreparedRows::new(self.normal.variable, &rows, context)?;
        drop(rows);
        let source_values = prepared
            .polynomial_storage_values(context)?
            .saturating_mul(4);
        let mut condition_values = 0_u128;
        for condition in &self.nonzero_conditions {
            context.cancellation.check()?;
            let length = crate::ode::polynomial_coefficient_terms(condition, self.source.variable)?
                .iter()
                .map(|(degree, _)| *degree as u128 + 1)
                .max()
                .unwrap_or(1);
            condition_values = condition_values.max(length);
        }
        let rows = std::sync::Arc::new(ExactRows {
            prepared,
            source_values,
            condition_values,
        });
        Ok(self.rows.0.get_or_init(|| rows).clone())
    }
}

impl FrobeniusBasis {
    pub(crate) fn validate(&self) -> Result<()> {
        let n = self.columns.len();
        if n == 0
            || self.columns.iter().any(|c| {
                c.coefficients.is_empty()
                    || c.coefficients
                        .iter()
                        .any(|logs| logs.is_empty() || logs.iter().any(|row| row.len() != n))
            })
        {
            return Err(Error::InvalidInput(
                "Frobenius coefficient dimensions".into(),
            ));
        }
        if self
            .columns
            .iter()
            .flat_map(|c| &c.coefficients)
            .flatten()
            .flatten()
            .any(|value| !self.precision.finite(value))
        {
            return Err(Error::Numerical("nonfinite Frobenius coefficient".into()));
        }
        Ok(())
    }
    pub fn evaluate(&self, z: &C, values: &ahash::HashMap<Atom, C>) -> Result<Vec<Vec<C>>> {
        self.evaluate_with_winding(z, values, 0)
    }

    /// Evaluate on the logarithm branch `log(z) + 2*pi*i*winding`. The same
    /// logarithm determines fractional powers and all explicit logarithms.
    /// Winding is local about the expansion center, not a contour planner.
    pub fn evaluate_with_winding(
        &self,
        z: &C,
        values: &ahash::HashMap<Atom, C>,
        winding: i32,
    ) -> Result<Vec<Vec<C>>> {
        self.validate()?;
        let p = self.precision;
        let log = evaluate::logarithm(p, z, winding)?;
        let n = self.columns.len();
        let mut matrix = vec![vec![p.zero(); n]; n];
        for (j, column) in self.columns.iter().enumerate() {
            for (i, value) in evaluate::column_value(p, z, &log, values, column)?
                .into_iter()
                .enumerate()
            {
                matrix[i][j] = value;
            }
        }
        Ok(matrix)
    }
    /// The fundamental matrix at `z` (zero winding) split at power `cut`:
    /// `(truncated, tail)`, where `truncated + tail` is [`Self::evaluate`].
    /// Both parts come from one pass over the coefficients.
    pub(crate) fn evaluate_split(
        &self,
        z: &C,
        values: &ahash::HashMap<Atom, C>,
        cut: usize,
    ) -> Result<(Vec<Vec<C>>, Vec<Vec<C>>)> {
        self.validate()?;
        let p = self.precision;
        let log = evaluate::logarithm(p, z, 0)?;
        let n = self.columns.len();
        let mut low = vec![vec![p.zero(); n]; n];
        let mut high = vec![vec![p.zero(); n]; n];
        for (j, column) in self.columns.iter().enumerate() {
            let (a, b) = evaluate::column_value_split(p, z, &log, values, column, cut)?;
            for (i, (a, b)) in a.into_iter().zip(b).enumerate() {
                low[i][j] = a;
                high[i][j] = b;
            }
        }
        Ok((low, high))
    }
    pub fn match_values(
        &self,
        z: &C,
        values: &[C],
        parameters: &ahash::HashMap<Atom, C>,
    ) -> Result<Vec<C>> {
        solve(
            self.precision,
            self.evaluate(z, parameters)?,
            values.to_vec(),
        )
    }
    /// Select the constant Taylor coefficient in dimensional regularization.
    /// Nonconstant epsilon-dependent powers are discarded before epsilon fitting.
    pub fn physical_limit(&self, constants: &[C], epsilon: Symbol) -> Result<Vec<C>> {
        self.validate()?;
        let n = self.columns.len();
        (0..n)
            .map(|i| {
                let weights = (0..n)
                    .map(|j| Atom::num(i64::from(i == j)))
                    .collect::<Vec<_>>();
                project_limit(
                    self,
                    constants,
                    &weights,
                    epsilon,
                    symbol!("symbolica_amflow::endpoint_projection"),
                    &ahash::HashMap::default(),
                )
            })
            .collect()
    }
}

pub(crate) fn project_limit(
    basis: &FrobeniusBasis,
    constants: &[C],
    weights: &[Atom],
    epsilon: Symbol,
    eta: Symbol,
    parameters: &ahash::HashMap<Atom, C>,
) -> Result<C> {
    project_limit_at_digits(
        basis,
        constants,
        weights,
        epsilon,
        eta,
        parameters,
        basis.precision.bits / 5,
    )
}

pub(crate) fn project_limit_at_digits(
    basis: &FrobeniusBasis,
    constants: &[C],
    weights: &[Atom],
    epsilon: Symbol,
    eta: Symbol,
    parameters: &ahash::HashMap<Atom, C>,
    check_digits: u32,
) -> Result<C> {
    let projected = project_limit_terms(
        basis,
        constants,
        None,
        weights,
        epsilon,
        eta,
        parameters,
        check_digits,
        None,
    )?;
    // A sealed projection has no precision retry to resolve an ambiguous
    // bucket: every uncancelled divergence is an accuracy failure. Prefer a
    // definite divergence in the message when both are present.
    if let Some(divergence) = projected
        .divergences
        .iter()
        .find(|d| !d.ambiguous)
        .or_else(|| projected.divergences.first())
    {
        crate::path_ledger::count(crate::path_ledger::Path::DivergenceSealed);
        return Err(Error::Accuracy(divergence.message.clone()));
    }
    Ok(projected.value)
}

/// An uncancelled divergent coefficient of a physical-limit projection.
#[derive(Debug)]
pub(crate) struct Divergence {
    pub(crate) message: String,
    /// Decimal digits by which its terms cancelled: `log10` of the sum of
    /// their magnitudes over the coefficient norm. Zero when nothing cancelled.
    pub(crate) cancelled_digits: f64,
    /// Decimal digits by which the coefficient norm exceeds the tolerance.
    pub(crate) excess_digits: f64,
    /// The bucket is within what noise in the constants at the transport
    /// tolerance could leave there (`|w f| max|c|`), but neither cancelled
    /// through the check digits nor within the constants' own accuracy
    /// and truncation uncertainty: it might be a numerical zero carried
    /// from imprecise boundary data or a genuine tiny pole such as
    /// `10^-100 / eta`. Only a higher-precision repetition can tell: a
    /// numerical zero shrinks, a pole persists.
    pub(crate) ambiguous: bool,
    /// Identity of the bucket (`power`, `log`) and `log10` of its norm, to
    /// compare across precision retries.
    pub(crate) bucket: (Rational, usize),
    pub(crate) amplitude_digits: f64,
    /// Decimal digits by which the coefficient norm lies below `|w f|
    /// max|c|`, what the bucket's weights give at the largest constant: the
    /// cancellation that happened while matching its constants rather than
    /// among its terms. An analytically zero constant matched from values
    /// accurate only to the transport tolerance leaves its bucket many
    /// digits below that size; a pole of a constant of the largest
    /// constants' size does not, and neither does a tiny weight on the
    /// largest constant (`10^-100 / eta` on `y = 1`). Zero when the norm is
    /// at least that size.
    pub(crate) suppressed_digits: f64,
    /// `log10` of the projection's scale, `max(scale, 1)` (the sum of the
    /// magnitudes of the finite part's terms, at least one): the size the
    /// check ceiling is relative to. A bucket far below it is negligible
    /// beside the finite part, whatever its weights
    /// (`engine::Ambiguity::resolve_definite`).
    pub(crate) scale_digits: f64,
    /// The largest term of the bucket: its endpoint column and `log10` of
    /// its constant relative to the largest constant (`None` if no column
    /// entered). For diagnostics only.
    pub(crate) dominant: Option<(usize, f64)>,
}

/// A physical limit together with the same projection of an independent
/// reference constant vector.
pub(crate) struct ProjectedLimit {
    pub(crate) value: C,
    /// The same finite-part projection of the reference constants.
    pub(crate) reference: Option<C>,
    /// Sum of the magnitudes of all terms added into `value`, the scale of
    /// its cancellation.
    pub(crate) scale: Float,
    /// Uncancelled divergences of `value` above the check tolerance, in
    /// `(power, log)` order.
    pub(crate) divergences: Vec<Divergence>,
}

/// The same endpoint basis evaluated at higher precisions, each built on
/// first use: refinement `1` at more bits, and refinement `2` at more again.
/// A projection asks for the first only when a divergent bucket fails, and
/// for the second only when the first did not settle it (see
/// [`project_limit_terms`]).
pub(crate) type RefinedBasis<'a> = &'a dyn Fn(u32) -> Result<&'a FrobeniusBasis>;

/// The lowest series order at which [`PreparedFrobenius::evaluate`] gives a
/// basis whose projection onto every target in `weights` is identical to
/// that of an evaluation at `maximum`, never more than `maximum`.
///
/// A projection reads, per column of physical exponent `lambda` and target
/// weight of `eta`-valuation `v`, only the coefficients of index
/// `0..=floor(-lambda) - v`: higher indices land at positive powers. The
/// recurrence, the basis transformation and the exponent lifting are causal
/// (index `m` of an evaluation at order `N >= m` is computed from indices
/// `<= m` only, by the same operations in the same order), so every index
/// up to the returned order is bit-identical to the evaluation at
/// `maximum`. The retained length exceeds each index read, so the
/// projection's length check passes exactly when it did on `basis`.
///
/// Columns and weights are skipped as the projection skips them: exponents
/// depending on `epsilon`, nonphysical exponents and zero weights. Any
/// quantity the projection itself could not index falls back to `maximum`.
pub(crate) fn limit_projection_order(
    basis: &FrobeniusBasis,
    weights: &[Vec<Atom>],
    epsilon: Symbol,
    eta: Symbol,
    maximum: usize,
) -> usize {
    let mut valuations = Vec::new();
    for weight in weights.iter().flatten() {
        if weight.is_zero() {
            continue;
        }
        match valuation(weight, eta) {
            Ok(value) => valuations.push(value),
            Err(_) => return maximum,
        }
    }
    let Some(&lowest) = valuations.iter().min() else {
        return 0;
    };
    let mut order = 0_usize;
    for column in &basis.columns {
        if !column.exponent.derivative(epsilon).is_zero() {
            continue;
        }
        let Ok(lambda) = physical_exponent(&column.exponent) else {
            continue;
        };
        let Ok(through) = (-lambda).floor().to_string().parse::<i64>() else {
            return maximum;
        };
        // The lowest valuation reads the most coefficients of this column.
        let Some(needed) = through.checked_sub(lowest) else {
            return maximum;
        };
        if needed < 0 {
            continue;
        }
        let Ok(needed) = usize::try_from(needed) else {
            return maximum;
        };
        order = order.max(needed);
        if order >= maximum {
            return maximum;
        }
    }
    order
}

/// Per-bucket sums of one projection.
struct BucketSums {
    terms: BTreeMap<(Rational, usize), C>,
    magnitudes: BTreeMap<(Rational, usize), Float>,
    factors: BTreeMap<(Rational, usize), Float>,
    uncertainties: BTreeMap<(Rational, usize), Float>,
    /// Per divergent bucket, its largest term: the column, the term's
    /// magnitude and its constant's norm (diagnostics only).
    dominant: BTreeMap<(Rational, usize), (usize, Float, Float)>,
    largest: Float,
    reference_value: C,
    scale: Float,
}

/// Project `constants` (and, in the same pass, `reference`) onto the
/// physical limit. Divergence cancellation is checked for `constants` only
/// and reported rather than raised, so a caller can first decide whether
/// the constants themselves were accurate.
///
/// A numerical endpoint basis entry that vanishes analytically is left at
/// the rounding of the recurrence and basis transformation that built it;
/// times a nonzero constant it looks like a pole. With a `refined` basis, a
/// bucket that fails at the working precision yet lies within the check
/// ceiling (`tol * max(scale, 1)`) is projected again on the basis evaluated
/// at more bits, with the same constants: it is the basis's rounding, and
/// zero, if it shrank by at least half the added bits.
///
/// That presumes the rounding at the working precision is about its
/// precision's. The fixed-width sums can leave it far below
/// (`PreparedFrobenius::evaluate_with_fixed_sums`): D2603's 36-master
/// boundary flow (epsilon = -1/100000) had an analytically zero entry of
/// 1.36e-312 at 518 bits, about `2^-1037`, and 3.66e-235 at 777. Its
/// 109-master single-mass flow had one at about 1.5e-458 at 518 bits and
/// 9.0e-477 at 777, both on the fixed-width sums: 60 bits less, not the 129
/// the check asks. The refined bases take the MPFR sums
/// (`PreparedFrobenius::evaluate_refined`), whose residuals shrink with the
/// precision (2.2e-693 at 777 bits there). A bucket that the first
/// refinement changed by more than a factor of two without settling it,
/// still within the ceiling, is projected once more on the second, and is
/// zero if it shrank by at least half the bits added between the two
/// refinements. A genuine entry is the same at every precision and passes
/// neither; one the transport precision resolved changes by far less than a
/// factor of two, so it never builds the second refinement.
///
/// A bucket above the ceiling or a genuine pole (a nonzero entry, or a tiny
/// nonzero constant) does not pass and is classified as before. Every
/// remaining failing divergent bucket is reported in `divergences`.
///
/// The constants' own uncertainty is the rounding of the basis precision:
/// constants given exactly. See [`project_limit_terms_at_accuracy`] for
/// constants that are only as accurate as an evaluation's working precision.
#[allow(clippy::too_many_arguments)]
pub(crate) fn project_limit_terms(
    basis: &FrobeniusBasis,
    constants: &[C],
    reference: Option<&[C]>,
    weights: &[Atom],
    epsilon: Symbol,
    eta: Symbol,
    parameters: &ahash::HashMap<Atom, C>,
    check_digits: u32,
    refined: Option<RefinedBasis<'_>>,
) -> Result<ProjectedLimit> {
    project_limit_terms_at_accuracy(
        basis,
        constants,
        reference,
        weights,
        epsilon,
        eta,
        parameters,
        check_digits,
        refined,
        None,
    )
}

/// [`project_limit_terms`] for constants matched from values that are
/// accurate only to `accuracy` bits relative to the largest constant: the
/// working precision (`digits + guard_digits`) of an ordinary evaluation.
/// Its transport is checked at `max(digits + 8, digits + guard_digits - 10)`
/// digits, and its arithmetic guard digits are scratch that never tighten a
/// target. Each constant's own uncertainty is then at least
/// `2^(16 - accuracy) max|c|` (`10^-working max|c|`, since
/// [`Precision::decimal`] adds 16 bits) rather than the rounding of the
/// larger arithmetic precision.
///
/// An analytically zero constant matched from such values is left at the
/// accuracy of the transport and boundary data, not at the arithmetic
/// rounding: more arithmetic digits do not shrink it, and a refined basis
/// (same constants) does not either. Within that uncertainty no evaluation
/// at this accuracy can tell it from zero, so the bucket it feeds is
/// accepted exactly as a bucket within the arithmetic rounding always was.
///
/// The acceptance is still `|bucket| <= sum_j |w f_j| delta_j`, capped at
/// the check ceiling, with `delta_j` only ever larger than before and the
/// projected value untouched. A tiny weight on a nonzero constant that is
/// the only term of its bucket (`10^-100/eta` on `y = 1`) stays uncancelled:
/// its own uncertainty scales with the same tiny weight. If another weight
/// of the bucket multiplies a constant that is zero to working precision
/// (`(10^-100/eta, 1/eta)` on `(1, ~0)`), that constant's uncertainty
/// `10^-working max|c|` covers the tiny pole below the working precision,
/// the same accepted semantics as the next case. A tiny nonzero constant on a divergent weight
/// (`(10^-100, 1)` on `(1/eta, 1)`) is accepted as a numerical zero only
/// below the working precision, such as in a 60-digit evaluation, whose
/// finite value is the same either way; above it, it stays ambiguous and
/// is retried by its excess over the working precision.
/// `None`, or an `accuracy` at or above the basis precision, is
/// [`project_limit_terms`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn project_limit_terms_at_accuracy(
    basis: &FrobeniusBasis,
    constants: &[C],
    reference: Option<&[C]>,
    weights: &[Atom],
    epsilon: Symbol,
    eta: Symbol,
    parameters: &ahash::HashMap<Atom, C>,
    check_digits: u32,
    refined: Option<RefinedBasis<'_>>,
    accuracy: Option<u32>,
) -> Result<ProjectedLimit> {
    basis.validate()?;
    let p = basis.precision;
    let BucketSums {
        mut terms,
        magnitudes,
        factors,
        uncertainties,
        dominant,
        largest,
        reference_value,
        scale,
    } = bucket_sums(
        basis, constants, reference, weights, epsilon, eta, parameters, accuracy,
    )?;
    let mut refined_terms: Option<RefinedSums> = None;
    let mut further_terms: Option<RefinedSums> = None;
    // The terms of `basis` refined to more bits: none (at `p.bits`) for a
    // refinement no more precise than `bits` or of another structure
    // ([`same_structure`]), and whether it trimmed a trailing logarithm row
    // that `basis` keeps ([`trimmed_logs`]).
    let refined_sums = |fine: &FrobeniusBasis, bits: u32| -> Result<RefinedSums> {
        Ok(
            if fine.precision.bits >= bits + 2 && same_structure(fine, basis) {
                let sums = bucket_sums(fine, constants, None, weights, epsilon, eta, parameters, None)?;
                (fine.precision.bits, sums.terms, trimmed_logs(fine, basis))
            } else {
                (p.bits, BTreeMap::new(), false)
            },
        )
    };
    // A bucket's sum on a refined basis (Review E9 L1): its terms' sum, or
    // an exact zero (`Some(None)`) when no term entered it and the refined
    // basis trimmed a trailing logarithm row as certified zero, the only way
    // a refined basis of the structure of `basis` misses one of its
    // buckets. Without such a row a missing bucket is not judged (`None`),
    // never taken for an exact zero.
    let entered = |sums: &RefinedSums, key: &(Rational, usize)| -> Option<Option<C>> {
        match sums.1.get(key) {
            Some(value) => Some(Some(value.clone())),
            None => sums.2.then_some(None),
        }
    };
    // Whether a bucket of norm `before` at `from` bits shrank by at least
    // half the added bits at `to` bits, where it is `after` (`None`: an
    // exact zero).
    let shrank = |before: &Float, from: u32, after: Option<&C>, to: u32| -> bool {
        let shrink = p.powi(&p.i(2), -i64::from((to - from) / 2)).re;
        let after = after.map_or_else(|| p.real(0), |v| p.norm(v));
        after <= before.clone() * &shrink
    };
    // A divergent bucket is accepted as zero only if nothing entered it,
    // or its sum is within the tolerance of the physical value's scale (at
    // least one) and either
    // - cancelled through the check digits among its own terms, or
    // - within its constants' own uncertainty (the rounding of the basis
    //   precision, or of the evaluation's working precision when `accuracy`
    //   is given, relative to the largest constant, or the change from the
    //   reference constants).
    // A sum within only what noise at the tolerance in every constant
    // could leave (`|w f| max|c|`) is ambiguous: a tiny weight on a nonzero
    // constant, such as `10^-100/eta` beside a unit constant, looks the
    // same as an imprecise zero. It is reported as such, and the caller
    // repeats it at higher precision or rejects it.
    let tolerance = p.tolerance(check_digits);
    let finite_scale = if scale > p.real(1) {
        scale.clone()
    } else {
        p.real(1)
    };
    let smaller = |a: &Float, b: &Float| if a < b { a.clone() } else { b.clone() };
    let mut divergences = Vec::new();
    for ((power, log), value) in &terms {
        if *power < Rational::zero() || *log > 0 {
            let key = (power.clone(), *log);
            let magnitude = &magnitudes[&key];
            if *magnitude == p.real(0) {
                continue;
            }
            let zero = p.real(0);
            let noise = factors
                .get(&key)
                .map_or_else(|| p.real(0), |f| f.clone() * &largest);
            let uncertainty = uncertainties.get(&key).unwrap_or(&zero);
            let ceiling = tolerance.clone() * &finite_scale;
            let cancelled = smaller(&(tolerance.clone() * magnitude), &ceiling);
            let own = smaller(uncertainty, &ceiling);
            let allowed = smaller(&(tolerance.clone() * &noise), &ceiling);
            let norm = p.norm(value);
            if norm <= cancelled || norm <= own {
                continue;
            }
            if norm <= ceiling
                && let Some(refine) = refined
            {
                if refined_terms.is_none() {
                    refined_terms = Some(refined_sums(refine(1)?, p.bits)?);
                }
                if let Some(sums) = &refined_terms
                    && sums.0 >= p.bits + 2
                    && let Some(fine) = entered(sums, &key)
                {
                    let bits = sums.0;
                    if shrank(&norm, p.bits, fine.as_ref(), bits) {
                        continue;
                    }
                    // Changed by more than a factor of two on the first
                    // refinement, yet not shrunk by half its bits: the
                    // rounding at `p` was not about its precision's. Judge
                    // the shrink between the two refinements instead.
                    let fine = fine.map_or_else(|| p.real(0), |v| p.norm(&v));
                    let two = p.real(2);
                    if (fine > norm.clone() * &two || fine.clone() * &two < norm) && fine <= ceiling {
                        if further_terms.is_none() {
                            further_terms = Some(refined_sums(refine(2)?, bits)?);
                        }
                        if let Some(finer) = &further_terms
                            && finer.0 >= bits + 2
                            && let Some(value) = entered(finer, &key)
                            && shrank(&fine, bits, value.as_ref(), finer.0)
                        {
                            continue;
                        }
                    }
                }
            }
            let ambiguous = norm <= allowed;
            let reference = if ambiguous {
                if own > cancelled {
                    own.clone()
                } else {
                    cancelled.clone()
                }
            } else {
                allowed.clone()
            };
            let digits = crate::frobenius::defect::log10_ratio;
            let suppressed_digits = if noise > zero {
                digits(&noise, &norm).max(0.0)
            } else {
                0.0
            };
            let dominant = dominant.get(&key).map(|(column, _, constant)| {
                (*column, digits(constant, &largest))
            });
            divergences.push(Divergence {
                message: format!(
                    "{} physical endpoint divergence at power {power}, log {log}: coefficient norm {norm:.3e}, cancelled to {cancelled:.3e}, own uncertainty {own:.3e}, allowed {allowed:.3e} (tolerance {tolerance:.3e})",
                    if ambiguous {
                        "unresolved"
                    } else {
                        "uncancelled"
                    }
                ),
                cancelled_digits: digits(magnitude, &norm).max(0.0),
                excess_digits: digits(&norm, &reference),
                ambiguous,
                amplitude_digits: digits(&norm, &p.real(1)),
                bucket: key,
                suppressed_digits,
                scale_digits: digits(&finite_scale, &p.real(1)),
                dominant,
            });
        }
    }
    Ok(ProjectedLimit {
        value: terms
            .remove(&(Rational::zero(), 0))
            .unwrap_or_else(|| p.zero()),
        reference: reference.map(|_| reference_value),
        scale,
        divergences,
    })
}

/// The largest `log10(F_b / F_0)` over the divergent buckets `b` of every
/// target, before any constants are known. `F_b` is the bucket's factor sum
/// `sum |w f|` over the terms [`project_limit_terms_at_accuracy`] adds
/// into it, every column taken with a unit constant, and `F_0` that of the
/// finite part (one when it is empty). With constants of one size they are
/// the bucket's magnitude and the finite part's scale up to that size.
/// `None` when no target has a divergent bucket with a nonzero factor.
pub(crate) fn divergent_factor_digits(
    basis: &FrobeniusBasis,
    weights: &[Vec<Atom>],
    epsilon: Symbol,
    eta: Symbol,
    parameters: &ahash::HashMap<Atom, C>,
) -> Result<Option<f64>> {
    basis.validate()?;
    let p = basis.precision;
    let unit = vec![p.i(1); basis.columns.len()];
    let mut largest: Option<f64> = None;
    for weights in weights {
        let sums = bucket_sums(basis, &unit, None, weights, epsilon, eta, parameters, None)?;
        let finite = if sums.scale > p.real(0) {
            sums.scale
        } else {
            p.real(1)
        };
        for ((power, log), factor) in &sums.magnitudes {
            if (*power < Rational::zero() || *log > 0) && *factor > p.real(0) {
                let digits = crate::frobenius::defect::log10_ratio(factor, &finite);
                largest = Some(largest.map_or(digits, |worst| worst.max(digits)));
            }
        }
    }
    Ok(largest)
}

/// A refined basis's bucket sums for [`project_limit_terms_at_accuracy`]:
/// its precision's bits, the sums by bucket, and whether it trimmed a
/// trailing logarithm row that the basis at `p` keeps ([`trimmed_logs`]).
type RefinedSums = (u32, BTreeMap<(Rational, usize), C>, bool);

/// Whether a refined basis `fine` has the structure of `basis`, so that
/// their buckets compare (Review E9 L1): the same columns with the same
/// exponents and, at every order and logarithm power both have, the same
/// components. A refined basis is evaluated from the same preparation in
/// the same order, to fewer orders (those a projection reads, which
/// [`bucket_sums`] checks it reaches), so it has that structure. Their
/// logarithm powers at an order may differ only by trailing rows that the
/// recurrence trimmed as certified zero at one precision and kept at the
/// other ([`trimmed_logs`]).
fn same_structure(fine: &FrobeniusBasis, basis: &FrobeniusBasis) -> bool {
    fine.columns.len() == basis.columns.len()
        && fine.columns.iter().zip(&basis.columns).all(|(a, b)| {
            a.exponent == b.exponent
                && a.coefficients.iter().zip(&b.coefficients).all(|(x, y)| {
                    x.iter().zip(y).all(|(u, v)| u.len() == v.len())
                })
        })
}

/// Whether a refined basis `fine` of the structure of `basis`
/// ([`same_structure`]) has fewer logarithm rows than `basis` at some order
/// of a column: the recurrence trims a trailing logarithm row only once it
/// is certified zero (an exact zero, or zero against its tight scales), so
/// a bucket that every term of `basis` enters from such rows alone is an
/// exact zero on `fine`. Without such a row every bucket of `basis` has a
/// term of `fine` (Review E9 L1).
fn trimmed_logs(fine: &FrobeniusBasis, basis: &FrobeniusBasis) -> bool {
    fine.columns
        .iter()
        .zip(&basis.columns)
        .any(|(a, b)| a.coefficients.iter().zip(&b.coefficients).any(|(x, y)| x.len() < y.len()))
}

#[allow(clippy::too_many_arguments)]
fn bucket_sums(
    basis: &FrobeniusBasis,
    constants: &[C],
    reference: Option<&[C]>,
    weights: &[Atom],
    epsilon: Symbol,
    eta: Symbol,
    parameters: &ahash::HashMap<Atom, C>,
    accuracy: Option<u32>,
) -> Result<BucketSums> {
    let p = basis.precision;
    if constants.len() != basis.columns.len()
        || weights.len() != basis.columns.len()
        || reference.is_some_and(|r| r.len() != basis.columns.len())
    {
        return Err(Error::InvalidInput("endpoint projection dimensions".into()));
    }
    let mut terms: BTreeMap<(Rational, usize), C> = BTreeMap::new();
    let mut magnitudes: BTreeMap<(Rational, usize), Float> = BTreeMap::new();
    // Per divergent bucket, the sum of |weight * basis| factors: times the
    // largest constant, the size an input-noise zero could leave there.
    let mut factors: BTreeMap<(Rational, usize), Float> = BTreeMap::new();
    // Per divergent bucket, `sum |weight * basis| delta_j` with `delta_j`
    // constant `j`'s own uncertainty: the rounding of the basis precision,
    // or of the coarser `accuracy` the constants were matched at, relative
    // to the largest constant, or its change from the reference constants
    // (the truncation it carries), whichever is larger.
    let mut uncertainties: BTreeMap<(Rational, usize), Float> = BTreeMap::new();
    let mut dominant: BTreeMap<(Rational, usize), (usize, Float, Float)> = BTreeMap::new();
    let largest = constants
        .iter()
        .map(|c| p.norm(c))
        .fold(p.real(0), |a, b| if b > a { b } else { a });
    let rounding_bits = accuracy.map_or(p.bits, |bits| bits.min(p.bits));
    let roundoff = p.powi(&p.i(2), 16 - i64::from(rounding_bits)).re * &largest;
    let own = |j: usize| -> Float {
        let change = reference.map_or_else(|| p.real(0), |r| p.norm(&p.sub(&constants[j], &r[j])));
        if change > roundoff {
            change
        } else {
            roundoff.clone()
        }
    };
    let mut reference_value = p.zero();
    let mut scale = p.real(0);
    // Several endpoint columns share an exponent. A target's rational
    // weights have the same valuation and series in each such column;
    // expand and evaluate each required prefix only once per projection.
    let mut valuations = vec![None; weights.len()];
    let mut expansions = BTreeMap::<(usize, i64), Vec<(i64, C)>>::new();
    for (j, (column, constant)) in basis.columns.iter().zip(constants).enumerate() {
        let alternative = reference.map(|r| &r[j]);
        let primary = *constant != p.zero();
        let uncertainty = own(j);
        if (!primary && alternative.is_none_or(|r| *r == p.zero()))
            || !column.exponent.derivative(epsilon).is_zero()
        {
            continue;
        }
        let lambda = match physical_exponent(&column.exponent) {
            Ok(lambda) => lambda,
            // Only a nonzero primary amplitude makes an unsupported exponent fatal.
            Err(error) if primary => return Err(error),
            Err(_) => continue,
        };
        for (i, weight) in weights.iter().enumerate() {
            if weight.is_zero() {
                continue;
            }
            let valuation = if let Some(value) = valuations[i] {
                value
            } else {
                let value = crate::frobenius::valuation(weight, eta)?;
                valuations[i] = Some(value);
                value
            };
            if &lambda + &Rational::from(valuation + column.coefficients.len() as i64)
                <= Rational::zero()
            {
                return Err(Error::Accuracy(
                    "endpoint series does not reach every term required by the target reduction"
                        .into(),
                ));
            }
            let through = (-lambda.clone())
                .floor()
                .to_string()
                .parse::<i64>()
                .map_err(|_| Error::Limit("endpoint exponent exceeds index range".into()))?;
            if through < valuation {
                continue;
            }
            if through.saturating_sub(valuation) > 10000 {
                return Err(Error::Limit(
                    "endpoint target expansion exceeds 10000 terms".into(),
                ));
            }
            let key = (i, through);
            if let std::collections::btree_map::Entry::Vacant(entry) = expansions.entry(key) {
                let expansion = weight
                    .series(eta, 0, through + 1)
                    .map_err(|e| Error::Unsupported(e.to_string()))?;
                let coefficients = expansion
                    .terms()
                    .map(|(power, coefficient)| {
                        let power = power.to_string().parse::<i64>().map_err(|_| {
                            Error::Unsupported("noninteger reduction exponent".into())
                        })?;
                        Ok((power, p.eval(coefficient, parameters)?))
                    })
                    .collect::<Result<Vec<_>>>()?;
                entry.insert(coefficients);
            }
            for (power, coefficient) in &expansions[&key] {
                for (k, logs) in column.coefficients.iter().enumerate() {
                    let exponent = &lambda + &Rational::from(*power + k as i64);
                    if exponent > Rational::zero() {
                        break;
                    }
                    let finite = exponent.is_zero();
                    for (l, row) in logs.iter().enumerate() {
                        let factor = p.mul(coefficient, &row[i]);
                        if let Some(alternative) = alternative.filter(|_| finite && l == 0) {
                            reference_value = p.add(&reference_value, &p.mul(alternative, &factor));
                        }
                        if !primary {
                            continue;
                        }
                        let term = p.mul(constant, &factor);
                        let magnitude = p.norm(&term);
                        if finite && l == 0 {
                            scale += &magnitude;
                        } else {
                            let size = p.norm(&factor);
                            *uncertainties
                                .entry((exponent.clone(), l))
                                .or_insert_with(|| p.real(0)) += size.clone() * &uncertainty;
                            *factors
                                .entry((exponent.clone(), l))
                                .or_insert_with(|| p.real(0)) += size;
                            match dominant.entry((exponent.clone(), l)) {
                                std::collections::btree_map::Entry::Vacant(entry) => {
                                    entry.insert((j, magnitude.clone(), p.norm(constant)));
                                }
                                std::collections::btree_map::Entry::Occupied(mut entry) => {
                                    if magnitude > entry.get().1 {
                                        entry.insert((j, magnitude.clone(), p.norm(constant)));
                                    }
                                }
                            }
                        }
                        *magnitudes
                            .entry((exponent.clone(), l))
                            .or_insert_with(|| p.real(0)) += magnitude;
                        let entry = terms
                            .entry((exponent.clone(), l))
                            .or_insert_with(|| p.zero());
                        *entry = p.add(entry, &term);
                    }
                }
            }
        }
    }
    Ok(BucketSums {
        terms,
        magnitudes,
        factors,
        uncertainties,
        dominant,
        largest,
        reference_value,
        scale,
    })
}

fn physical_exponent(exponent: &Atom) -> Result<Rational> {
    if let AtomView::Num(n) = exponent.as_view() {
        if let symbolica::coefficient::Coefficient::Complex(c) = n.get_coeff_view().to_owned() {
            if !c.im.is_zero() {
                return Err(Error::Unsupported(
                    "complex physical endpoint exponent".into(),
                ));
            }
            Ok(c.re)
        } else {
            Err(Error::Unsupported("nonrational endpoint exponent".into()))
        }
    } else {
        Err(Error::Unsupported(
            "parameter-dependent physical endpoint exponent".into(),
        ))
    }
}
