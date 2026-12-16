//! The columns of an eigenspace without resonance step through the orders
//! together, with one factorization live per order. Each column must equal,
//! bit for bit, the column computed on its own, and an error must be that of
//! the column-by-column course, with the same columns visited before it.
use super::*;
use std::cell::Cell;

fn system(x: Symbol, matrix: &[&[&str]]) -> DifferentialSystem {
    DifferentialSystem {
        variable: x,
        matrix: matrix
            .iter()
            .map(|row| row.iter().map(|entry| parse!(entry)).collect())
            .collect(),
    }
}

/// Eigenspaces of several columns: a repeated semisimple exponent, a Jordan
/// block with a symbolic exponent, a Jordan block beside a simple column of
/// the same exponent, and a repeated exponent with a resonance.
pub(in crate::frobenius) fn fixtures() -> Vec<(DifferentialSystem, Option<Symbol>)> {
    let x = symbol!("frobenius_stepped::x");
    let e = symbol!("frobenius_stepped::e");
    vec![
        (
            system(
                x,
                &[
                    &["1/(3*frobenius_stepped::x)", "1", "frobenius_stepped::x"],
                    &["1/(1-frobenius_stepped::x)", "1/(3*frobenius_stepped::x)", "2"],
                    &["1", "frobenius_stepped::x", "-1/(2*frobenius_stepped::x) + 1/(2-frobenius_stepped::x)"],
                ],
            ),
            None,
        ),
        (
            system(
                x,
                &[
                    &["frobenius_stepped::e/frobenius_stepped::x", "1", "frobenius_stepped::x"],
                    &["1/(1-frobenius_stepped::x)", "frobenius_stepped::e/frobenius_stepped::x", "2"],
                    &["1", "frobenius_stepped::x", "-1/(2*frobenius_stepped::x) + 1/(2-frobenius_stepped::x)"],
                ],
            ),
            Some(e),
        ),
        (
            system(
                x,
                &[
                    &["frobenius_stepped::e/frobenius_stepped::x", "1/frobenius_stepped::x", "0"],
                    &["0", "frobenius_stepped::e/frobenius_stepped::x", "1"],
                    &["0", "0", "-1/(2*frobenius_stepped::x) + 1/(1 - frobenius_stepped::x)"],
                ],
            ),
            Some(e),
        ),
        (
            system(
                x,
                &[
                    &["-2/(5*frobenius_stepped::x)", "1/frobenius_stepped::x", "0", "1"],
                    &["1", "-2/(5*frobenius_stepped::x)", "frobenius_stepped::x", "0"],
                    &["0", "1/(1+frobenius_stepped::x)", "-2/(5*frobenius_stepped::x)", "frobenius_stepped::x^2"],
                    &["1", "0", "1", "1/(7*frobenius_stepped::x) + 1/(3-frobenius_stepped::x)"],
                ],
            ),
            None,
        ),
        (
            system(
                x,
                &[
                    &["0", "1", "frobenius_stepped::x"],
                    &["frobenius_stepped::x", "0", "1"],
                    &["1", "1", "1/frobenius_stepped::x + 1/(2-frobenius_stepped::x)"],
                ],
            ),
            None,
        ),
    ]
}

/// A factorization that counts the live ones.
struct Live<'a> {
    solver: crate::numeric::BlockSolve,
    live: &'a Cell<usize>,
}
impl Drop for Live<'_> {
    fn drop(&mut self) {
        self.live.set(self.live.get() - 1);
    }
}

/// [`NumericalDomain`], counting its factorizations and rejecting each set of
/// rows whose first value has at least the norm `limit`: an error that
/// depends only on the column, not on the order in which columns are run.
struct Watched<'a> {
    inner: NumericalDomain<'a>,
    live: &'a Cell<usize>,
    peak: &'a Cell<usize>,
    factorizations: &'a Cell<usize>,
    limit: Option<Float>,
}
impl<'a> CoefficientDomain for Watched<'a> {
    type Scalar = C;
    type Solver = Live<'a>;
    type Residue = crate::numeric::ShiftedResidue;
    fn zero(&self) -> C {
        self.inner.zero()
    }
    fn integer(&self, value: i64) -> C {
        self.inner.integer(value)
    }
    fn add(&self, a: &C, b: &C) -> C {
        self.inner.add(a, b)
    }
    fn sub(&self, a: &C, b: &C) -> C {
        self.inner.sub(a, b)
    }
    fn mul(&self, a: &C, b: &C) -> C {
        self.inner.mul(a, b)
    }
    fn neg(&self, a: &C) -> C {
        self.inner.neg(a)
    }
    fn scale(&self, a: &C, n: i64, d: i64) -> C {
        self.inner.scale(a, n, d)
    }
    fn evaluate(&self, expression: &Atom) -> Result<C> {
        self.inner.evaluate(expression)
    }
    fn series(&self, expression: &Atom, variable: Symbol, order: usize) -> Result<Vec<C>> {
        self.inner.series(expression, variable, order)
    }
    fn near_resonance(&self, difference: &Atom) -> Result<bool> {
        self.inner.near_resonance(difference)
    }
    fn far_differences_are_nonresonant(&self) -> bool {
        self.inner.far_differences_are_nonresonant()
    }
    fn insignificant(&self, value: &C) -> bool {
        self.inner.insignificant(value)
    }
    fn trailing_log_zero(&self, last: &[C], scales: Option<&[Float]>) -> bool {
        self.inner.trailing_log_zero(last, scales)
    }
    fn trims_rounded_trailing(&self) -> bool {
        self.inner.trims_rounded_trailing()
    }
    fn is_scaled_zero(&self, value: &C, scale: &Float) -> bool {
        self.inner.is_scaled_zero(value, scale)
    }
    fn scalar_magnitude(&self, value: &C) -> Option<Float> {
        self.inner.scalar_magnitude(value)
    }
    fn solver(
        &self,
        matrix: Vec<Vec<C>>,
        blocks: &[Vec<usize>],
        context: &RunContext,
    ) -> Result<Live<'a>> {
        let solver = self.inner.solver(matrix, blocks, context)?;
        Ok(self.track(solver))
    }
    fn solve(&self, solver: &Live<'a>, rhs: &[C]) -> Result<Vec<C>> {
        self.inner.solve(&solver.solver, rhs)
    }
    fn residue(&self, residue: &[Vec<C>], blocks: &[Vec<usize>]) -> Self::Residue {
        self.inner.residue(residue, blocks)
    }
    fn shifted_solver(
        &self,
        residue: &Self::Residue,
        shift: &C,
        blocks: &[Vec<usize>],
        context: &RunContext,
    ) -> Result<Live<'a>> {
        let solver = self.inner.shifted_solver(residue, shift, blocks, context)?;
        Ok(self.track(solver))
    }
    fn polynomial_rhs(
        &self,
        rows: &[RecurrenceRow<C>],
        coefficients: &[Vec<Vec<C>>],
        k: usize,
        exponent: &C,
        n: usize,
        logs: usize,
    ) -> Option<Vec<Vec<C>>> {
        self.inner
            .polynomial_rhs(rows, coefficients, k, exponent, n, logs)
    }
    fn solve_singular(&self, matrix: Vec<Vec<C>>, rhs: Vec<C>, context: &RunContext) -> Result<Vec<C>> {
        self.inner.solve_singular(matrix, rhs, context)
    }
    fn exact_structures(&self) -> bool {
        self.inner.exact_structures()
    }
    fn solve_resonant(
        &self,
        structure: Option<&std::sync::Arc<super::resonant::ResonantStructure>>,
        shift: &C,
        matrix: super::resonant::LogCoupled<'_, C>,
        rhs: Vec<C>,
        rhs_scales: Option<&[Float]>,
        context: &RunContext,
    ) -> Result<(Vec<C>, Option<Vec<Float>>)> {
        self.inner
            .solve_resonant(structure, shift, matrix, rhs, rhs_scales, context)
    }
    fn polynomial_rows(
        &self,
        system: &DifferentialSystem,
        context: &RunContext,
    ) -> Result<Option<Vec<RecurrenceRow<C>>>> {
        self.inner.polynomial_rows(system, context)
    }
    fn preflight_matrix(&self, dimension: usize) -> Result<()> {
        self.inner.preflight_matrix(dimension)
    }
    fn preflight_column(&self, dimension: usize, order: usize, logs: usize) -> Result<()> {
        self.inner.preflight_column(dimension, order, logs)
    }
    fn check_rows(&self, rows: &[Vec<C>]) -> Result<()> {
        let p = self.inner.p;
        if let Some(limit) = &self.limit {
            let norm = p.norm(&rows[0][0]);
            if &norm >= limit {
                return Err(Error::Numerical(format!("rejected rows starting {:?}", rows[0][0])));
            }
        }
        Ok(())
    }
}
impl<'a> Watched<'a> {
    fn track(&self, solver: crate::numeric::BlockSolve) -> Live<'a> {
        self.factorizations.set(self.factorizations.get() + 1);
        self.live.set(self.live.get() + 1);
        self.peak.set(self.peak.get().max(self.live.get()));
        Live {
            solver,
            live: self.live,
        }
    }
}

struct Run {
    columns: Vec<(std::ops::Range<usize>, RecurrenceColumn<C>)>,
    error: Option<String>,
    peak: usize,
    factorizations: usize,
}

#[allow(clippy::too_many_arguments)]
fn run(
    prepared: &PreparedFrobenius,
    p: Precision,
    values: &ahash::HashMap<Atom, C>,
    order: usize,
    retain_solvers: bool,
    limit: Option<Float>,
    refuse_column: Option<usize>,
) -> Result<Run> {
    let context = RunContext::default();
    let rows = prepared.exact_rows(&context)?;
    let admission = FullBasisAdmission::new(prepared, p, order, false);
    let (live, peak, factorizations) = (Cell::new(0), Cell::new(0), Cell::new(0));
    let domain = Watched {
        inner: NumericalDomain {
            p,
            values,
            strict: false,
            prepared_rows: &rows.prepared,
            admission: NumericalAdmission::Full(&admission),
            tolerance: p.tolerance(p.bits / 4),
            #[cfg(feature = "native")]
            fixed_sums: true,
            #[cfg(feature = "native")]
            sparse: Default::default(),
            #[cfg(feature = "native")]
            fixed: Default::default(),
            #[cfg(feature = "native")]
            transform_groups: Default::default(),
            #[cfg(feature = "native")]
            resonant: Default::default(),
        },
        live: &live,
        peak: &peak,
        factorizations: &factorizations,
        limit,
    };
    let mut columns = Vec::new();
    let error = prepared
        .recurrence_normal_visit(&domain, order, &context, retain_solvers, None, |indices, column| {
            if refuse_column == Some(indices.start) {
                return Err(Error::Numerical(format!("visitor refused column {}", indices.start)));
            }
            columns.push((indices, column));
            Ok(())
        })
        .err()
        .map(|error| error.to_string());
    drop(domain);
    assert_eq!(live.get(), 0, "every factorization is dropped");
    Ok(Run {
        columns,
        error,
        peak: peak.get(),
        factorizations: factorizations.get(),
    })
}

fn assert_same(stepped: &Run, single: &Run, label: &str) {
    assert_eq!(stepped.error, single.error, "{label}: error");
    assert_eq!(stepped.columns.len(), single.columns.len(), "{label}: visited columns");
    for ((r, a), (s, b)) in stepped.columns.iter().zip(&single.columns) {
        assert_eq!(r, s, "{label}: column range");
        assert_eq!(a.exponent, b.exponent, "{label}: exponent of {r:?}");
        assert_eq!(a.coefficients.len(), b.coefficients.len(), "{label}: orders of {r:?}");
        for (k, (u, v)) in a.coefficients.iter().zip(&b.coefficients).enumerate() {
            assert_eq!(u.len(), v.len(), "{label}: logs of {r:?} at order {k}");
            for (x, y) in u.iter().flatten().zip(v.iter().flatten()) {
                assert!(
                    x.re == y.re
                        && x.im == y.im
                        && x.re.prec() == y.re.prec()
                        && x.re.is_sign_negative() == y.re.is_sign_negative()
                        && x.im.is_sign_negative() == y.im.is_sign_negative(),
                    "{label}: {r:?} at order {k}"
                );
            }
        }
    }
}

pub(in crate::frobenius) fn samples(parameter: Option<Symbol>, p: Precision) -> Vec<ahash::HashMap<Atom, C>> {
    match parameter {
        None => vec![ahash::HashMap::default()],
        Some(e) => [(1, 3), (-2, 7), (5, 11)]
            .into_iter()
            .map(|value| ahash::HashMap::from_iter([(Atom::var(e), p.rational(&Rational::from(value)))]))
            .collect(),
    }
}

#[test]
fn stepped_columns_equal_columns_computed_one_by_one() -> Result<()> {
    let context = RunContext::default();
    let mut stepped_spaces = 0;
    for (index, (system, parameter)) in fixtures().into_iter().enumerate() {
        let prepared = system.prepare_frobenius(&context)?;
        let multiple = prepared
            .eigenspaces
            .iter()
            .any(|space| space.leading.len() > 1);
        assert!(multiple, "system {index} has an eigenspace of several columns");
        for (digits, order) in [(40, 6), (120, 14), (40, 30)] {
            let p = Precision::decimal(digits)?;
            for values in samples(parameter, p) {
                let label = format!("system {index}, {digits} digits, order {order}, {values:?}");
                let stepped = run(&prepared, p, &values, order, true, None, None)?;
                let single = run(&prepared, p, &values, order, false, None, None)?;
                assert!(stepped.error.is_none(), "{label}: {:?}", stepped.error);
                assert_same(&stepped, &single, &label);
                // One factorization per order and multi-column eigenspace
                // instead of one per column and order, resonant eigenspaces
                // included; at most one is live at any time.
                stepped_spaces += 1;
                assert!(stepped.factorizations < single.factorizations, "{label}");
                assert_eq!(stepped.peak, 1, "{label}");
            }
        }
    }
    assert!(stepped_spaces >= 15);
    Ok(())
}

#[test]
fn stepped_errors_are_those_of_the_column_by_column_course() -> Result<()> {
    let context = RunContext::default();
    let mut later_column_first = 0;
    let mut failures = 0;
    for (index, (system, parameter)) in fixtures().into_iter().enumerate().take(4) {
        let prepared = system.prepare_frobenius(&context)?;
        let p = Precision::decimal(40)?;
        let order = 12;
        // The end of each eigenspace's columns.
        let spaces = prepared
            .eigenspaces
            .iter()
            .scan(0, |end, space| {
                *end += space.leading.len();
                Some(*end)
            })
            .collect::<Vec<_>>();
        for values in samples(parameter, p) {
            let clean = run(&prepared, p, &values, order, false, None, None)?;
            // Every observed first-row norm, as a rejection limit, fails a
            // different set of (column, order) pairs.
            let mut limits = clean
                .columns
                .iter()
                .flat_map(|(_, column)| column.coefficients.iter().skip(1))
                .map(|rows| p.norm(&rows[0][0]))
                .collect::<Vec<_>>();
            limits.sort_by(|a, b| a.partial_cmp(b).unwrap());
            limits.dedup();
            for limit in limits {
                let label = format!("system {index}, {values:?}, limit {limit}");
                let stepped = run(&prepared, p, &values, order, true, Some(limit.clone()), None)?;
                let single = run(&prepared, p, &values, order, false, Some(limit.clone()), None)?;
                assert_same(&stepped, &single, &label);
                if stepped.error.is_some() {
                    failures += 1;
                    // The failing column is the first unvisited one; a later
                    // column of its eigenspace fails at a lower order.
                    let failed = stepped.columns.len();
                    let first_failure = |column: usize| {
                        clean.columns[column]
                            .1
                            .coefficients
                            .iter()
                            .skip(1)
                            .position(|rows| p.norm(&rows[0][0]) >= limit)
                    };
                    let end = spaces.iter().copied().find(|&end| end > failed).unwrap();
                    if let Some(order) = first_failure(failed) {
                        if (failed + 1..end)
                            .any(|c| first_failure(c).is_some_and(|other| other < order))
                        {
                            later_column_first += 1;
                        }
                    }
                }
            }
            // A visitor error ends the space at the refused column.
            for refused in 0..clean.columns.len() {
                let label = format!("system {index}, {values:?}, refused {refused}");
                let stepped = run(&prepared, p, &values, order, true, None, Some(refused))?;
                let single = run(&prepared, p, &values, order, false, None, Some(refused))?;
                assert_same(&stepped, &single, &label);
                assert_eq!(stepped.columns.len(), refused, "{label}");
            }
        }
    }
    assert!(failures > 20, "{failures}");
    assert!(later_column_first > 0, "{later_column_first}");
    Ok(())
}
