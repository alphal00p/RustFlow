//! One Frobenius recurrence shared by numerical and exact coefficient owners.
use super::*;

pub(crate) struct RecurrenceColumn<S> {
    pub(crate) exponent: Atom,
    pub(crate) coefficients: Vec<Vec<Vec<S>>>,
}

/// Receives the columns of a normal-form recurrence. A streaming sink also
/// takes each order of a column as soon as it is final, and the recurrence
/// may then release the orders it no longer reads: the column it finally
/// gets holds only its latest orders.
pub(super) trait RecurrenceSink<S> {
    fn streaming(&self) -> bool {
        false
    }
    /// Order `k` of the column starting at basis index `column`.
    fn order(&mut self, _column: usize, _k: usize, _rows: &[Vec<S>]) -> Result<()> {
        Ok(())
    }
    /// A finished column, or contracted group, covering `indices`.
    fn column(&mut self, indices: std::ops::Range<usize>, column: RecurrenceColumn<S>) -> Result<()>;
}

/// A sink of whole columns.
struct Visit<F>(F);

impl<S, F: FnMut(std::ops::Range<usize>, RecurrenceColumn<S>) -> Result<()>> RecurrenceSink<S>
    for Visit<F>
{
    fn column(&mut self, indices: std::ops::Range<usize>, column: RecurrenceColumn<S>) -> Result<()> {
        (self.0)(indices, column)
    }
}

/// Finite polynomial rows for x D_i(x) y'_i = sum_j P_ij(x) y_j.
/// The constant coefficient of each D_i is normalized to one.
pub(super) struct RecurrenceRow<S> {
    denominator: Vec<S>,
    entries: Vec<(usize, Vec<S>)>,
}

pub(super) trait CoefficientDomain {
    type Scalar: Clone + PartialEq;
    type Solver;
    fn zero(&self) -> Self::Scalar;
    fn integer(&self, value: i64) -> Self::Scalar;
    fn add(&self, a: &Self::Scalar, b: &Self::Scalar) -> Self::Scalar;
    fn sub(&self, a: &Self::Scalar, b: &Self::Scalar) -> Self::Scalar;
    fn mul(&self, a: &Self::Scalar, b: &Self::Scalar) -> Self::Scalar;
    fn neg(&self, a: &Self::Scalar) -> Self::Scalar;
    fn scale(&self, a: &Self::Scalar, n: i64, d: i64) -> Self::Scalar;
    fn evaluate(&self, expression: &Atom) -> Result<Self::Scalar>;
    fn series(
        &self,
        expression: &Atom,
        variable: Symbol,
        order: usize,
    ) -> Result<Vec<Self::Scalar>>;
    fn near_resonance(&self, difference: &Atom) -> Result<bool>;
    /// Whether [`Self::near_resonance`] is false for every exact difference
    /// with a real or imaginary part of magnitude at least 1/1024.
    fn far_differences_are_nonresonant(&self) -> bool {
        false
    }
    fn insignificant(&self, value: &Self::Scalar) -> bool;
    /// Whether the highest logarithm row `last` is certified zero against
    /// per-entry tight scales `scales` (never comparing against other
    /// components or lower logarithm rows). Exact and strict domains trim
    /// only exact zeros.
    fn trailing_log_zero(&self, last: &[Self::Scalar], _scales: Option<&[Float]>) -> bool {
        last.iter().all(|v| self.insignificant(v))
    }
    /// Whether non-strict rounded domains may also trim a trailing logarithm
    /// whose non-resonant right-hand side is certified zero componentwise.
    fn trims_rounded_trailing(&self) -> bool {
        false
    }
    /// Whether `value` is certified zero against its own tight scale `scale`.
    fn is_scaled_zero(&self, _value: &Self::Scalar, _scale: &Float) -> bool {
        false
    }
    /// 53-bit magnitude of a scalar on rounded domains, for per-row
    /// right-hand-side majorants at resonant orders.
    fn scalar_magnitude(&self, _value: &Self::Scalar) -> Option<Float> {
        None
    }
    fn solver(
        &self,
        matrix: Vec<Vec<Self::Scalar>>,
        blocks: &[Vec<usize>],
        context: &RunContext,
    ) -> Result<Self::Solver>;
    fn solve(&self, solver: &Self::Solver, rhs: &[Self::Scalar]) -> Result<Vec<Self::Scalar>>;
    /// The shift-independent part of `solver(shift I - residue, blocks)`,
    /// prepared once for every order of a recurrence.
    type Residue;
    fn residue(&self, residue: &[Vec<Self::Scalar>], blocks: &[Vec<usize>]) -> Self::Residue;
    /// Exactly `solver(shift I - residue, blocks, context)`.
    fn shifted_solver(
        &self,
        residue: &Self::Residue,
        shift: &Self::Scalar,
        blocks: &[Vec<usize>],
        context: &RunContext,
    ) -> Result<Self::Solver>;
    /// A faster form of [`polynomial_rhs`] with identical values, if any.
    fn polynomial_rhs(
        &self,
        _rows: &[RecurrenceRow<Self::Scalar>],
        _coefficients: &[Vec<Vec<Self::Scalar>>],
        _k: usize,
        _exponent: &Self::Scalar,
        _n: usize,
        _logs: usize,
    ) -> Option<Vec<Vec<Self::Scalar>>> {
        None
    }
    /// A faster form of [`transform_order`] with identical values, if any.
    fn transform_order(
        &self,
        _terms: &[(usize, usize, i64, Self::Scalar)],
        _low: i64,
        _n: usize,
        _logs: &[Vec<Self::Scalar>],
        _destination: &mut [Vec<Vec<Self::Scalar>>],
    ) -> Option<Result<()>> {
        None
    }
    fn solve_singular(
        &self,
        matrix: Vec<Vec<Self::Scalar>>,
        rhs: Vec<Self::Scalar>,
        context: &RunContext,
    ) -> Result<Vec<Self::Scalar>>;
    /// Whether [`Self::solve_resonant`] reads exact resonant structures.
    fn exact_structures(&self) -> bool {
        false
    }
    /// A resonant system: by its exact `structure` if there is one
    /// ([`super::resonant`]), otherwise as [`Self::solve_singular`].
    /// `rhs_scales`, when given, carries the per-row assembly majorants of
    /// `rhs`. Returns the solution and, on rounded domains, each unknown's
    /// tight backward scale from the elimination.
    fn solve_resonant(
        &self,
        _structure: Option<&std::sync::Arc<super::resonant::ResonantStructure>>,
        _shift: &Self::Scalar,
        matrix: super::resonant::LogCoupled<'_, Self::Scalar>,
        rhs: Vec<Self::Scalar>,
        _rhs_scales: Option<&[Float]>,
        context: &RunContext,
    ) -> Result<(Vec<Self::Scalar>, Option<Vec<Float>>)> {
        self.solve_singular(matrix.dense(), rhs, context)
            .map(|values| (values, None))
    }
    fn polynomial_rows(
        &self,
        _system: &DifferentialSystem,
        _context: &RunContext,
    ) -> Result<Option<Vec<RecurrenceRow<Self::Scalar>>>> {
        Ok(None)
    }
    fn preflight(&self, _dimension: usize, _order: usize) -> Result<()> {
        Ok(())
    }
    fn preflight_matrix(&self, _dimension: usize) -> Result<()> {
        Ok(())
    }
    fn preflight_column(&self, _dimension: usize, _order: usize, _logs: usize) -> Result<()> {
        Ok(())
    }
    fn preflight_series(&self, _expression: &Atom, _variable: Symbol, _order: usize) -> Result<()> {
        Ok(())
    }
    fn check_rows(&self, _rows: &[Vec<Self::Scalar>]) -> Result<()> {
        Ok(())
    }
    fn check_value(&self, _value: &Self::Scalar) -> Result<()> {
        Ok(())
    }
}

enum NumericalAdmission<'a> {
    Full(&'a FullBasisAdmission),
    Stream(&'a super::streaming::StreamingAdmission),
    /// Checks recorded to be made later on the evaluation's own admission,
    /// in order (an eigenspace evaluated ahead on a helper,
    /// `real_recurrence::lanes`).
    #[cfg(feature = "native")]
    Deferred(&'a dyn DeferredChecks),
}

/// The admission checks of an eigenspace evaluated ahead, recorded where
/// they are made ([`NumericalAdmission::Deferred`]); each passes for now.
#[cfg(feature = "native")]
trait DeferredChecks {
    fn column(&self, dimension: usize, order: usize, logs: usize);
    fn matrix(&self, dimension: usize);
}

struct NumericalDomain<'a> {
    p: Precision,
    values: &'a ahash::HashMap<Atom, C>,
    strict: bool,
    prepared_rows: &'a crate::ode::prepared::PreparedRows,
    admission: NumericalAdmission<'a>,
    /// `p.tolerance(p.bits / 4)`, the resonance and log-truncation threshold.
    tolerance: Float,
    /// The nonzero terms of the evaluation's polynomial rows, read once,
    /// with the address and length of the rows they were read from.
    #[cfg(feature = "native")]
    sparse: std::cell::OnceCell<((usize, usize), Vec<SparseRow>)>,
    /// Whether the right-hand sides are summed in fixed-width arithmetic
    /// ([`fixed_rhs`]) where they fit. Its values are as accurate as the
    /// MPFR registers' but round differently, so a coefficient those leave
    /// an exact zero can come out a nonzero below the rounding: only for a
    /// basis none of whose readers decides by an exact zero.
    #[cfg(feature = "native")]
    fixed_sums: bool,
    /// The same rows at the width of `p` for fixed-width sums
    /// ([`fixed_rhs`]); `None` when they do not convert.
    #[cfg(feature = "native")]
    fixed: std::cell::OnceCell<Option<fixed_rhs::FixedRows>>,
    /// The basis transformation's terms grouped by transformed entry
    /// ([`transform_groups`]), with the number of the terms.
    #[cfg(feature = "native")]
    transform_groups: std::cell::OnceCell<(usize, Vec<TransformGroup>)>,
    /// The eliminations of the resonant systems this evaluation solved,
    /// for its further columns ([`super::resonant::ResonantFactors`]),
    /// dropped with the evaluation.
    #[cfg(feature = "native")]
    resonant: super::resonant::ResonantFactors,
}
impl CoefficientDomain for NumericalDomain<'_> {
    type Scalar = C;
    type Solver = crate::numeric::BlockSolve;
    fn zero(&self) -> C {
        self.p.zero()
    }
    fn preflight_column(&self, dimension: usize, order: usize, logs: usize) -> Result<()> {
        match self.admission {
            NumericalAdmission::Full(admission) => admission.column(logs),
            NumericalAdmission::Stream(admission) => admission.column(dimension, order, logs),
            #[cfg(feature = "native")]
            NumericalAdmission::Deferred(checks) => {
                checks.column(dimension, order, logs);
                Ok(())
            }
        }
    }
    fn preflight_matrix(&self, dimension: usize) -> Result<()> {
        match self.admission {
            NumericalAdmission::Full(admission) => admission.matrix(dimension),
            NumericalAdmission::Stream(admission) => admission.matrix(dimension),
            #[cfg(feature = "native")]
            NumericalAdmission::Deferred(checks) => {
                checks.matrix(dimension);
                Ok(())
            }
        }
    }
    fn integer(&self, value: i64) -> C {
        self.p.i(value)
    }
    fn add(&self, a: &C, b: &C) -> C {
        self.p.add(a, b)
    }
    fn sub(&self, a: &C, b: &C) -> C {
        self.p.sub(a, b)
    }
    fn mul(&self, a: &C, b: &C) -> C {
        self.p.mul(a, b)
    }
    fn neg(&self, a: &C) -> C {
        self.p.neg(a)
    }
    fn scale(&self, a: &C, n: i64, d: i64) -> C {
        self.p.scale(a, n, d)
    }
    fn evaluate(&self, expression: &Atom) -> Result<C> {
        self.p.eval(expression, self.values)
    }
    fn series(&self, expression: &Atom, variable: Symbol, order: usize) -> Result<Vec<C>> {
        let rat: RationalPolynomial<IntegerRing, u16> = crate::family::encode_complex(expression)
            .try_to_rational_polynomial(&Q, &Z, None)
            .map_err(|e| Error::InvalidInput(e.to_string()))?;
        let num = polynomial_coefficients(
            &rat.numerator.to_expression(),
            variable,
            self.p,
            self.values,
        )?;
        let den = polynomial_coefficients(
            &rat.denominator.to_expression(),
            variable,
            self.p,
            self.values,
        )?;
        quotient_series(self.p, &num, &den, order)
    }
    fn near_resonance(&self, difference: &Atom) -> Result<bool> {
        Ok(!self.strict && self.p.norm(&self.evaluate(difference)?) < self.tolerance)
    }
    fn far_differences_are_nonresonant(&self) -> bool {
        // A part of magnitude at least 1/1024 has a norm, rounded to at least
        // 16 bits, above 1e-4, at least this tolerance from 16 bits on.
        self.strict || (self.p.bits >= 16 && self.p.bits / 4 >= 4)
    }
    fn insignificant(&self, value: &C) -> bool {
        if self.strict {
            value == &self.zero()
        } else {
            self.p.norm(value) < self.tolerance
        }
    }
    fn trailing_log_zero(&self, last: &[C], scales: Option<&[Float]>) -> bool {
        let zero = self.zero();
        if last.iter().all(|v| v == &zero) {
            return true;
        }
        if self.strict {
            return false;
        }
        let Some(scales) = scales.filter(|s| s.len() == last.len()) else {
            return false;
        };
        let bounds = super::resonant::Bounds::new(self.p);
        last.iter()
            .zip(scales)
            .all(|(v, s)| bounds.is_zero(&self.p.norm(v), s))
    }
    fn trims_rounded_trailing(&self) -> bool {
        !self.strict
    }
    fn is_scaled_zero(&self, value: &C, scale: &Float) -> bool {
        if self.strict {
            value == &self.zero()
        } else {
            super::resonant::Bounds::new(self.p).is_zero(&self.p.norm(value), scale)
        }
    }
    fn scalar_magnitude(&self, value: &C) -> Option<Float> {
        Some(super::resonant::low(&self.p.norm(value)))
    }
    fn solver(
        &self,
        matrix: Vec<Vec<C>>,
        blocks: &[Vec<usize>],
        _context: &RunContext,
    ) -> Result<Self::Solver> {
        crate::numeric::BlockSolve::new(self.p, matrix, blocks)
    }
    fn solve(&self, solver: &Self::Solver, rhs: &[C]) -> Result<Vec<C>> {
        Ok(solver.solve(rhs))
    }
    type Residue = crate::numeric::ShiftedResidue;
    fn residue(&self, residue: &[Vec<C>], blocks: &[Vec<usize>]) -> Self::Residue {
        crate::numeric::ShiftedResidue::new(self.p, residue, blocks)
    }
    fn shifted_solver(
        &self,
        residue: &Self::Residue,
        shift: &C,
        _blocks: &[Vec<usize>],
        _context: &RunContext,
    ) -> Result<Self::Solver> {
        residue.factor(shift)
    }
    #[cfg(feature = "native")]
    fn transform_order(
        &self,
        terms: &[(usize, usize, i64, C)],
        low: i64,
        n: usize,
        logs: &[Vec<C>],
        destination: &mut [Vec<Vec<C>>],
    ) -> Option<Result<()>> {
        // One evaluation transforms every column with the same terms. The
        // groups hold only their structure, so they serve any terms that
        // add into the same entries in the same order, which is checked on
        // the terms themselves and not on where they are stored.
        let (count, groups) = self
            .transform_groups
            .get_or_init(|| (terms.len(), transform_groups(terms)));
        let same_structure = *count == terms.len()
            && groups.iter().all(|(row, shift, members)| {
                members
                    .iter()
                    .all(|&t| terms[t].0 == *row && terms[t].2 == *shift)
            });
        if !same_structure {
            return None;
        }
        numerical_transform_order(self.p, terms, groups, low, n, logs, destination);
        Some(Ok(()))
    }
    #[cfg(feature = "native")]
    fn polynomial_rhs(
        &self,
        rows: &[RecurrenceRow<C>],
        coefficients: &[Vec<Vec<C>>],
        k: usize,
        exponent: &C,
        n: usize,
        logs: usize,
    ) -> Option<Vec<Vec<C>>> {
        // The rows of one evaluation are fixed: every order reads them. The
        // rows read once are kept for the slice they were read from; any
        // other slice is read on its own, so no row set is served another's
        // values.
        let slice = (rows.as_ptr() as usize, rows.len());
        let (owner, sparse) = self
            .sparse
            .get_or_init(|| (slice, sparse_rows(self.p, rows)));
        if *owner != slice {
            return Some(rhs_for_domain(
                self.p,
                self.fixed_sums,
                &Default::default(),
                rows.len(),
                &sparse_rows(self.p, rows),
                coefficients,
                k,
                exponent,
                n,
                logs,
            ));
        }
        Some(rhs_for_domain(
            self.p,
            self.fixed_sums,
            &self.fixed,
            rows.len(),
            sparse,
            coefficients,
            k,
            exponent,
            n,
            logs,
        ))
    }
    fn solve_singular(
        &self,
        matrix: Vec<Vec<C>>,
        rhs: Vec<C>,
        context: &RunContext,
    ) -> Result<Vec<C>> {
        solve_any(self.p, matrix, rhs, &self.p.real(0), context)
    }
    fn exact_structures(&self) -> bool {
        true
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
        let shift = self.p.norm(shift);
        let (values, scales) = match structure {
            // The factored solve reads the system in place.
            #[cfg(feature = "native")]
            Some(structure) if super::resonant::factored_resonances() => structure.solve_factored(
                &self.resonant, self.p, &matrix, &rhs, &shift, rhs_scales, context,
            )?,
            Some(structure) => structure.solve_with_scales_and_bounds(
                self.p, &matrix.dense(), &rhs, &shift, rhs_scales, context,
            )?,
            None => super::resonant::solve_any_with_scales_and_bounds(
                self.p, matrix.dense(), rhs, &shift, rhs_scales, context,
            )?,
        };
        Ok((values, Some(scales)))
    }
    fn polynomial_rows(
        &self,
        _system: &DifferentialSystem,
        context: &RunContext,
    ) -> Result<Option<Vec<RecurrenceRow<C>>>> {
        // Reuse the ordinary Taylor solver's exact row-denominator owner.
        // Expanding x M(x) into a long geometric series would make the
        // Frobenius convolution quadratic in the requested expansion order.
        let rows = self
            .prepared_rows
            .compile_polynomial_rows(self.p, self.values, context)?
            .into_iter()
            .map(|row| {
                let divisor = &row.denominator[0];
                if divisor == &self.p.zero() {
                    return Err(Error::Numerical(
                        "Frobenius row denominator vanishes at expansion center".into(),
                    ));
                }
                Ok(RecurrenceRow {
                    denominator: row
                        .denominator
                        .iter()
                        .map(|v| self.p.div(v, divisor))
                        .collect(),
                    entries: row
                        .entries
                        .into_iter()
                        .map(|(column, values)| {
                            (
                                column,
                                values.iter().map(|v| self.p.div(v, divisor)).collect(),
                            )
                        })
                        .collect(),
                })
            })
            .collect::<Result<Vec<_>>>()?;
        Ok(Some(rows))
    }
}

impl PreparedFrobenius {
    #[allow(clippy::too_many_arguments)]
    pub(super) fn numerical_recurrence(
        &self,
        p: Precision,
        values: &ahash::HashMap<Atom, C>,
        order: usize,
        context: &RunContext,
        strict: bool,
        #[cfg_attr(not(feature = "native"), allow(unused_variables))] fixed_sums: bool,
        prepared_rows: &crate::ode::prepared::PreparedRows,
        admission: &FullBasisAdmission,
    ) -> Result<FrobeniusBasis> {
        let domain = NumericalDomain {
            p,
            values,
            strict,
            prepared_rows,
            admission: NumericalAdmission::Full(admission),
            tolerance: p.tolerance(p.bits / 4),
            #[cfg(feature = "native")]
            fixed_sums: fixed_sums && !strict,
            #[cfg(feature = "native")]
            sparse: Default::default(),
            #[cfg(feature = "native")]
            fixed: Default::default(),
            #[cfg(feature = "native")]
            transform_groups: Default::default(),
            #[cfg(feature = "native")]
            resonant: super::resonant::ResonantFactors::for_system(self.source.matrix.len(), p),
        };
        #[cfg(feature = "native")]
        if domain.fixed_sums
            && let Some(basis) = self.real_full_basis(&domain, order, context)?
        {
            return Ok(basis);
        }
        let normal = self.recurrence_normal(&domain, order, context)?;
        let columns = self.transform_recurrence(&domain, normal, order, context)?;
        Ok(FrobeniusBasis {
            columns: columns
                .into_iter()
                .map(|c| FrobeniusColumn {
                    exponent: c.exponent,
                    coefficients: c.coefficients,
                })
                .collect(),
            precision: p,
        })
    }

    pub(super) fn numerical_recurrence_visit(
        &self,
        p: Precision,
        values: &ahash::HashMap<Atom, C>,
        order: usize,
        context: &RunContext,
        prepared_rows: &crate::ode::prepared::PreparedRows,
        admission: &super::streaming::StreamingAdmission,
        constants: Option<&[C]>,
        mut visitor: impl FnMut(std::ops::Range<usize>, FrobeniusColumn) -> Result<()>,
    ) -> Result<()> {
        let domain = NumericalDomain {
            p,
            values,
            strict: false,
            prepared_rows,
            admission: NumericalAdmission::Stream(admission),
            tolerance: p.tolerance(p.bits / 4),
            // A streamed basis is read through tolerances and refinements.
            #[cfg(feature = "native")]
            fixed_sums: true,
            #[cfg(feature = "native")]
            sparse: Default::default(),
            #[cfg(feature = "native")]
            fixed: Default::default(),
            #[cfg(feature = "native")]
            transform_groups: Default::default(),
            #[cfg(feature = "native")]
            resonant: super::resonant::ResonantFactors::for_system(self.source.matrix.len(), p),
        };
        self.recurrence_normal_visit(
            &domain,
            order,
            context,
            false,
            constants,
            |indices, normal| {
                let column = if self.identity_transformation() {
                    // The native column already has the physical coefficients and
                    // exponent. Move it without allocating a duplicate long series.
                    normal
                } else {
                    let mut transformed =
                        self.transform_recurrence(&domain, vec![normal], order, context)?;
                    transformed.pop().expect("one transformed Frobenius column")
                };
                visitor(
                    indices,
                    FrobeniusColumn {
                        exponent: column.exponent,
                        coefficients: column.coefficients,
                    },
                )
            },
        )
    }
}

/// Whole columns of a streamed basis, by basis index.
#[cfg(feature = "native")]
struct Collect {
    columns: Vec<Vec<Vec<Vec<C>>>>,
}

#[cfg(feature = "native")]
impl super::stream::BasisSink for Collect {
    fn order(&mut self, column: usize, k: usize, rows: &[Vec<C>]) -> Result<()> {
        let coefficients = self
            .columns
            .get_mut(column)
            .filter(|coefficients| coefficients.len() == k)
            .ok_or_else(|| Error::Numerical("Frobenius column order out of sequence".into()))?;
        coefficients.push(rows.to_vec());
        Ok(())
    }

    fn restart(&mut self) -> bool {
        for column in &mut self.columns {
            column.clear();
        }
        true
    }
}

impl PreparedFrobenius {
    /// [`Self::numerical_recurrence`] in fixed-width real arithmetic
    /// ([`real_recurrence`]), or `None` when it does not apply. A
    /// transformation that does not evaluate leaves its error to the MPFR
    /// recurrence, which raises it after its own.
    #[cfg(feature = "native")]
    fn real_full_basis(
        &self,
        domain: &NumericalDomain<'_>,
        order: usize,
        context: &RunContext,
    ) -> Result<Option<FrobeniusBasis>> {
        let Ok(terms) = self.transform_terms(domain, order, context) else {
            return Ok(None);
        };
        let n = self.source.matrix.len();
        let mut collect = Collect {
            columns: vec![Vec::new(); n],
        };
        match real_recurrence::run(self, domain, order, context, &terms, &mut collect)? {
            real_recurrence::Outcome::Done => {}
            real_recurrence::Outcome::NotReal | real_recurrence::Outcome::Restarted => {
                return Ok(None);
            }
        }
        let exponents = self.eigenspaces.iter().flat_map(|space| {
            std::iter::repeat_n(transformed_exponent(&space.exponent, terms.low), space.leading.len())
        });
        Ok(Some(FrobeniusBasis {
            columns: exponents
                .zip(collect.columns)
                .map(|(exponent, coefficients)| FrobeniusColumn {
                    exponent,
                    coefficients,
                })
                .collect(),
            precision: domain.p,
        }))
    }

    fn numerical_domain<'a>(
        &self,
        p: Precision,
        values: &'a ahash::HashMap<Atom, C>,
        strict: bool,
        prepared_rows: &'a crate::ode::prepared::PreparedRows,
        admission: &'a FullBasisAdmission,
    ) -> NumericalDomain<'a> {
        NumericalDomain {
            p,
            values,
            strict,
            prepared_rows,
            admission: NumericalAdmission::Full(admission),
            tolerance: p.tolerance(p.bits / 4),
            // A streamed basis is read through tolerances and refinements.
            #[cfg(feature = "native")]
            fixed_sums: !strict,
            #[cfg(feature = "native")]
            sparse: Default::default(),
            #[cfg(feature = "native")]
            fixed: Default::default(),
            #[cfg(feature = "native")]
            transform_groups: Default::default(),
            #[cfg(feature = "native")]
            resonant: super::resonant::ResonantFactors::for_system(self.source.matrix.len(), p),
        }
    }

    /// The basis transformation of [`Self::numerical_recurrence`].
    pub(super) fn numerical_transform_terms(
        &self,
        p: Precision,
        values: &ahash::HashMap<Atom, C>,
        order: usize,
        context: &RunContext,
        strict: bool,
        prepared_rows: &crate::ode::prepared::PreparedRows,
        admission: &FullBasisAdmission,
    ) -> Result<TransformTerms<C>> {
        let domain = self.numerical_domain(p, values, strict, prepared_rows, admission);
        self.transform_terms(&domain, order, context)
    }

    /// [`Self::numerical_recurrence`] streamed to `sink`: the same
    /// recurrence, eigenspace columns stepped together, and the same basis
    /// transformation `terms`, applied order by order. Each transformed order
    /// goes to `sink` once final and is then released, as are the normal-form
    /// orders the recurrence no longer reads, so no column is ever held whole.
    /// The sink sees every value [`Self::numerical_recurrence`] would return,
    /// bit for bit, column by column in increasing order; columns of one
    /// eigenspace interleave. An error is the one the full recurrence and
    /// transformation would return.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn numerical_recurrence_stream(
        &self,
        p: Precision,
        values: &ahash::HashMap<Atom, C>,
        order: usize,
        context: &RunContext,
        strict: bool,
        prepared_rows: &crate::ode::prepared::PreparedRows,
        admission: &FullBasisAdmission,
        terms: &TransformTerms<C>,
        sink: &mut dyn super::stream::BasisSink,
    ) -> Result<()> {
        let domain = self.numerical_domain(p, values, strict, prepared_rows, admission);
        // A real evaluation with fixed-width sums runs in fixed-width real
        // arithmetic ([`real_recurrence`]); the sink then has the whole basis.
        #[cfg(feature = "native")]
        if domain.fixed_sums {
            match real_recurrence::run(self, &domain, order, context, terms, sink)? {
                real_recurrence::Outcome::Done => return Ok(()),
                real_recurrence::Outcome::NotReal | real_recurrence::Outcome::Restarted => {}
            }
        }
        let mut stage = TransformStream {
            domain: &domain,
            terms,
            n: self.source.matrix.len(),
            pending: Default::default(),
            sink,
            deferred: None,
        };
        self.recurrence_normal_stream(&domain, order, context, true, None, &mut stage)?;
        stage.deferred.map_or(Ok(()), |(_, error)| Err(error))
    }
}

/// The basis transformation as a streaming stage. Transformed order `m`
/// takes normal orders `m - (high - low) ..= m` only, so it is final once
/// normal order `m` has arrived; the orders past the last normal one are the
/// partial sums the full transformation keeps as well.
struct TransformStream<'a, D: CoefficientDomain<Scalar = C>> {
    domain: &'a D,
    terms: &'a TransformTerms<C>,
    n: usize,
    /// Per column, its next `span + 1` transformed orders, from the next
    /// one to finish.
    pending: ahash::HashMap<usize, std::collections::VecDeque<Vec<Vec<C>>>>,
    sink: &'a mut dyn super::stream::BasisSink,
    /// The first value or row check failure, by (column, order). The full
    /// transformation checks after every recurrence has finished, so a
    /// recurrence error takes precedence.
    deferred: Option<((usize, usize), Error)>,
}

impl<D: CoefficientDomain<Scalar = C>> TransformStream<'_, D> {
    fn defer(&mut self, at: (usize, usize), error: Error) {
        if self.deferred.as_ref().is_none_or(|(first, _)| at < *first) {
            self.deferred = Some((at, error));
        }
    }

    fn emit(&mut self, column: usize, k: usize, rows: Vec<Vec<C>>) -> Result<()> {
        if let Err(error) = self.domain.check_rows(&rows) {
            self.defer((column, k), error);
        }
        self.sink.order(column, k, &rows)
    }
}

impl<D: CoefficientDomain<Scalar = C>> RecurrenceSink<C> for TransformStream<'_, D> {
    fn streaming(&self) -> bool {
        true
    }

    fn order(&mut self, column: usize, k: usize, rows: &[Vec<C>]) -> Result<()> {
        let width = self.terms.span() + 1;
        let (zero, n) = (self.domain.zero(), self.n);
        let buffer = self.pending.entry(column).or_default();
        while buffer.len() < width {
            buffer.push_back(vec![vec![zero.clone(); n]]);
        }
        let checked = transform_order(
            self.domain,
            &self.terms.terms,
            self.terms.low,
            n,
            rows,
            buffer.make_contiguous(),
        );
        let finished = buffer.pop_front().expect("a pending transformed order");
        if let Err(error) = checked {
            self.defer((column, k), error);
        }
        self.emit(column, k, finished)
    }

    fn column(&mut self, indices: std::ops::Range<usize>, column: RecurrenceColumn<C>) -> Result<()> {
        // The orders past the last normal one, as in the full transformation.
        let last = column.coefficients.len();
        if let Some(buffer) = self.pending.remove(&indices.start) {
            for (offset, rows) in buffer.into_iter().enumerate() {
                self.emit(indices.start, last + offset, rows)?;
            }
        }
        self.sink.column(indices.start)
    }
}

impl PreparedFrobenius {
    pub(super) fn recurrence_normal<D: CoefficientDomain>(
        &self,
        domain: &D,
        order: usize,
        context: &RunContext,
    ) -> Result<Vec<RecurrenceColumn<D::Scalar>>> {
        let mut columns = Vec::new();
        self.recurrence_normal_visit(domain, order, context, true, None, |_, column| {
            columns.push(column);
            Ok(())
        })?;
        Ok(columns)
    }

    fn recurrence_normal_visit<D: CoefficientDomain>(
        &self,
        domain: &D,
        order: usize,
        context: &RunContext,
        retain_solvers: bool,
        constants: Option<&[D::Scalar]>,
        visitor: impl FnMut(std::ops::Range<usize>, RecurrenceColumn<D::Scalar>) -> Result<()>,
    ) -> Result<()> {
        self.recurrence_normal_stream(
            domain,
            order,
            context,
            retain_solvers,
            constants,
            &mut Visit(visitor),
        )
    }

    /// The normal-form recurrence, column by column or, for a full basis,
    /// eigenspace by eigenspace with its columns stepped together. A
    /// streaming `sink` takes every order as soon as it is final; the
    /// recurrence then keeps only the orders it still reads.
    pub(super) fn recurrence_normal_stream<D: CoefficientDomain>(
        &self,
        domain: &D,
        order: usize,
        context: &RunContext,
        retain_solvers: bool,
        constants: Option<&[D::Scalar]>,
        sink: &mut dyn RecurrenceSink<D::Scalar>,
    ) -> Result<()> {
        let n = self.normal.matrix.len();
        if constants.is_some_and(|values| values.len() != n) {
            return Err(Error::InvalidInput("Frobenius constants dimension".into()));
        }
        domain.preflight(n, order)?;
        let polynomial_rows = domain.polynomial_rows(&self.normal, context)?;
        let mut a = vec![
            vec![vec![domain.zero(); n]; n];
            if polynomial_rows.is_some() {
                1
            } else {
                order + 1
            }
        ];
        if let Some(rows) = &polynomial_rows {
            for (i, row) in rows.iter().enumerate() {
                for (column, coefficients) in &row.entries {
                    a[0][i][*column] = coefficients[0].clone();
                }
            }
        } else {
            for (i, row) in self.normal.matrix.iter().enumerate() {
                context.cancellation.check()?;
                for (j, expr) in row.iter().enumerate() {
                    domain.preflight_series(expr, self.source.variable, order)?;
                    let expr = (expr * Atom::var(self.source.variable)).together().cancel();
                    let series = domain.series(&expr, self.source.variable, order)?;
                    for k in 0..=order {
                        a[k][i][j] = series[k].clone();
                    }
                }
            }
        }
        let zero = domain.zero();
        let sparse = a
            .iter()
            .map(|matrix| {
                matrix
                    .iter()
                    .enumerate()
                    .flat_map(|(i, row)| {
                        row.iter()
                            .enumerate()
                            .filter_map(|(j, value)| (value != &zero).then_some((i, j, value)))
                            .collect::<Vec<_>>()
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        // The residue is shared by every eigenspace and order; prepare its
        // shift-independent factorization parts only when a solve needs them.
        let mut prepared_residue: Option<D::Residue> = None;
        let rational = self
            .eigenspaces
            .iter()
            .map(|space| RationalExponent::read(&space.exponent))
            .collect::<Vec<_>>();
        // A streaming sink has every order as soon as it is final. The order-k
        // right-hand side of polynomial rows reads orders k - depth .. k - 1
        // only (`depth` the longest row polynomial's degree), so older orders
        // are released. A series right-hand side reads every earlier order.
        let window = if sink.streaming() {
            polynomial_rows.as_ref().map(|rows| {
                rows.iter()
                    .flat_map(|row| {
                        row.entries
                            .iter()
                            .map(|(_, polynomial)| polynomial.len())
                            .chain(std::iter::once(row.denominator.len()))
                    })
                    .max()
                    .unwrap_or(1)
                    .saturating_sub(1)
            })
        } else {
            None
        };
        let mut first_column = 0;
        for (index, space) in self.eigenspaces.iter().enumerate() {
            context.cancellation.check()?;
            let lambda = &space.exponent;
            let exponent = domain.evaluate(lambda)?;
            // A resonance depends on the exponent, order and domain, not on the
            // leading vector. Build this prefix lazily so an early error or
            // cancellation does not require examining the rest of the series.
            let mut resonances = Vec::new();
            let mut resonance_at = |k: usize| -> Result<bool> {
                if let Some(&resonant) = resonances.get(k - 1) {
                    return Ok(resonant);
                }
                debug_assert_eq!(k, resonances.len() + 1);
                let resonant = self.recurrence_resonance(domain, &rational, index, k)?;
                resonances.push(resonant);
                Ok(resonant)
            };
            // Numerical constants can be combined before recurrence only when
            // no positive-order singular solve can be reached. Use precisely
            // the original exact-or-near predicate, including all exponents.
            let mut contracted = constants.is_some() && space.leading.len() > 1;
            if contracted {
                'orders: for k in 1..=order {
                    context.cancellation.check()?;
                    if resonance_at(k)? {
                        contracted = false;
                        break 'orders;
                    }
                }
            }
            // A full basis solves every column of an eigenspace with the same
            // factorization, or the same resonant system, at each order: step
            // the columns together through the orders, so that one
            // factorization is live instead of one per order. Each column
            // takes the same operations in the same order as on its own; an
            // error is that of the lowest failing column, as when the columns
            // run one after another: a failing column stops, the columns
            // before it continue, and the columns after it are dropped.
            let stepped = retain_solvers && !contracted && space.leading.len() > 1;
            let emitted = if contracted { 1 } else { space.leading.len() };
            let lanes: Vec<Vec<usize>> = if stepped {
                vec![(0..emitted).collect()]
            } else {
                (0..emitted).map(|column| vec![column]).collect()
            };
            for lane in lanes {
                // (indices, coefficients, logs) of each column still running.
                let mut states = Vec::with_capacity(lane.len());
                let mut failure = None;
                for &column in &lane {
                    let indices = if contracted {
                        first_column..first_column + space.leading.len()
                    } else {
                        first_column + column..first_column + column + 1
                    };
                    let state = (|| -> Result<(Vec<Vec<Vec<D::Scalar>>>, usize)> {
                        context.cancellation.check()?;
                        let mut leading = if contracted {
                            let logs = space.leading.iter().map(Vec::len).max().unwrap_or(1);
                            // Admit before the temporary combined seed is allocated.
                            domain.preflight_column(n, order, logs)?;
                            let mut combined = vec![vec![domain.zero(); n]; logs];
                            for (offset, vector) in space.leading.iter().enumerate() {
                                context.cancellation.check()?;
                                let weight =
                                    &constants.expect("contracted constants")[first_column + offset];
                                for (destination, row) in combined.iter_mut().zip(vector) {
                                    for (sum, entry) in destination.iter_mut().zip(row) {
                                        *sum = domain
                                            .add(sum, &domain.mul(weight, &domain.evaluate(entry)?));
                                        domain.check_value(sum)?;
                                    }
                                }
                            }
                            combined
                        } else {
                            space.leading[column]
                                .iter()
                                .map(|log| {
                                    log.iter()
                                        .map(|x| domain.evaluate(x))
                                        .collect::<Result<Vec<_>>>()
                                })
                                .collect::<Result<Vec<_>>>()?
                        };
                        while leading.len() > 1 && leading.last().unwrap().iter().all(|v| v == &zero) {
                            leading.pop();
                        }
                        let logs = leading.len();
                        domain.preflight_column(n, order, logs)?;
                        Ok((vec![leading], logs))
                    })()
                    .and_then(|(coefficients, logs)| {
                        if sink.streaming() {
                            sink.order(indices.start, 0, &coefficients[0])?;
                        }
                        Ok((coefficients, logs))
                    });
                    match state {
                        Ok((coefficients, logs)) => states.push((indices, coefficients, logs)),
                        Err(error) => {
                            failure = Some(error);
                            break;
                        }
                    }
                }
                for k in 1..=order {
                    if states.is_empty() {
                        break;
                    }
                    // The factorization and the resonant system of this order,
                    // built by the first column that needs them.
                    let mut solver: Option<D::Solver> = None;
                    let mut singular: Option<Vec<Vec<D::Scalar>>> = None;
                    for c in 0..states.len() {
                        let (indices, coefficients, logs) = &mut states[c];
                        let step = (|| -> Result<()> {
                            context.cancellation.check()?;
                            let resonance = resonance_at(k)?;
                            if contracted && resonance {
                                return Err(Error::Numerical(
                                    "contracted Frobenius group reached a singular recurrence".into(),
                                ));
                            }
                            let mut rhs;
                            if let Some(rows) = &polynomial_rows {
                                rhs = match domain.polynomial_rhs(
                                    rows,
                                    coefficients,
                                    k,
                                    &exponent,
                                    n,
                                    *logs,
                                ) {
                                    Some(rhs) => rhs,
                                    None => polynomial_rhs(
                                        domain,
                                        rows,
                                        coefficients,
                                        k,
                                        &exponent,
                                        n,
                                        *logs,
                                    ),
                                };
                            } else {
                                rhs = vec![vec![domain.zero(); n]; *logs];
                                for j in 1..=k {
                                    for (l, previous) in coefficients[k - j].iter().enumerate() {
                                        for &(i, column, value) in &sparse[j] {
                                            if previous[column] != zero {
                                                rhs[l][i] = domain.add(
                                                    &rhs[l][i],
                                                    &domain.mul(value, &previous[column]),
                                                );
                                                domain.check_value(&rhs[l][i])?;
                                            }
                                        }
                                    }
                                }
                            }
                            // Every row is assigned below: by the resonant solve, or by
                            // the triangular solves from the last logarithm down.
                            let mut next = vec![Vec::new(); *logs];
                            let mut resonant_scales = None;
                            if resonance {
                                let m = singular.get_or_insert_with(|| {
                                    let shift = domain.add(&exponent, &domain.integer(k as i64));
                                    let mut matrix = a[0]
                                        .iter()
                                        .map(|row| row.iter().map(|v| domain.neg(v)).collect::<Vec<_>>())
                                        .collect::<Vec<_>>();
                                    for (i, row) in matrix.iter_mut().enumerate() {
                                        row[i] = domain.add(&row[i], &shift);
                                    }
                                    matrix
                                });
                                let structure =
                                    |count| self.resonant_structure(index, k, count, context);
                                let shift = domain.add(&exponent, &domain.integer(k as i64));
                                let rhs_scales = if domain.scalar_magnitude(&zero).is_some() {
                                    Some(if let Some(rows) = &polynomial_rows {
                                        polynomial_rhs_scales(
                                            domain,
                                            rows,
                                            coefficients,
                                            k,
                                            &exponent,
                                            n,
                                            *logs,
                                        )
                                    } else {
                                        sparse_rhs_scales(
                                            domain,
                                            &sparse,
                                            coefficients,
                                            k,
                                            n,
                                            *logs,
                                        )
                                    })
                                } else {
                                    None
                                };
                                let (solved, scales) = resonant_next(
                                    domain,
                                    m,
                                    &shift,
                                    &rhs,
                                    rhs_scales.as_deref(),
                                    *logs,
                                    n,
                                    &structure,
                                    context,
                                )?;
                                next = solved;
                                resonant_scales = scales;
                            } else {
                                if solver.is_none() {
                                    let residue = prepared_residue
                                        .get_or_insert_with(|| domain.residue(&a[0], &self.blocks));
                                    let shift = domain.add(&exponent, &domain.integer(k as i64));
                                    solver = Some(domain.shifted_solver(
                                        residue,
                                        &shift,
                                        &self.blocks,
                                        context,
                                    )?);
                                }
                                let solver = solver.as_ref().unwrap();
                                for l in (0..*logs).rev() {
                                    if l + 1 < *logs {
                                        for i in 0..n {
                                            rhs[l][i] = domain.sub(
                                                &rhs[l][i],
                                                &domain.scale(&next[l + 1][i], (l + 1) as i64, 1),
                                            );
                                        }
                                    }
                                    next[l] = domain.solve(solver, &rhs[l])?;
                                }
                            }
                            // Never trim a logarithm that this resonant order
                            // just added after certifying an inconsistency.
                            let min_logs = if resonance && next.len() > *logs {
                                next.len()
                            } else {
                                1
                            };
                            let mut popped: Option<Vec<D::Scalar>> = None;
                            while next.len() > min_logs {
                                let last_idx = next.len() - 1;
                                let last = &next[last_idx];
                                let trim = if contracted || last.iter().all(|v| v == &zero) {
                                    last.iter().all(|v| v == &zero)
                                } else if resonance {
                                    domain.trailing_log_zero(
                                        last,
                                        resonant_scales.as_ref().map(|s| s[last_idx].as_slice()),
                                    )
                                } else if domain.trims_rounded_trailing() {
                                    (0..n).all(|i| {
                                        if rhs[last_idx][i] == zero {
                                            return true;
                                        }
                                        let mut scale = if let Some(rows) = &polynomial_rows {
                                            polynomial_rhs_row_scale(
                                                domain,
                                                &rows[i],
                                                i,
                                                coefficients,
                                                k,
                                                &exponent,
                                                last_idx,
                                            )
                                        } else {
                                            sparse_rhs_row_scale(
                                                domain,
                                                &sparse,
                                                i,
                                                coefficients,
                                                k,
                                                last_idx,
                                            )
                                        };
                                        if let Some(upper) = &popped
                                            && let Some(m) = domain.scalar_magnitude(&upper[i])
                                        {
                                            scale = scale
                                                + &(Float::with_val(53, (last_idx + 1) as u64) * &m);
                                        }
                                        domain.is_scaled_zero(&rhs[last_idx][i], &scale)
                                    })
                                } else {
                                    false
                                };
                                if !trim {
                                    break;
                                }
                                popped = next.pop();
                            }
                            domain.check_rows(&next)?;
                            *logs = (*logs).max(next.len());
                            domain.preflight_column(n, order, *logs)?;
                            coefficients.push(next);
                            if sink.streaming() {
                                sink.order(indices.start, k, &coefficients[k])?;
                                if let Some(depth) = window
                                    && k >= depth
                                {
                                    coefficients[k - depth] = Vec::new();
                                }
                            }
                            Ok(())
                        })();
                        if let Err(error) = step {
                            // Later columns would not have started.
                            states.truncate(c);
                            failure = Some(error);
                            break;
                        }
                    }
                }
                for (indices, coefficients, _) in states {
                    sink.column(
                        indices,
                        RecurrenceColumn {
                            exponent: lambda.clone(),
                            coefficients,
                        },
                    )?;
                }
                if let Some(error) = failure {
                    return Err(error);
                }
            }
            first_column += space.leading.len();
        }
        if first_column != n {
            return Err(Error::Numerical("incomplete Frobenius eigenspaces".into()));
        }
        Ok(())
    }

    /// Whether `lambda + order` is, or numerically is, another exponent, with
    /// `lambda` the exponent of eigenspace `space`. `rational` holds the
    /// exponents that are complex rational numbers: their exact differences
    /// are compared without symbolic normalisation, and differences far from
    /// every integer need no numerical test. Every other difference takes the
    /// exact symbolic test.
    fn recurrence_resonance<D: CoefficientDomain>(
        &self,
        domain: &D,
        rational: &[Option<RationalExponent>],
        space: usize,
        order: usize,
    ) -> Result<bool> {
        let lambda = &self.eigenspaces[space].exponent;
        let far = domain.far_differences_are_nonresonant();
        for (other, exact) in self.eigenspaces.iter().zip(rational) {
            if let (Some(a), Some(b)) = (&rational[space], exact) {
                match a.shifted_difference(order, b) {
                    RationalDifference::Zero => return Ok(true),
                    RationalDifference::Far if far => continue,
                    _ => {}
                }
            }
            let difference = (lambda + Atom::num(order as i64) - &other.exponent)
                .together()
                .cancel();
            if difference.is_zero() || domain.near_resonance(&difference)? {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// The solution of a resonant order: the system of `m = (lambda + k) I - R`
/// coupled through the logarithms, with `extra` more logarithms than `rhs`
/// until it closes.
#[allow(clippy::too_many_arguments)]
fn resonant_next<D: CoefficientDomain>(
    domain: &D,
    m: &[Vec<D::Scalar>],
    shift: &D::Scalar,
    rhs: &[Vec<D::Scalar>],
    rhs_scales: Option<&[Vec<Float>]>,
    logs: usize,
    n: usize,
    structure: &dyn Fn(usize) -> Result<Option<std::sync::Arc<super::resonant::ResonantStructure>>>,
    context: &RunContext,
) -> Result<(Vec<Vec<D::Scalar>>, Option<Vec<Vec<Float>>>)> {
    for extra in 0..=n {
        context.cancellation.check()?;
        let count = logs + extra;
        let size = n
            .checked_mul(count)
            .ok_or_else(|| Error::Limit("Frobenius resonant dimension overflow".into()))?;
        domain.preflight_matrix(size)?;
        // Read in place by a factored solve, held whole by the others.
        let system = super::resonant::LogCoupled::new(
            m,
            count,
            |coupling| domain.integer(coupling as i64),
            domain.zero(),
        );
        let mut extended = rhs.to_vec();
        extended.resize(count, vec![domain.zero(); n]);
        let flat_scales = rhs_scales.map(|scales| {
            let mut ext = scales.to_vec();
            ext.resize(count, vec![Float::with_val(53, 0); n]);
            ext.into_iter().flatten().collect::<Vec<_>>()
        });
        let exact = if domain.exact_structures() {
            structure(count)?
        } else {
            None
        };
        match domain.solve_resonant(
            exact.as_ref(),
            shift,
            system,
            extended.into_iter().flatten().collect(),
            flat_scales.as_deref(),
            context,
        ) {
            Ok((flat, scales)) => {
                let values = flat.chunks(n).map(|r| r.to_vec()).collect();
                let scales = scales.map(|s| s.chunks(n).map(|r| r.to_vec()).collect());
                return Ok((values, scales));
            }
            Err(Error::Numerical(_)) => continue,
            Err(e) => return Err(e),
        }
    }
    Err(Error::Numerical(
        "resonant recurrence did not close with sufficient logarithms".into(),
    ))
}

/// Single-row, single-log assembly majorant of [`polynomial_rhs`].
fn polynomial_rhs_row_scale<D: CoefficientDomain>(
    domain: &D,
    row: &RecurrenceRow<D::Scalar>,
    i: usize,
    coefficients: &[Vec<Vec<D::Scalar>>],
    k: usize,
    exponent: &D::Scalar,
    l: usize,
) -> Float {
    let zero = domain.zero();
    let mag = |v: &D::Scalar| domain.scalar_magnitude(v).unwrap_or_else(|| Float::with_val(53, 0));
    let mut scale = Float::with_val(53, 0);
    for (column, polynomial) in &row.entries {
        for (j, value) in polynomial.iter().enumerate().skip(1).take(k) {
            if value == &zero {
                continue;
            }
            if let Some(previous) = coefficients[k - j].get(l)
                && previous[*column] != zero
            {
                let term = mag(value) * &mag(&previous[*column]);
                scale = scale + &term;
            }
        }
    }
    for (j, value) in row.denominator.iter().enumerate().skip(1).take(k) {
        if value == &zero {
            continue;
        }
        let previous = &coefficients[k - j];
        let Some(previous_row) = previous.get(l) else {
            continue;
        };
        let weight = domain.add(exponent, &domain.integer((k - j) as i64));
        let mut d_scale = mag(&weight) * &mag(&previous_row[i]);
        if let Some(next_log) = previous.get(l + 1) {
            let log_term = Float::with_val(53, (l + 1) as u64) * &mag(&next_log[i]);
            d_scale = d_scale + &log_term;
        }
        let term = mag(value) * &d_scale;
        scale = scale + &term;
    }
    scale
}

/// Single-row, single-log assembly majorant of the sparse series right-hand side.
fn sparse_rhs_row_scale<D: CoefficientDomain>(
    domain: &D,
    sparse: &[Vec<(usize, usize, &D::Scalar)>],
    i: usize,
    coefficients: &[Vec<Vec<D::Scalar>>],
    k: usize,
    l: usize,
) -> Float {
    let zero = domain.zero();
    let mag = |v: &D::Scalar| domain.scalar_magnitude(v).unwrap_or_else(|| Float::with_val(53, 0));
    let mut scale = Float::with_val(53, 0);
    for j in 1..=k {
        let Some(previous) = coefficients[k - j].get(l) else {
            continue;
        };
        for &(row_i, column, value) in &sparse[j] {
            if row_i == i && previous[column] != zero {
                let term = mag(value) * &mag(&previous[column]);
                scale = scale + &term;
            }
        }
    }
    scale
}

/// Per-row assembly majorants of [`polynomial_rhs`] for resonant orders.
fn polynomial_rhs_scales<D: CoefficientDomain>(
    domain: &D,
    rows: &[RecurrenceRow<D::Scalar>],
    coefficients: &[Vec<Vec<D::Scalar>>],
    k: usize,
    exponent: &D::Scalar,
    n: usize,
    logs: usize,
) -> Vec<Vec<Float>> {
    let zero = domain.zero();
    let mag = |v: &D::Scalar| domain.scalar_magnitude(v).unwrap_or_else(|| Float::with_val(53, 0));
    let mut scales = vec![vec![Float::with_val(53, 0); n]; logs];
    for (i, row) in rows.iter().enumerate() {
        for (column, polynomial) in &row.entries {
            for (j, value) in polynomial.iter().enumerate().skip(1).take(k) {
                if value == &zero {
                    continue;
                }
                let mv = mag(value);
                for (l, previous) in coefficients[k - j].iter().enumerate() {
                    if previous[*column] != zero {
                        let term = mv.clone() * &mag(&previous[*column]);
                        scales[l][i] = scales[l][i].clone() + &term;
                    }
                }
            }
        }
        for (j, value) in row.denominator.iter().enumerate().skip(1).take(k) {
            if value == &zero {
                continue;
            }
            let mv = mag(value);
            let previous = &coefficients[k - j];
            let weight = domain.add(exponent, &domain.integer((k - j) as i64));
            let mw = mag(&weight);
            for (l, previous_row) in previous.iter().enumerate() {
                let mut d_scale = mw.clone() * &mag(&previous_row[i]);
                if let Some(next_log) = previous.get(l + 1) {
                    let log_term = Float::with_val(53, (l + 1) as u64) * &mag(&next_log[i]);
                    d_scale = d_scale + &log_term;
                }
                let term = mv.clone() * &d_scale;
                scales[l][i] = scales[l][i].clone() + &term;
            }
        }
    }
    scales
}

/// Per-row assembly majorants of the sparse series right-hand side for
/// resonant orders.
fn sparse_rhs_scales<D: CoefficientDomain>(
    domain: &D,
    sparse: &[Vec<(usize, usize, &D::Scalar)>],
    coefficients: &[Vec<Vec<D::Scalar>>],
    k: usize,
    n: usize,
    logs: usize,
) -> Vec<Vec<Float>> {
    let zero = domain.zero();
    let mag = |v: &D::Scalar| domain.scalar_magnitude(v).unwrap_or_else(|| Float::with_val(53, 0));
    let mut scales = vec![vec![Float::with_val(53, 0); n]; logs];
    for j in 1..=k {
        for (l, previous) in coefficients[k - j].iter().enumerate() {
            for &(i, column, value) in &sparse[j] {
                if previous[column] != zero {
                    let term = mag(value) * &mag(&previous[column]);
                    scales[l][i] = scales[l][i].clone() + &term;
                }
            }
        }
    }
    scales
}

/// An exponent that is a complex rational number.
pub(super) struct RationalExponent {
    re: Rational,
    im: Rational,
}

#[derive(Debug, PartialEq)]
pub(super) enum RationalDifference {
    Zero,
    /// A real or imaginary part of magnitude at least 1/1024.
    Far,
    Near,
}

impl RationalExponent {
    pub(super) fn read(exponent: &Atom) -> Option<Self> {
        let AtomView::Num(n) = exponent.as_view() else {
            return None;
        };
        match n.get_coeff_view().to_owned() {
            Coefficient::Complex(c) => Some(Self { re: c.re, im: c.im }),
            _ => None,
        }
    }

    /// The exact `self + order - other`: the number the symbolic difference
    /// of two numerical atoms normalises to.
    pub(super) fn shifted_difference(&self, order: usize, other: &Self) -> RationalDifference {
        let re = &(&self.re + &Rational::from(order as i64)) - &other.re;
        let im = &self.im - &other.im;
        if re.is_zero() && im.is_zero() {
            return RationalDifference::Zero;
        }
        let bound = Rational::from((1, 1024));
        if re.abs() >= bound || im.abs() >= bound {
            RationalDifference::Far
        } else {
            RationalDifference::Near
        }
    }
}
/// The exact basis transformation `T(x) = sum_s T_s x^s`, evaluated: its
/// nonzero terms `(row, column, shift, value)` in row, column and power
/// order, and the range `low..=high` of their shifts.
pub(super) struct TransformTerms<S> {
    pub(super) terms: Vec<(usize, usize, i64, S)>,
    pub(super) low: i64,
    pub(super) high: i64,
}

impl<S> TransformTerms<S> {
    /// The number of orders one normal-form order spreads over, less one.
    pub(super) fn span(&self) -> usize {
        (self.high - self.low) as usize
    }
}

impl PreparedFrobenius {
    pub(super) fn transform_terms<D: CoefficientDomain>(
        &self,
        domain: &D,
        order: usize,
        context: &RunContext,
    ) -> Result<TransformTerms<D::Scalar>> {
        let mut terms = Vec::new();
        let mut low = 0_i64;
        let mut high = 0_i64;
        for (i, row) in self.transformation.iter().enumerate() {
            context.cancellation.check()?;
            for (j, entry) in row.iter().enumerate() {
                if entry.is_zero() {
                    continue;
                }
                domain.preflight_series(entry, self.source.variable, order)?;
                let series = entry
                    .series(self.source.variable, 0, order as i64 + 1)
                    .map_err(|e| Error::Unsupported(e.to_string()))?;
                for (power, coefficient) in series.terms() {
                    let shift = power.to_string().parse::<i64>().map_err(|_| {
                        Error::Unsupported("noninteger basis transformation power".into())
                    })?;
                    low = low.min(shift);
                    high = high.max(shift);
                    terms.push((i, j, shift, domain.evaluate(coefficient)?));
                }
            }
        }
        if high - low > 256 {
            return Err(Error::Limit("normalization power span exceeds 256".into()));
        }
        domain.preflight(
            self.source.matrix.len(),
            order
                .checked_add((high - low) as usize)
                .ok_or_else(|| Error::Limit("Frobenius normalization order overflow".into()))?,
        )?;
        Ok(TransformTerms { terms, low, high })
    }

    /// The column exponents of an evaluation of this preparation to
    /// `order`, in column order: each eigenspace's exponent shifted by the
    /// lowest power of the basis transformation ([`transformed_exponent`]),
    /// once per leading vector. Exact, without an evaluation: the lowest
    /// power is that [`Self::transform_terms`] finds, from the same series
    /// of the transformation's entries, and it is the same at every order
    /// (an entry's negative powers are all below any truncation), sample
    /// and precision.
    pub(crate) fn basis_exponents(&self, order: usize, context: &RunContext) -> Result<Vec<Atom>> {
        let mut low = 0_i64;
        for row in &self.transformation {
            context.cancellation.check()?;
            for entry in row.iter().filter(|entry| !entry.is_zero()) {
                let series = entry
                    .series(self.source.variable, 0, order as i64 + 1)
                    .map_err(|e| Error::Unsupported(e.to_string()))?;
                for (power, _) in series.terms() {
                    let shift = power.to_string().parse::<i64>().map_err(|_| {
                        Error::Unsupported("noninteger basis transformation power".into())
                    })?;
                    low = low.min(shift);
                }
            }
        }
        Ok(self
            .eigenspaces
            .iter()
            .flat_map(|space| {
                std::iter::repeat_n(
                    transformed_exponent(&space.exponent, low),
                    space.leading.len(),
                )
            })
            .collect())
    }

    pub(super) fn transform_recurrence<D: CoefficientDomain>(
        &self,
        domain: &D,
        mut columns: Vec<RecurrenceColumn<D::Scalar>>,
        order: usize,
        context: &RunContext,
    ) -> Result<Vec<RecurrenceColumn<D::Scalar>>> {
        let TransformTerms { terms, low, high } = self.transform_terms(domain, order, context)?;
        for column in &mut columns {
            context.cancellation.check()?;
            let mut transformed = vec![
                vec![vec![domain.zero(); self.source.matrix.len()]];
                column.coefficients.len() + (high - low) as usize
            ];
            for (k, logs) in column.coefficients.iter().enumerate() {
                transform_order(
                    domain,
                    &terms,
                    low,
                    self.source.matrix.len(),
                    logs,
                    &mut transformed[k..],
                )?;
            }
            column.exponent = transformed_exponent(&column.exponent, low);
            column.coefficients = transformed;
        }
        for column in &columns {
            for rows in &column.coefficients {
                domain.check_rows(rows)?;
            }
        }
        Ok(columns)
    }
}

/// The exponent of a transformed column.
pub(super) fn transformed_exponent(exponent: &Atom, low: i64) -> Atom {
    (exponent + Atom::num(low)).together().cancel()
}

/// Add one normal-form order `logs` into the transformed orders it reaches:
/// `destination[s - low]` takes the terms of shift `s`, so `destination`
/// starts at the transformed order of the same index. Each transformed
/// entry takes its terms in order, normal order by normal order.
pub(super) fn transform_order<D: CoefficientDomain>(
    domain: &D,
    terms: &[(usize, usize, i64, D::Scalar)],
    low: i64,
    n: usize,
    logs: &[Vec<D::Scalar>],
    destination: &mut [Vec<Vec<D::Scalar>>],
) -> Result<()> {
    if let Some(done) = domain.transform_order(terms, low, n, logs, destination) {
        return done;
    }
    for (l, row) in logs.iter().enumerate() {
        for (i, j, shift, coefficient) in terms {
            let destination = &mut destination[(shift - low) as usize];
            destination.resize_with(destination.len().max(l + 1), || vec![domain.zero(); n]);
            destination[l][*i] = domain.add(&destination[l][*i], &domain.mul(coefficient, &row[*j]));
            domain.check_value(&destination[l][*i])?;
        }
    }
    Ok(())
}

/// The terms of [`transform_order`] that add into one transformed entry:
/// its row, its shift and the indices of its terms, in term order.
#[cfg(feature = "native")]
pub(super) type TransformGroup = (usize, i64, Vec<usize>);

/// `terms` grouped by the transformed entry they add into, `(row, shift)`,
/// each group's terms in their order: the order in which
/// [`transform_order`] adds them into that entry.
#[cfg(feature = "native")]
pub(super) fn transform_groups<S>(terms: &[(usize, usize, i64, S)]) -> Vec<TransformGroup> {
    let mut index = ahash::HashMap::<(usize, i64), usize>::default();
    let mut groups: Vec<TransformGroup> = Vec::new();
    for (t, (i, _, shift, _)) in terms.iter().enumerate() {
        let g = *index.entry((*i, *shift)).or_insert_with(|| {
            groups.push((*i, *shift, Vec::new()));
            groups.len() - 1
        });
        groups[g].2.push(t);
    }
    groups
}

/// [`transform_order`] with each transformed entry summed in a register
/// ([`crate::numeric::kernel`] replicas of the same operations): every entry
/// takes the same terms in the same order, and only the sums are allocated.
#[cfg(feature = "native")]
fn numerical_transform_order(
    p: Precision,
    terms: &[(usize, usize, i64, C)],
    groups: &[TransformGroup],
    low: i64,
    n: usize,
    logs: &[Vec<C>],
    destination: &mut [Vec<Vec<C>>],
) {
    use crate::numeric::kernel::{Kernel, Raw};
    let mut kernel = Kernel::new(p);
    let mut sum = Raw::zero(p);
    for (l, row) in logs.iter().enumerate() {
        for (i, shift, members) in groups {
            let destination = &mut destination[(shift - low) as usize];
            destination.resize_with(destination.len().max(l + 1), || vec![p.zero(); n]);
            let entry = &mut destination[l][*i];
            if sum.load(entry) {
                for &t in members {
                    let (_, j, _, coefficient) = &terms[t];
                    kernel.mul_add(&mut sum, coefficient, &row[*j]);
                }
                *entry = sum.to_complex();
            } else {
                for &t in members {
                    let (_, j, _, coefficient) = &terms[t];
                    *entry = p.add(entry, &p.mul(coefficient, &row[*j]));
                }
            }
        }
    }
}

/// The right-hand side of order `k` from polynomial rows: the shifted
/// numerator products minus the denominator's derivative terms, per row.
fn polynomial_rhs<D: CoefficientDomain>(
    domain: &D,
    rows: &[RecurrenceRow<D::Scalar>],
    coefficients: &[Vec<Vec<D::Scalar>>],
    k: usize,
    exponent: &D::Scalar,
    n: usize,
    logs: usize,
) -> Vec<Vec<D::Scalar>> {
    let zero = domain.zero();
    let mut rhs = vec![vec![domain.zero(); n]; logs];
    for (i, row) in rows.iter().enumerate() {
        for (column, polynomial) in &row.entries {
            for (j, value) in polynomial.iter().enumerate().skip(1).take(k) {
                if value == &zero {
                    continue;
                }
                for (l, previous) in coefficients[k - j].iter().enumerate() {
                    if previous[*column] != zero {
                        rhs[l][i] = domain.add(&rhs[l][i], &domain.mul(value, &previous[*column]));
                    }
                }
            }
        }
        for (j, value) in row.denominator.iter().enumerate().skip(1).take(k) {
            if value == &zero {
                continue;
            }
            let previous = &coefficients[k - j];
            let weight = domain.add(exponent, &domain.integer((k - j) as i64));
            for (l, previous_row) in previous.iter().enumerate() {
                let mut derivative = domain.mul(&weight, &previous_row[i]);
                if let Some(next_log) = previous.get(l + 1) {
                    derivative =
                        domain.add(&derivative, &domain.scale(&next_log[i], (l + 1) as i64, 1));
                }
                rhs[l][i] = domain.sub(&rhs[l][i], &domain.mul(value, &derivative));
            }
        }
    }
    rhs
}

/// The terms of one polynomial row that the right-hand side of a positive
/// order can read: past the constant term, with zero coefficients left out.
#[cfg(feature = "native")]
pub(super) struct SparseRow {
    /// Per entry, in row order: its column and `(power, coefficient)` pairs
    /// in increasing power.
    entries: Vec<(usize, Vec<(usize, C)>)>,
    /// The denominator's `(power, coefficient)` pairs in increasing power.
    denominator: Vec<(usize, C)>,
}

/// The rows' nonzero terms of positive power, in the order
/// [`polynomial_rhs`] visits them. A coefficient is left out exactly when it
/// compares equal to zero there (either sign), so every visited term is kept.
#[cfg(feature = "native")]
pub(super) fn sparse_rows(p: Precision, rows: &[RecurrenceRow<C>]) -> Vec<SparseRow> {
    let zero = p.zero();
    let terms = |polynomial: &[C]| {
        polynomial
            .iter()
            .enumerate()
            .skip(1)
            .filter(|(_, value)| *value != &zero)
            .map(|(j, value)| (j, value.clone()))
            .collect::<Vec<_>>()
    };
    rows.iter()
        .map(|row| SparseRow {
            entries: row
                .entries
                .iter()
                .map(|(column, polynomial)| (*column, terms(polynomial)))
                .collect(),
            denominator: terms(&row.denominator),
        })
        .collect()
}

/// `value != p.zero()`, by MPFR's zero test of each part: a part compares
/// equal to the positive zero exactly when it is a zero of either sign.
#[cfg(feature = "native")]
#[inline]
fn nonzero(value: &C) -> bool {
    !(crate::numeric::exactly_zero(&value.re) && crate::numeric::exactly_zero(&value.im))
}

/// The numerical right-hand side of order `k`: fixed-width sums
/// ([`fixed_rhs`]) for a domain that takes them and whose rows and coefficients fit,
/// otherwise the MPFR registers of [`numerical_polynomial_rhs`].
#[cfg(feature = "native")]
#[allow(clippy::too_many_arguments)]
fn rhs_for_domain(
    p: Precision,
    fixed_sums: bool,
    fixed: &std::cell::OnceCell<Option<fixed_rhs::FixedRows>>,
    row_count: usize,
    rows: &[SparseRow],
    coefficients: &[Vec<Vec<C>>],
    k: usize,
    exponent: &C,
    n: usize,
    logs: usize,
) -> Vec<Vec<C>> {
    // The generic loop indexes `rhs[l][i]` for every row: keep its panic.
    assert!(row_count <= n, "Frobenius recurrence row out of range");
    if fixed_sums
        && let Some(rows) = fixed.get_or_init(|| fixed_rhs::FixedRows::new(p, rows))
        && let Some(rhs) = rows.rhs(p, coefficients, k, exponent, n, logs)
    {
        return rhs;
    }
    numerical_polynomial_rhs(p, row_count, rows, coefficients, k, exponent, n, logs)
}

#[cfg(feature = "native")]
#[path = "fixed_rhs.rs"]
mod fixed_rhs;

#[cfg(feature = "native")]
#[path = "real_recurrence.rs"]
mod real_recurrence;

/// [`polynomial_rhs`] for numerical coefficients, with each row's sums held
/// in [`kernel`](crate::numeric::kernel) registers: the same products, sums
/// and differences in the same order, so the identical values, allocating
/// only the derivative terms and the returned entries. The rows come as
/// [`sparse_rows`]: the coefficients `polynomial_rhs` skips as zero are
/// absent, and the coefficient tests use MPFR's zero predicate.
#[cfg(feature = "native")]
#[allow(clippy::too_many_arguments)]
fn numerical_polynomial_rhs(
    p: Precision,
    row_count: usize,
    rows: &[SparseRow],
    coefficients: &[Vec<Vec<C>>],
    k: usize,
    exponent: &C,
    n: usize,
    logs: usize,
) -> Vec<Vec<C>> {
    use crate::numeric::kernel::{Kernel, Raw};
    // The generic loop indexes `rhs[l][i]` for every row: keep its panic.
    assert!(row_count <= n, "Frobenius recurrence row out of range");
    let zero = p.zero();
    let mut kernel = Kernel::new(p);
    let mut sums = (0..logs).map(|_| Raw::zero(p)).collect::<Vec<_>>();
    // `exponent + (k - j)` is the same for every row.
    let mut weights: Vec<Option<C>> = vec![None; k + 1];
    let mut rhs = vec![Vec::with_capacity(n); logs];
    for (i, row) in rows.iter().enumerate() {
        for sum in &mut sums {
            sum.set_zero();
        }
        for (column, terms) in &row.entries {
            for (j, value) in terms {
                if *j > k {
                    break;
                }
                for (l, previous) in coefficients[k - j].iter().enumerate() {
                    if nonzero(&previous[*column]) {
                        kernel.mul_add(&mut sums[l], value, &previous[*column]);
                    }
                }
            }
        }
        for (j, value) in &row.denominator {
            let j = *j;
            if j > k {
                break;
            }
            let previous = &coefficients[k - j];
            let weight = weights[j].get_or_insert_with(|| p.add(exponent, &p.i((k - j) as i64)));
            for (l, previous_row) in previous.iter().enumerate() {
                let mut derivative = p.mul(weight, &previous_row[i]);
                if let Some(next_log) = previous.get(l + 1) {
                    derivative = p.add(&derivative, &p.scale(&next_log[i], (l + 1) as i64, 1));
                }
                kernel.mul_sub(&mut sums[l], value, &derivative);
            }
        }
        for (destination, sum) in rhs.iter_mut().zip(&sums) {
            destination.push(sum.to_complex());
        }
    }
    // Rows beyond the system's (none in a well-formed recurrence) stay zero.
    for destination in &mut rhs {
        destination.resize(n, zero.clone());
    }
    rhs
}

#[cfg(test)]
#[path = "stepped_tests.rs"]
pub(super) mod stepped_tests;

#[cfg(all(test, feature = "native"))]
mod tests {
    use super::*;

    /// Only the arithmetic of [`NumericalDomain`], for the generic loops.
    struct Arithmetic(Precision);
    impl CoefficientDomain for Arithmetic {
        type Scalar = C;
        type Solver = ();
        type Residue = ();
        fn zero(&self) -> C {
            self.0.zero()
        }
        fn integer(&self, value: i64) -> C {
            self.0.i(value)
        }
        fn add(&self, a: &C, b: &C) -> C {
            self.0.add(a, b)
        }
        fn sub(&self, a: &C, b: &C) -> C {
            self.0.sub(a, b)
        }
        fn mul(&self, a: &C, b: &C) -> C {
            self.0.mul(a, b)
        }
        fn neg(&self, a: &C) -> C {
            self.0.neg(a)
        }
        fn scale(&self, a: &C, n: i64, d: i64) -> C {
            self.0.scale(a, n, d)
        }
        fn evaluate(&self, _: &Atom) -> Result<C> {
            unimplemented!()
        }
        fn series(&self, _: &Atom, _: Symbol, _: usize) -> Result<Vec<C>> {
            unimplemented!()
        }
        fn near_resonance(&self, _: &Atom) -> Result<bool> {
            unimplemented!()
        }
        fn insignificant(&self, _: &C) -> bool {
            unimplemented!()
        }
        fn solver(&self, _: Vec<Vec<C>>, _: &[Vec<usize>], _: &RunContext) -> Result<()> {
            unimplemented!()
        }
        fn solve(&self, _: &(), _: &[C]) -> Result<Vec<C>> {
            unimplemented!()
        }
        fn residue(&self, _: &[Vec<C>], _: &[Vec<usize>]) {}
        fn shifted_solver(&self, _: &(), _: &C, _: &[Vec<usize>], _: &RunContext) -> Result<()> {
            unimplemented!()
        }
        fn solve_singular(&self, _: Vec<Vec<C>>, _: Vec<C>, _: &RunContext) -> Result<Vec<C>> {
            unimplemented!()
        }
    }

    fn entry(p: Precision, seed: &mut u64) -> C {
        *seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        let r = (*seed >> 33) as i64;
        match r % 6 {
            0 => p.zero(),
            1 => p.neg(&p.zero()),
            _ => p.scale(
                &p.complex(r % 97 - 48, (r / 97) % 89 - 44),
                1,
                2 * (r % 13) + 3,
            ),
        }
    }

    #[test]
    fn register_rows_match_the_generic_right_hand_side() {
        for bits in [64, 233, 1100] {
            let p = Precision { bits };
            let mut seed = u64::from(bits) + 7;
            let n = 5;
            let mut rows = Vec::new();
            for i in 0..n {
                let denominator = (0..4).map(|_| entry(p, &mut seed)).collect();
                // A sparse row: every third column is absent.
                let mut entries = Vec::new();
                for column in (0..n).filter(|column| (column + i) % 3 != 0) {
                    entries.push((column, (0..6).map(|_| entry(p, &mut seed)).collect()));
                }
                rows.push(RecurrenceRow {
                    denominator,
                    entries,
                });
            }
            // Earlier orders with one to three logarithms.
            let coefficients = (0..9)
                .map(|k| {
                    (0..1 + k % 3)
                        .map(|_| (0..n).map(|_| entry(p, &mut seed)).collect())
                        .collect::<Vec<Vec<C>>>()
                })
                .collect::<Vec<_>>();
            let exponent = p.scale(&p.complex(-3, 5), 1, 7);
            for k in 1..coefficients.len() {
                let logs = coefficients[..k].iter().map(Vec::len).max().unwrap();
                let expected = polynomial_rhs(
                    &Arithmetic(p),
                    &rows,
                    &coefficients[..k],
                    k,
                    &exponent,
                    n,
                    logs,
                );
                let actual = numerical_polynomial_rhs(
                    p,
                    rows.len(),
                    &sparse_rows(p, &rows),
                    &coefficients[..k],
                    k,
                    &exponent,
                    n,
                    logs,
                );
                assert_eq!(actual.len(), expected.len());
                for (a, e) in actual.iter().zip(&expected) {
                    crate::numeric::block_solve_tests::assert_identical(a, e);
                }
            }
        }
    }

    #[test]
    fn register_transformation_matches_the_generic_order() {
        for bits in [64, 233, 1100] {
            let p = Precision { bits };
            let mut seed = u64::from(bits) + 11;
            let n = 4;
            // Terms in row, column and shift order; several shifts per entry
            // and several columns per transformed entry.
            let mut terms = Vec::new();
            for i in 0..n {
                for j in 0..n {
                    for shift in -1..2i64 {
                        if (i + j + shift.unsigned_abs() as usize) % 3 != 1 {
                            terms.push((i, j, shift, entry(p, &mut seed)));
                        }
                    }
                }
            }
            let groups = transform_groups(&terms);
            assert!(groups.iter().any(|(_, _, members)| members.len() > 1));
            let (low, high) = (-1, 1);
            let orders = 7;
            let span = (high - low) as usize;
            let mut expected = vec![Vec::new(); orders + span];
            let mut actual = vec![Vec::new(); orders + span];
            for k in 0..orders {
                let logs = (0..1 + k % 3)
                    .map(|_| (0..n).map(|_| entry(p, &mut seed)).collect())
                    .collect::<Vec<Vec<C>>>();
                transform_order(&Arithmetic(p), &terms, low, n, &logs, &mut expected[k..]).unwrap();
                numerical_transform_order(p, &terms, &groups, low, n, &logs, &mut actual[k..]);
            }
            for (a, e) in actual.iter().zip(&expected) {
                assert_eq!(a.len(), e.len());
                for (a, e) in a.iter().zip(e) {
                    crate::numeric::block_solve_tests::assert_identical(a, e);
                }
            }
        }
    }
}
