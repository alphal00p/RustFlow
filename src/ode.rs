//! Rational linear differential systems and arbitrary-precision Taylor transport.
use crate::StepSizeStrategy;
use crate::local_coordinates::{LocalCoordinate, TaylorCoordinate};
use crate::{ComplexFloat as C, Error, FlowOptions, Precision, Progress, Result, RunContext};
use std::sync::Arc;
#[path = "ode/conditioning.rs"]
pub(crate) mod conditioning;
#[path = "ode/residual.rs"]
pub(crate) mod residual;
use conditioning::ConditioningChart;
#[path = "ode/integer_residual.rs"]
pub(crate) mod integer_residual;
#[path = "ode/pade.rs"]
pub mod pade;
#[cfg(feature = "native")]
#[path = "ode/recurrence.rs"]
mod recurrence;
#[path = "ode/source.rs"]
pub(crate) mod source;
use residual::{OrdinaryResidualChart, RationalResidualChart};
#[cfg(all(test, feature = "native"))]
#[path = "ode/chart_bench.rs"]
mod chart_bench;
#[cfg(all(test, feature = "native"))]
#[path = "ode/fixed_recurrence_tests.rs"]
mod fixed_recurrence_tests;
#[cfg(all(test, feature = "native"))]
#[path = "ode/fixed_adversarial_recurrence_tests.rs"]
mod fixed_adversarial_recurrence_tests;
#[path = "ode/compression.rs"]
mod compression;
#[path = "ode/fundamental.rs"]
pub(crate) mod fundamental;
#[path = "ode/prepared.rs"]
pub(crate) mod prepared;
#[path = "ode/step_prediction.rs"]
mod step_prediction;
#[path = "ode/transport_trace.rs"]
pub(crate) mod transport_trace;
#[cfg(feature = "native")]
#[path = "ode/transport_capture.rs"]
pub(crate) mod transport_capture;
pub use compression::{CompiledStateCompression, StateCompression};
#[cfg(test)]
#[path = "ode/compression_tests.rs"]
mod compression_tests;
use symbolica::domains::float::FloatField;
use symbolica::poly::univariate::UnivariatePolynomial;
use symbolica::prelude::*;

#[derive(Clone, Debug)]
pub struct DifferentialSystem {
    pub variable: Symbol,
    pub matrix: Vec<Vec<Atom>>,
}

#[derive(Clone, Debug)]
pub struct BoundaryData {
    pub point: C,
    pub values: Vec<C>,
}

#[derive(Clone, Debug, Default)]
pub struct FlowDiagnostics {
    /// Whole-chart fundamental proofs used for supplied boundary errors.
    pub fundamental_boundary_charts: usize,
    /// Why an optional fundamental proof retained scalar source-error handling.
    pub fundamental_boundary_fallback: Option<String>,
    /// Scalar accuracy rejection which triggered an automatic stronger proof.
    pub fundamental_boundary_retry: Option<String>,
    pub pade_trials: usize,
    pub pade_steps: usize,
    pub pade_fallbacks: usize,
    pub last_pade_fallback: Option<String>,
    /// Committed continuation segments.
    pub steps: usize,
    /// Trials that failed an acceptance check.
    pub rejected_steps: usize,
    /// Physical step proposals checked; the authoritative proposal budget.
    /// A Padé failure may additionally check Taylor at the same proposal.
    /// On success this equals steps + rejected_steps + superseded_successes.
    pub predicate_evaluations: usize,
    /// Successful trials replaced by a larger successful trial in the same chart.
    pub superseded_successes: usize,
    pub working_bits: u32,
    pub expansion_order: usize,
    /// Minimum checked endpoint arithmetic-conditioning tolerance along this
    /// run (mixed decimal scale). This is not a full forward-error certificate.
    pub conditioning_digits: Option<u32>,
}

#[derive(Clone, Debug)]
pub struct FlowResult {
    pub point: C,
    pub values: Vec<C>,
    pub diagnostics: FlowDiagnostics,
}

#[derive(Clone, Debug)]
pub(crate) struct NumericRational {
    pub numerator: Vec<C>,
    pub denominator: Vec<C>,
}

/// Native coefficient extraction shared by fixed-precision and exact source compilation.
pub(crate) fn polynomial_coefficient_terms(
    a: &Atom,
    variable: Symbol,
) -> Result<Vec<(usize, Atom)>> {
    let x = Atom::var(variable);
    let mut terms = Vec::new();
    for (monomial, coefficient) in
        crate::coefficient::exact_coefficient_list(a, std::slice::from_ref(&x))?
    {
        if coefficient.contains_symbol(variable) {
            return Err(Error::InvalidInput("non-polynomial coefficient".into()));
        }
        let degree = if monomial.is_one() {
            0
        } else if monomial == x {
            1
        } else if let AtomView::Pow(power) = monomial.as_view() {
            let (base, exponent) = power.get_base_exp();
            if base != x.as_view() {
                return Err(Error::InvalidInput("non-polynomial coefficient".into()));
            }
            exponent
                .to_string()
                .parse::<usize>()
                .map_err(|_| Error::InvalidInput("noninteger polynomial power".into()))?
        } else {
            return Err(Error::InvalidInput(format!(
                "non-polynomial monomial {monomial}"
            )));
        };
        if degree > 100_000 {
            return Err(Error::Limit("polynomial degree exceeds 100000".into()));
        }
        terms.push((degree, coefficient));
    }
    Ok(terms)
}

pub(crate) fn polynomial_coefficients(
    a: &Atom,
    variable: Symbol,
    p: Precision,
    values: &ahash::HashMap<Atom, C>,
) -> Result<Vec<C>> {
    let mut result = vec![p.zero()];
    for (degree, coefficient) in polynomial_coefficient_terms(a, variable)? {
        result.resize(result.len().max(degree + 1), p.zero());
        result[degree] = p.add(&result[degree], &p.eval(&coefficient, values)?);
    }
    while result.len() > 1 && result.last() == Some(&p.zero()) {
        result.pop();
    }
    Ok(result)
}

pub(crate) fn shift_polynomial(
    p: Precision,
    coefficients: &[C],
    center: &C,
    order: usize,
) -> Vec<C> {
    #[cfg(feature = "native")]
    {
        // The same Horner operations, reusing MPFR registers.
        use crate::numeric::kernel::{Kernel, Raw};
        let mut kernel = Kernel::new(p);
        let mut out = (0..=order).map(|_| Raw::zero(p)).collect::<Vec<_>>();
        for a in coefficients.iter().rev() {
            for k in (1..=order).rev() {
                let (lower, higher) = out.split_at_mut(k);
                kernel.horner(&mut higher[0], center, &lower[k - 1]);
            }
            kernel.horner(&mut out[0], center, a);
        }
        out.into_iter().map(Raw::into_complex).collect()
    }
    #[cfg(not(feature = "native"))]
    shift_polynomial_reference(p, coefficients, center, order)
}

#[cfg(any(not(feature = "native"), test))]
pub(crate) fn shift_polynomial_reference(
    p: Precision,
    coefficients: &[C],
    center: &C,
    order: usize,
) -> Vec<C> {
    let mut out = vec![p.zero(); order + 1];
    for a in coefficients.iter().rev() {
        for k in (1..=order).rev() {
            out[k] = p.add(&p.mul(&out[k], center), &out[k - 1]);
        }
        out[0] = p.add(&p.mul(&out[0], center), a);
    }
    out
}

pub(crate) fn quotient_series(
    p: Precision,
    numerator: &[C],
    denominator: &[C],
    order: usize,
) -> Result<Vec<C>> {
    if denominator.is_empty() || denominator[0] == p.zero() {
        return Err(Error::Numerical("expansion center is a pole".into()));
    }
    let mut out = vec![p.zero(); order + 1];
    for n in 0..=order {
        let mut v = numerator.get(n).cloned().unwrap_or_else(|| p.zero());
        for j in 1..=n.min(denominator.len() - 1) {
            v = p.sub(&v, &p.mul(&denominator[j], &out[n - j]));
        }
        out[n] = p.div(&v, &denominator[0]);
    }
    Ok(out)
}

pub(crate) fn polynomial_roots(
    p: Precision,
    coefficients: &[C],
    variable: Symbol,
) -> Result<Vec<C>> {
    let degree = coefficients.len() - 1;
    if degree == 1 {
        return Ok(vec![p.neg(&p.div(&coefficients[0], &coefficients[1]))]);
    }
    // Fujiwara's bound, rounded upward to a power of two. With x = scale*z,
    // every root lies in the unit disk and the monic coefficients stay bounded.
    // Symbolica's Aberth solver uses an absolute polynomial residual; passing
    // raw integer coefficients can make its stopping tolerance unattainable.
    let leading = &coefficients[degree];
    let mut exponent = None;
    for (i, coefficient) in coefficients[..degree].iter().enumerate() {
        let magnitude = p.norm(&p.div(coefficient, leading));
        if !magnitude.is_finite() {
            return Err(Error::Numerical("nonfinite pole polynomial".into()));
        }
        if let Some(e) = magnitude.as_raw().get_exp() {
            let n = (degree - i) as i64;
            let bound = (i64::from(e) + n - 1).div_euclid(n) + 1;
            exponent = Some(exponent.map_or(bound, |old: i64| old.max(bound)));
        }
    }
    let scale = p.powi(&p.i(2), exponent.unwrap_or(0));
    if !p.finite(&scale) || scale == p.zero() {
        return Err(Error::Numerical(
            "pole scaling exceeds numerical range".into(),
        ));
    }
    let mut scaled = coefficients
        .iter()
        .enumerate()
        .map(|(i, c)| p.div(&p.div(c, leading), &p.powi(&scale, (degree - i) as i64)))
        .collect::<Vec<_>>();
    scaled[degree] = p.i(1);
    let poly = UnivariatePolynomial::from_coefficients(
        &FloatField::from_rep(p.zero()),
        scaled.clone(),
        Arc::new(PolyVariable::Symbol(variable)),
    );
    let roots = poly.roots(1000, &p.tolerance(p.bits / 4)).map_err(|_| {
        Error::Numerical(format!(
            "degree-{degree} scaled pole root finding did not converge"
        ))
    })?;
    if roots.len() != degree || roots.iter().any(|root| !p.finite(root)) {
        return Err(Error::Numerical("incomplete pole root set".into()));
    }
    // Verify Newton corrections as well as the polynomial reconstructed from
    // all roots. A small residual alone is weak near clustered roots.
    let tolerance = p.tolerance(p.bits / 5);
    let mut reconstructed = vec![p.i(1)];
    for (i, root) in roots.iter().enumerate() {
        let mut value = p.i(1);
        let mut derivative = p.zero();
        for coefficient in scaled[..degree].iter().rev() {
            derivative = p.add(&p.mul(&derivative, root), &value);
            value = p.add(&p.mul(&value, root), coefficient);
        }
        if derivative == p.zero()
            || p.norm(&p.div(&value, &derivative)) > tolerance
            || roots[..i]
                .iter()
                .any(|other| p.norm(&p.sub(root, other)) <= tolerance)
        {
            return Err(Error::Numerical(
                "unresolved or ill-conditioned pole roots".into(),
            ));
        }
        let mut next = vec![p.zero(); reconstructed.len() + 1];
        for (j, coefficient) in reconstructed.iter().enumerate() {
            next[j] = p.sub(&next[j], &p.mul(root, coefficient));
            next[j + 1] = p.add(&next[j + 1], coefficient);
        }
        reconstructed = next;
    }
    if reconstructed
        .iter()
        .zip(&scaled)
        .any(|(a, b)| p.norm(&p.sub(a, b)) > tolerance)
    {
        return Err(Error::Numerical(
            "pole roots fail polynomial reconstruction".into(),
        ));
    }
    Ok(roots.iter().map(|root| p.mul(root, &scale)).collect())
}

fn retain_distinct_pole(p: Precision, poles: &mut Vec<C>, root: C) {
    if !poles.iter().any(|v| {
        let a = p.norm(v);
        let b = p.norm(&root);
        let scale = if a < b { a } else { b };
        p.norm(&p.sub(v, &root)) <= p.tolerance(p.bits / 5) * scale
    }) {
        poles.push(root);
    }
}

impl NumericRational {
    pub(crate) fn series(&self, p: Precision, center: &C, order: usize) -> Result<Vec<C>> {
        quotient_series(
            p,
            &shift_polynomial(p, &self.numerator, center, order),
            &shift_polynomial(p, &self.denominator, center, order),
            order,
        )
    }
}

type ExactPolynomial = MultivariatePolynomial<IntegerRing, u16>;
type DenominatorFactors = Arc<Vec<(ExactPolynomial, usize)>>;

/// Factor each exact denominator once, retaining content and multiplicities.
/// The pole scan and the directed disk enclosure share this certificate.
fn denominator_factors(
    denominator: &ExactPolynomial,
    cache: &mut ahash::HashMap<ExactPolynomial, DenominatorFactors>,
) -> Result<DenominatorFactors> {
    if let Some(factors) = cache.get(denominator) {
        return Ok(factors.clone());
    }
    let factors = denominator.factor();
    let mut product = denominator.one();
    for (factor, multiplicity) in &factors {
        if *multiplicity == 0
            || factor.variables().iter().enumerate().any(|(i, _)| {
                usize::from(factor.degree(i))
                    .checked_mul(*multiplicity)
                    .is_none_or(|d| d > usize::from(u16::MAX))
            })
        {
            return Err(Error::Limit("denominator factor degree overflow".into()));
        }
        product = multiply_polynomials(&product, &factor.pow(*multiplicity))?;
    }
    if product != *denominator {
        return Err(Error::Numerical(
            "exact denominator factor reconstruction failed".into(),
        ));
    }
    let factors = Arc::new(factors);
    cache.insert(denominator.clone(), factors.clone());
    Ok(factors)
}

fn multiply_polynomials(a: &ExactPolynomial, b: &ExactPolynomial) -> Result<ExactPolynomial> {
    for (i, variable) in a.variables().iter().enumerate() {
        if let Some(j) = b.variables().iter().position(|v| v == variable)
            && a.degree(i).checked_add(b.degree(j)).is_none()
        {
            return Err(Error::Limit(
                "cleared differential polynomial degree overflow".into(),
            ));
        }
    }
    Ok(a * b)
}

/// A row of D(x) y'(x) = A(x) y(x), with an exact common denominator
/// cleared before numerical specialization. Structural zero entries are absent.
#[derive(Clone, Debug)]
pub(crate) struct PolynomialRow {
    pub(crate) denominator: Vec<C>,
    pub(crate) entries: Vec<(usize, Vec<C>)>,
}

struct NormalizedTaylorRow {
    polynomials: PolynomialRow,
    #[cfg(feature = "native")]
    divisor: C,
}

struct TaylorRecurrence {
    coefficients: Vec<Vec<C>>,
    #[cfg(feature = "native")]
    derivative: Vec<Vec<C>>,
    #[cfg(feature = "native")]
    rows: Vec<NormalizedTaylorRow>,
}

#[derive(Clone, Debug)]
struct ExactRows {
    variable: Symbol,
    rows: Vec<Vec<Atom>>,
    values: ahash::HashMap<Atom, C>,
}

#[derive(Clone, Debug)]
pub struct CompiledSystem {
    source: Arc<ExactRows>,
    pub(crate) p: Precision,
    pub(crate) matrix: Vec<Vec<NumericRational>>,
    pub poles: Vec<C>,
    /// The leading `source_poles` entries of `poles` are the roots of the
    /// exactly cancelled denominators of the connection, its only possible
    /// singular points. Entries after them are roots of declared nonzero
    /// domains added by [`Self::exclude_polynomials`], at which the
    /// connection is analytic.
    pub(crate) source_poles: usize,
    pub(crate) pole_polynomials: Vec<Atom>,
    pub(crate) polynomial_rows: Vec<PolynomialRow>,
    pub(crate) exact_source_rows: Vec<source::ExactPolynomialRow>,
}

#[cfg(feature = "native")]
impl CompiledSystem {
    /// The exact rows of this system as a patch-kernel system: the solver's
    /// planned-path FIXED-PRECISION transport ([`crate::patch_kernel`]), next to
    /// this type's adaptive certified transport ([`CompiledSystem::transport`]).
    pub fn patch_kernel_system(&self) -> Result<crate::patch_kernel::RationalSystem> {
        if !self.source.values.is_empty() {
            return Err(Error::Unsupported(
                "patch kernel: rows with numerically valued parameters are not exact".into(),
            ));
        }
        crate::patch_kernel::RationalSystem::from_matrix_atoms(
            &self.source.rows,
            self.source.variable,
        )
    }
}

impl DifferentialSystem {
    /// Change basis using old_y = transformation * new_y, preserving the
    /// derivative term: B = T^-1 A T - T^-1 dT/dx.
    pub fn change_basis(&self, transformation: &[Vec<Atom>]) -> Result<Self> {
        self.validate()?;
        if transformation.len() != self.matrix.len()
            || transformation.iter().any(|r| r.len() != self.matrix.len())
        {
            return Err(Error::InvalidInput(
                "basis transformation dimensions".into(),
            ));
        }
        if let Some(matrix) =
            crate::algebra::rational_change_basis(&self.matrix, transformation, self.variable)
        {
            return Ok(Self {
                variable: self.variable,
                matrix: matrix?,
            });
        }
        self.change_basis_on_atoms(transformation)
    }

    /// [`Self::change_basis`] with every operation on normalized atoms.
    pub(crate) fn change_basis_on_atoms(&self, transformation: &[Vec<Atom>]) -> Result<Self> {
        let inverse = crate::algebra::inverse(transformation)?;
        let mut product = crate::algebra::matmul(&self.matrix, transformation);
        for (i, row) in product.iter_mut().enumerate() {
            for (j, a) in row.iter_mut().enumerate() {
                *a = (&*a - transformation[i][j].derivative(self.variable))
                    .together()
                    .cancel();
            }
        }
        Ok(Self {
            variable: self.variable,
            matrix: crate::algebra::matmul(&inverse, &product),
        })
    }
    pub fn validate(&self) -> Result<()> {
        validate_ode_variable(self.variable)?;
        let n = self.matrix.len();
        if n == 0 || self.matrix.iter().any(|r| r.len() != n) {
            return Err(Error::InvalidInput(
                "nonempty square differential matrix required".into(),
            ));
        }
        Ok(())
    }
    pub fn compile(
        &self,
        p: Precision,
        values: &ahash::HashMap<Atom, C>,
    ) -> Result<CompiledSystem> {
        self.validate()?;
        compile_rows(self.variable, &self.matrix, p, values)
    }
    /// Strongly connected blocks in dependency order, independent of input ordering.
    pub fn blocks(&self) -> Result<Vec<Vec<usize>>> {
        self.validate()?;
        use linnet::half_edge::{
            HedgeGraph, algorithms::DirectionBasis, builder::HedgeGraphBuilder,
        };
        let mut builder = HedgeGraphBuilder::<(), usize>::new();
        let nodes = (0..self.matrix.len())
            .map(|i| builder.add_node(i))
            .collect::<Vec<_>>();
        for (i, row) in self.matrix.iter().enumerate() {
            for (j, coefficient) in row.iter().enumerate() {
                if i != j && !coefficient.is_zero() {
                    builder.add_edge(nodes[i], nodes[j], (), true);
                }
            }
        }
        let graph: HedgeGraph<(), usize> = builder.build();
        Ok(graph
            .strongly_connected_components(DirectionBasis::Underlying)
            .into_iter()
            .map(|component| component.into_iter().map(|node| node.0).collect())
            .collect())
    }
}

fn validate_ode_variable(variable: Symbol) -> Result<()> {
    if variable == crate::family::imaginary_parameter() {
        return Err(Error::InvalidInput(
            "the reserved imaginary-unit symbol cannot be an ODE variable".into(),
        ));
    }
    Ok(())
}

/// Compile possibly rectangular rational rows. Column indices remain sparse in
/// the cleared polynomial representation, allowing shared epsilon-order rows.
pub(crate) fn compile_rows(
    variable: Symbol,
    rows: &[Vec<Atom>],
    p: Precision,
    values: &ahash::HashMap<Atom, C>,
) -> Result<CompiledSystem> {
    let context = RunContext::default();
    prepared::PreparedRows::new(variable, rows, &context)?.compile(p, values, &context)
}

impl CompiledSystem {
    /// Retain declared nonzero polynomial domains, even when the differential
    /// matrix is regular there. Their roots follow the singular points in
    /// `poles` (`singular_points`, then `guard_roots`); the exact polynomials
    /// survive local-coordinate recompilation.
    ///
    /// A root at which the connection is analytic is not a singular point of
    /// any solution: `y' = A y` holds on a punctured disk around it and
    /// continues by analyticity, so identity-coordinate Taylor charts are
    /// bounded by the singular points alone. Every root still restricts
    /// [`Self::plan_path`], endpoint placement, the outer infinity start and
    /// mapped coordinates, so the planned contour and its homotopy class are
    /// unchanged. A guard root that is also a root of an exactly cancelled
    /// denominator is a singular point and is not repeated.
    ///
    /// Supply the exact polynomial factors before canceling their assumptions
    /// from a reduction or change of basis. Other symbols must already have
    /// values in this compiled system. An identically zero or numerically
    /// unresolved guard is rejected. This preserves the supplied domain; it
    /// does not recover discarded factors or choose a physical branch.
    pub fn exclude_polynomials(&mut self, guards: &[Atom]) -> Result<()> {
        if guards.is_empty() {
            return Ok(());
        }
        let guard_rows = guards
            .iter()
            .map(|g| {
                if g.is_zero() {
                    return Err(Error::InvalidInput(
                        "continuation chart violates a declared nonzero domain".into(),
                    ));
                }
                Ok(vec![Atom::num(1) / g])
            })
            .collect::<Result<Vec<_>>>()?;
        let exclusions = compile_rows(
            self.source.variable,
            &guard_rows,
            self.p,
            &self.source.values,
        )?;
        for root in exclusions.poles {
            retain_distinct_pole(self.p, &mut self.poles, root);
        }
        self.pole_polynomials.extend(exclusions.pole_polynomials);
        Ok(())
    }

    /// Recompile the retained exact source in the local coordinate. Original
    /// source domains and the map denominator survive Jacobian cancellation.
    pub(crate) fn in_coordinate(&self, coordinate: &TaylorCoordinate) -> Result<Self> {
        let source = &self.source;
        let (rows, mut guards) = coordinate.pullback_rows(source.variable, &source.rows)?;
        let replacements = std::collections::BTreeMap::from([(
            Atom::var(source.variable),
            coordinate.expression(source.variable)?,
        )]);
        guards.extend(self.pole_polynomials.iter().map(|g| {
            crate::family::substitute(g, &replacements)
                .together()
                .cancel()
        }));
        let mut compiled = compile_rows(source.variable, &rows, self.p, &source.values)?;
        compiled.exclude_polynomials(&guards)?;
        Ok(compiled)
    }
    /// A real radius strictly inside the local convergence disk around an
    /// endpoint, excluding only a pole exactly at that endpoint.
    pub fn endpoint_radius(&self, endpoint: &C) -> Float {
        let p = self.p;
        self.poles
            .iter()
            .map(|pole| p.norm(&p.sub(pole, endpoint)))
            .filter(|r| *r > p.real(0))
            .fold(p.real(1), |a, b| if a < b { a } else { b })
            / 8
    }
    pub fn dimension(&self) -> usize {
        self.matrix.len()
    }
    /// The singular points of the connection: the roots of its exactly
    /// cancelled denominators, without the roots of declared nonzero domains.
    pub(crate) fn singular_points(&self) -> &[C] {
        &self.poles[..self.source_poles]
    }
    /// Roots of declared nonzero domains that are not singular points.
    pub(crate) fn guard_roots(&self) -> &[C] {
        &self.poles[self.source_poles..]
    }
    pub(crate) fn taylor(&self, center: &C, values: &[C], order: usize) -> Result<Vec<Vec<C>>> {
        self.taylor_channels(center, values, order, 1)
    }

    pub(crate) fn taylor_workspace_bytes(&self, order: usize, channels: usize) -> u128 {
        let degree = self
            .polynomial_rows
            .iter()
            .flat_map(|row| {
                std::iter::once(row.denominator.len()).chain(
                    row.entries
                        .iter()
                        .map(|(_, coefficients)| coefficients.len()),
                )
            })
            .max()
            .unwrap_or(1)
            .saturating_sub(1);
        // y/y', directed residual polynomials and their derivatives, temporary
        // native polynomial products, and conditioning balls coexist during
        // chart construction. Keep the full source polynomial degree: sparse
        // high powers must not bypass either the defect or memory checks.
        (order as u128 + degree as u128 + 2)
            .saturating_mul(self.dimension() as u128)
            .saturating_mul(channels as u128)
            .saturating_mul(12)
            .saturating_mul(crate::series_limits::complex_bytes(self.p))
    }

    /// The working set a transport of this system with `options` admits:
    /// the Taylor workspace of a chart at its order and, where its charts
    /// take the recurrence certificate ([`certifies_charts`]), the storage
    /// of that certificate ([`Self::certificate_bytes`]; zero where its
    /// limits refuse it, and the chart builds the complete residual, which
    /// the workspace covers). The certificate's storage was capped at
    /// 64 MiB outside every memory budget; it is now held within the fit's
    /// budget by the transport's admission, which decides only when the
    /// transport runs, never which charts it certifies.
    pub(crate) fn transport_workspace_bytes(&self, options: &FlowOptions) -> u128 {
        let order = options.series_order;
        let workspace = self.taylor_workspace_bytes(order, 1);
        #[cfg(feature = "native")]
        if certifies_charts(options) {
            return workspace.saturating_add(self.certificate_bytes(order) as u128);
        }
        workspace
    }

    /// The storage of the recurrence certificate of a chart of this system
    /// at `order` (`recurrence::certificate_bytes`). Every chart normalizes
    /// the same rows, each polynomial truncated to `order` coefficients as
    /// [`Self::normalized_rows`] truncates it, so every chart prices this.
    #[cfg(feature = "native")]
    pub(crate) fn certificate_bytes(&self, order: usize) -> usize {
        let truncated = |len: usize| len.saturating_sub(1).min(order.saturating_sub(1)) + 1;
        recurrence::certificate_bytes(
            self.p,
            &self.exact_source_rows,
            order,
            self.polynomial_rows.iter().map(|row| {
                truncated(row.denominator.len())
                    + row.entries.iter().map(|(_, a)| truncated(a.len())).sum::<usize>()
            }),
        )
    }

    /// Shared finite-polynomial recurrence for ordinary and epsilon-series
    /// transport. A column `shift * n + component` couples channel `e` to
    /// `e - shift`; ordinary transport has one channel and zero shifts.
    /// Translate each row once and retain the sparse coefficient hierarchy,
    /// without constructing a dense augmented differential system.
    pub(crate) fn taylor_channels(
        &self,
        center: &C,
        values: &[C],
        order: usize,
        channels: usize,
    ) -> Result<Vec<Vec<C>>> {
        Ok(self
            .taylor_recurrence(center, values, order, channels)?
            .coefficients)
    }

    /// Translate every row to `center` and normalize it by its constant
    /// denominator coefficient, keeping that divisor.
    fn normalized_rows(&self, center: &C, order: usize) -> Result<Vec<NormalizedTaylorRow>> {
        let p = self.p;
        let zero = p.zero();
        // Translate only the finite polynomial degrees needed at this order;
        // no rational matrix entry is expanded into an order-long power series.
        self.polynomial_rows
            .iter()
            .map(|row| {
                let mut denominator = shift_polynomial(
                    p,
                    &row.denominator,
                    center,
                    (row.denominator.len() - 1).min(order.saturating_sub(1)),
                );
                if denominator[0] == zero {
                    return Err(Error::Numerical("expansion center is a pole".into()));
                }
                let divisor = denominator[0].clone();
                for c in &mut denominator {
                    *c = p.div(c, &divisor);
                }
                let entries = row
                    .entries
                    .iter()
                    .map(|(j, coefficients)| {
                        let mut shifted = shift_polynomial(
                            p,
                            coefficients,
                            center,
                            (coefficients.len() - 1).min(order.saturating_sub(1)),
                        );
                        for c in &mut shifted {
                            *c = p.div(c, &divisor);
                        }
                        (*j, shifted)
                    })
                    .collect::<Vec<_>>();
                Ok(NormalizedTaylorRow {
                    polynomials: PolynomialRow {
                        denominator,
                        entries,
                    },
                    #[cfg(feature = "native")]
                    divisor,
                })
            })
            .collect::<Result<Vec<_>>>()
    }

    fn taylor_recurrence(
        &self,
        center: &C,
        values: &[C],
        order: usize,
        channels: usize,
    ) -> Result<TaylorRecurrence> {
        #[cfg(test)]
        let fixed_width = !FORCE_MPFR_RECURRENCE.with(std::cell::Cell::get);
        #[cfg(not(test))]
        let fixed_width = true;
        self.taylor_recurrence_with(center, values, order, channels, fixed_width)
    }

    /// [`Self::taylor_recurrence`], generated in fixed-width arithmetic where
    /// `fixed_width` and that applies, otherwise by the MPFR kernel.
    fn taylor_recurrence_with(
        &self,
        center: &C,
        values: &[C],
        order: usize,
        channels: usize,
        fixed_width: bool,
    ) -> Result<TaylorRecurrence> {
        let p = self.p;
        let n = self.dimension();
        let size = n
            .checked_mul(channels)
            .ok_or_else(|| Error::Limit("series channel dimension overflow".into()))?;
        if channels == 0 || values.len() != size {
            return Err(Error::InvalidInput("boundary channel dimensions".into()));
        }
        crate::series_limits::admit_bytes(
            order,
            self.taylor_workspace_bytes(order, channels),
            "rational Taylor chart",
        )?;
        let zero = p.zero();
        let rows = self.normalized_rows(center, order)?;
        #[cfg(feature = "native")]
        if fixed_width {
            if let Some((coefficients, derivative)) =
                fixed_recurrence(p, &rows, n, channels, order, values)
            {
                crate::path_ledger::count(crate::path_ledger::Path::TaylorFixed);
                return Ok(TaylorRecurrence {
                    coefficients,
                    derivative,
                    rows,
                });
            }
            let limbs = (p.bits as usize).div_ceil(64);
            crate::path_ledger::count(
                if (2..=crate::numeric::fixed::MAX_LIMBS).contains(&limbs) {
                    crate::path_ledger::Path::TaylorMpfrRange
                } else {
                    crate::path_ledger::Path::TaylorMpfrWidth
                },
            );
        }
        let mut y = vec![vec![zero.clone(); size]; order + 1];
        // Store y' coefficients as well as y. Then the denominator convolution
        // does not repeatedly multiply y_k by its integer derivative weight.
        let mut derivative = vec![vec![zero.clone(); size]; order];
        y[0] = values.to_vec();
        #[cfg(feature = "native")]
        {
            recurrence_kernel(p, &rows, n, channels, order, &mut y, &mut derivative);
        }
        #[cfg(not(feature = "native"))]
        // With D_0 normalized to one, match each channel of D y' = A y.
        for k in 0..order {
            for e in 0..channels {
                for (i, row) in rows.iter().enumerate() {
                    let row = &row.polynomials;
                    let index = e * n + i;
                    let mut sum = zero.clone();
                    for (column, coefficients) in &row.entries {
                        let shift = column / n;
                        if shift > e {
                            continue;
                        }
                        let source = (e - shift) * n + column % n;
                        for (l, coefficient) in coefficients.iter().enumerate().take(k + 1) {
                            if *coefficient != zero {
                                sum = p.add(&sum, &p.mul(coefficient, &y[k - l][source]));
                            }
                        }
                    }
                    for (l, coefficient) in row.denominator.iter().enumerate().skip(1).take(k) {
                        if *coefficient != zero {
                            sum = p.sub(&sum, &p.mul(coefficient, &derivative[k - l][index]));
                        }
                    }
                    derivative[k][index] = sum;
                    y[k + 1][index] = p.scale(&derivative[k][index], 1, (k + 1) as i64);
                }
            }
        }
        Ok(TaylorRecurrence {
            coefficients: y,
            #[cfg(feature = "native")]
            derivative,
            #[cfg(feature = "native")]
            rows,
        })
    }
    /// The allocating reference for the native recurrence kernel.
    #[cfg(all(test, feature = "native"))]
    pub(crate) fn taylor_recurrence_reference(
        &self,
        center: &C,
        values: &[C],
        order: usize,
        channels: usize,
    ) -> Result<(Vec<Vec<C>>, Vec<Vec<C>>)> {
        let p = self.p;
        let n = self.dimension();
        let size = n * channels;
        let zero = p.zero();
        let rows = self
            .polynomial_rows
            .iter()
            .map(|row| {
                let mut denominator = shift_polynomial_reference(
                    p,
                    &row.denominator,
                    center,
                    (row.denominator.len() - 1).min(order.saturating_sub(1)),
                );
                if denominator[0] == zero {
                    return Err(Error::Numerical("expansion center is a pole".into()));
                }
                let divisor = denominator[0].clone();
                for c in &mut denominator {
                    *c = p.div(c, &divisor);
                }
                let entries = row
                    .entries
                    .iter()
                    .map(|(j, coefficients)| {
                        let mut shifted = shift_polynomial_reference(
                            p,
                            coefficients,
                            center,
                            (coefficients.len() - 1).min(order.saturating_sub(1)),
                        );
                        for c in &mut shifted {
                            *c = p.div(c, &divisor);
                        }
                        (*j, shifted)
                    })
                    .collect::<Vec<_>>();
                Ok(PolynomialRow {
                    denominator,
                    entries,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let mut y = vec![vec![p.zero(); size]; order + 1];
        let mut derivative = vec![vec![p.zero(); size]; order];
        y[0] = values.to_vec();
        for k in 0..order {
            for e in 0..channels {
                for (i, row) in rows.iter().enumerate() {
                    let index = e * n + i;
                    let mut sum = zero.clone();
                    for (column, coefficients) in &row.entries {
                        let shift = column / n;
                        if shift > e {
                            continue;
                        }
                        let source = (e - shift) * n + column % n;
                        for (l, coefficient) in coefficients.iter().enumerate().take(k + 1) {
                            if *coefficient != zero {
                                sum = p.add(&sum, &p.mul(coefficient, &y[k - l][source]));
                            }
                        }
                    }
                    for (l, coefficient) in row.denominator.iter().enumerate().skip(1).take(k) {
                        if *coefficient != zero {
                            sum = p.sub(&sum, &p.mul(coefficient, &derivative[k - l][index]));
                        }
                    }
                    derivative[k][index] = sum;
                    let d = (k + 1) as i64;
                    y[k + 1][index] = if p.finite(&derivative[k][index]) {
                        p.div(&derivative[k][index], &p.i(d))
                    } else {
                        p.div(&p.mul(&derivative[k][index], &p.i(1)), &p.i(d))
                    };
                }
            }
        }
        Ok((y, derivative))
    }

    /// Plan a polygonal contour around disjoint pole disks. `side` is +1
    /// for a counterclockwise detour relative to the segment, or -1 for the
    /// opposite side. The choice fixes the continuation homotopy.
    pub fn plan_path(&self, start: &C, end: &C, side: i64) -> Result<Vec<C>> {
        plan_path(self.p, &self.poles, start, end, side)
    }

    pub fn transport(
        &self,
        boundary: &BoundaryData,
        waypoints: &[C],
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<FlowResult> {
        transport_series(self, boundary, waypoints, options, context, None)
    }
}

#[cfg(test)]
thread_local! {
    /// Benchmarks compare the generators by forcing the MPFR kernel.
    pub(crate) static FORCE_MPFR_RECURRENCE: std::cell::Cell<bool> =
        const { std::cell::Cell::new(false) };
    /// Benchmarks compare the step proposals by skipping the certificate's.
    pub(crate) static SKIP_CERTIFIED_PROPOSAL: std::cell::Cell<bool> =
        const { std::cell::Cell::new(false) };
    /// Benchmarks and tests compare the Taylor evaluations by forcing the
    /// MPFR kernel.
    pub(crate) static FORCE_MPFR_HORNER: std::cell::Cell<bool> =
        const { std::cell::Cell::new(false) };
}

/// `Σ_k c_k h^k` (with `derivative`, `Σ_{k >= 1} k c_k h^(k-1)`) of every
/// component of `coefficients` (indexed by power and component) by Horner's
/// rule in fixed-width arithmetic ([`crate::numeric::fixed`]), or `None` when
/// it does not apply: a width outside 2 to 16 limbs, a nonfinite value, a
/// coefficient or point wider than the working limbs, an exponent outside
/// the fixed kernel's guard, or a result outside MPFR's exponent range.
///
/// Each step `s <- s h + c` (or `s h + k c`, with the exact integer `k`)
/// sums its three real products per part (two of `s h`, and `c` or `k c`) in
/// one register and rounds once to nearest at the working precision, where
/// the MPFR kernel rounds the product and then the sum: its error is at most
/// `(L + 1) 3 ulp + u |s'|` per part (see the module), no more than the
/// kernel's. The sum is within `2 (N + 1) u Σ |c_k|₁ |h|₁^k` of the exact one
/// for `N + 1` terms, up to the register errors.
///
/// A part whose sum is exactly zero comes back as +0, where the MPFR kernel
/// may give -0 (from `(-0) + (-0)` or a product with a negative factor).
/// The values and derivatives are only read through their magnitudes and
/// differences, never through the sign of a zero.
#[cfg(feature = "native")]
fn fixed_taylor(p: Precision, coefficients: &[Vec<C>], h: &C, derivative: bool) -> Option<Vec<C>> {
    #[cfg(test)]
    if FORCE_MPFR_HORNER.with(std::cell::Cell::get) {
        return None;
    }
    let limbs = (p.bits as usize).div_ceil(64);
    macro_rules! widths {
        ($($l:literal => $a:literal),*) => {
            match limbs {
                $($l => fixed_taylor_width::<$l, $a>(p.bits, coefficients, h, derivative),)*
                _ => None,
            }
        };
    }
    let out = widths!(2 => 4, 3 => 5, 4 => 6, 5 => 7, 6 => 8, 7 => 9, 8 => 10, 9 => 11, 10 => 12,
        11 => 13, 12 => 14, 13 => 15, 14 => 16, 15 => 17, 16 => 18);
    crate::path_ledger::count(if out.is_some() {
        crate::path_ledger::Path::HornerFixed
    } else {
        crate::path_ledger::Path::HornerMpfr
    });
    out
}

/// [`fixed_taylor`] at `L` limbs, with accumulators of `A = L + 2` limbs.
#[cfg(feature = "native")]
fn fixed_taylor_width<const L: usize, const A: usize>(
    bits: u32,
    coefficients: &[Vec<C>],
    h: &C,
    derivative: bool,
) -> Option<Vec<C>> {
    use crate::numeric::fixed::{Complex, ComplexAcc, MAX_OPERAND_EXPONENT, Real};
    let guarded = |z: &Complex<L>| {
        [&z.re, &z.im]
            .into_iter()
            .all(|x| x.is_zero() || x.e.unsigned_abs() <= MAX_OPERAND_EXPONENT as u64)
    };
    let convert =
        |z: &C| Complex::<L>::from_mpfr(z.re.as_raw(), z.im.as_raw()).filter(|z| guarded(z));
    let point = convert(h)?;
    let n = coefficients.first()?.len();
    let first = usize::from(derivative);
    let mut out = Vec::with_capacity(n);
    let mut acc = ComplexAcc::<A>::default();
    for i in 0..n {
        let mut sum = Complex::<L>::ZERO;
        for (k, row) in coefficients.iter().enumerate().skip(first).rev() {
            // Index like the MPFR loop: a short row panics, never truncates.
            let c = convert(&row[i])?;
            acc.clear();
            acc.mul_add(&sum, &point, false);
            if derivative {
                // `k = (k 2^z / 2^64) 2^(64 - z)` exactly, `z` its leading zeros.
                let zeros = (k as u64).leading_zeros();
                let mut m = [0u64; L];
                m[L - 1] = (k as u64) << zeros;
                let k = Real::<L> {
                    m,
                    e: 64 - i64::from(zeros),
                    neg: 0,
                };
                acc.re.add_product(&c.re, &k, false);
                acc.im.add_product(&c.im, &k, false);
            } else {
                acc.re.add_real(&c.re, false);
                acc.im.add_real(&c.im, false);
            }
            sum = acc.round(bits);
            if !guarded(&sum) {
                return None;
            }
        }
        if !sum.fits(bits) {
            return None;
        }
        out.push(C::new(
            Float::from_raw(sum.re.to_mpfr(bits)),
            Float::from_raw(sum.im.to_mpfr(bits)),
        ));
    }
    Some(out)
}

/// The Taylor recurrence of [`recurrence_kernel`] in fixed-width arithmetic
/// ([`crate::numeric::fixed`]), or `None` when it does not apply: a width
/// outside 2 to 16 limbs, a nonfinite value, a seed wider than the working
/// limbs, or a result outside MPFR's exponent range.
///
/// Each stored derivative coefficient is the sum of the same products of
/// stored values as in the MPFR kernel, accumulated in a wide fixed-point
/// register and rounded once to the working precision; the stored Taylor
/// coefficient is that value divided by `k + 1`, correctly rounded. Its error
/// is at most `(1 + (1 + u)(L + 1) T 2^-62) u Σ|a|₁|b|₁` for `T` real
/// products (see the module), within the per-operation bound of the
/// recurrence certificate.
#[cfg(feature = "native")]
fn fixed_recurrence(
    p: Precision,
    rows: &[NormalizedTaylorRow],
    n: usize,
    channels: usize,
    order: usize,
    values: &[C],
) -> Option<(Vec<Vec<C>>, Vec<Vec<C>>)> {
    let limbs = (p.bits as usize).div_ceil(64);
    macro_rules! widths {
        ($($l:literal => $a:literal),*) => {
            match limbs {
                $($l => fixed_recurrence_width::<$l, $a>(p, rows, n, channels, order, values),)*
                _ => None,
            }
        };
    }
    widths!(2 => 4, 3 => 5, 4 => 6, 5 => 7, 6 => 8, 7 => 9, 8 => 10, 9 => 11, 10 => 12,
        11 => 13, 12 => 14, 13 => 15, 14 => 16, 15 => 17, 16 => 18)
}

/// [`fixed_recurrence`] at `L` limbs, with accumulators of `A = L + 2` limbs.
#[cfg(feature = "native")]
fn fixed_recurrence_width<const L: usize, const A: usize>(
    p: Precision,
    rows: &[NormalizedTaylorRow],
    n: usize,
    channels: usize,
    order: usize,
    values: &[C],
) -> Option<(Vec<Vec<C>>, Vec<Vec<C>>)> {
    use crate::numeric::fixed::{
        Complex, ComplexAcc, MAX_OPERAND_EXPONENT, MAX_SUM_WORK, div_small,
    };
    /// Orders beyond this decline: with operand exponents within
    /// [`MAX_OPERAND_EXPONENT`], the exponents of fewer than `2^16` chained
    /// coefficients stay below `2^43` in magnitude and cannot wrap.
    const MAX_ORDER: usize = 1 << 16;
    if order > MAX_ORDER {
        return None;
    }
    /// One product of a normalized row coefficient and a stored value, in
    /// increasing power `l` within each output.
    #[derive(Clone, Copy)]
    struct Term {
        l: usize,
        coefficient: usize,
        source: usize,
    }
    let bits = p.bits;
    let size = n * channels;
    // An operand the fixed form cannot hold exactly, or whose exponent
    // could carry a later sum out of range, declines the whole chart.
    let convert = |z: &C| {
        Complex::<L>::from_mpfr(z.re.as_raw(), z.im.as_raw()).filter(|z| {
            [&z.re, &z.im]
                .into_iter()
                .all(|x| x.is_zero() || x.e.unsigned_abs() <= MAX_OPERAND_EXPONENT as u64)
        })
    };
    let mut coefficients = Vec::new();
    let mut push = |z: &C| -> Option<usize> {
        coefficients.push(convert(z)?);
        Some(coefficients.len() - 1)
    };
    // Per row: entries as (shift, component, [(l, coefficient)]) and the
    // denominator terms of power one and higher, both without zeros.
    let mut entries = Vec::with_capacity(rows.len());
    let mut denominator_terms = Vec::new();
    let mut denominator_starts = vec![0];
    for row in rows {
        let row = &row.polynomials;
        let mut row_entries = Vec::with_capacity(row.entries.len());
        for (column, polynomial) in &row.entries {
            let mut powers = Vec::new();
            for (l, a) in polynomial.iter().enumerate().take(order) {
                if !(a.re.is_zero() && a.im.is_zero()) {
                    powers.push((l, push(a)?));
                }
            }
            row_entries.push((column / n, column % n, powers));
        }
        entries.push(row_entries);
        for (l, a) in row
            .denominator
            .iter()
            .enumerate()
            .skip(1)
            .take(order.saturating_sub(1))
        {
            if !(a.re.is_zero() && a.im.is_zero()) {
                denominator_terms.push(Term {
                    l,
                    coefficient: push(a)?,
                    source: 0,
                });
            }
        }
        denominator_starts.push(denominator_terms.len());
    }
    // Per output `e * n + i`: the entry terms of the channels it couples to,
    // sorted by power so that the terms of order k form a prefix.
    let mut terms = Vec::new();
    let mut starts = Vec::with_capacity(size + 1);
    starts.push(0);
    for e in 0..channels {
        for row_entries in &entries {
            let first = terms.len();
            for (shift, component, powers) in row_entries {
                if *shift > e {
                    continue;
                }
                let source = (e - shift) * n + component;
                terms.extend(powers.iter().map(|&(l, coefficient)| Term {
                    l,
                    coefficient,
                    source,
                }));
            }
            terms[first..].sort_by_key(|t| t.l);
            starts.push(terms.len());
        }
    }
    // Each complex term puts two real products into each register.
    debug_assert!(
        2 * (L as u128 + 1) * (terms.len() + denominator_terms.len()) as u128 <= MAX_SUM_WORK
    );
    let mut y = Vec::with_capacity((order + 1) * size);
    for value in values {
        y.push(convert(value)?);
    }
    y.resize((order + 1) * size, Complex::ZERO);
    let mut q = vec![Complex::<L>::ZERO; order * size];
    let mut acc = ComplexAcc::<A>::default();
    for k in 0..order {
        let divisor = (k + 1) as u64;
        for out in 0..size {
            acc.clear();
            for t in &terms[starts[out]..starts[out + 1]] {
                if t.l > k {
                    break;
                }
                acc.mul_add(
                    &coefficients[t.coefficient],
                    &y[(k - t.l) * size + t.source],
                    false,
                );
            }
            let i = out % n;
            for t in &denominator_terms[denominator_starts[i]..denominator_starts[i + 1]] {
                if t.l > k {
                    break;
                }
                acc.mul_add(
                    &coefficients[t.coefficient],
                    &q[(k - t.l) * size + out],
                    true,
                );
            }
            let derivative: Complex<L> = acc.round(bits);
            q[k * size + out] = derivative;
            y[(k + 1) * size + out] = Complex {
                re: div_small(&derivative.re, divisor, bits),
                im: div_small(&derivative.im, divisor, bits),
            };
        }
    }
    if !q.iter().chain(&y[size..]).all(|z| z.fits(bits)) {
        return None;
    }
    let complex = |z: &Complex<L>| {
        C::new(
            Float::from_raw(z.re.to_mpfr(bits)),
            Float::from_raw(z.im.to_mpfr(bits)),
        )
    };
    let mut coefficients = Vec::with_capacity(order + 1);
    coefficients.push(values.to_vec());
    coefficients.extend(
        y[size..]
            .chunks(size)
            .map(|power| power.iter().map(complex).collect()),
    );
    let derivative = q
        .chunks(size)
        .map(|power| power.iter().map(complex).collect())
        .collect();
    Some((coefficients, derivative))
}

/// Native Taylor recurrence with the reference operation order.
///
/// Each normalized row keeps only its nonzero coefficients, in increasing
/// power, which is exactly the set the reference loop multiplies. Products and
/// sums reuse MPFR registers, so every coefficient is bit-for-bit the
/// allocating result; the recurrence certificate sees the same values.
#[cfg(feature = "native")]
fn recurrence_kernel(
    p: Precision,
    rows: &[NormalizedTaylorRow],
    n: usize,
    channels: usize,
    order: usize,
    y: &mut [Vec<C>],
    derivative: &mut [Vec<C>],
) {
    use crate::numeric::kernel::{Kernel, Raw};
    fn nonzero<'a>(coefficients: &'a [C], skip: usize, zero: &C) -> Vec<(usize, &'a C)> {
        coefficients
            .iter()
            .enumerate()
            .skip(skip)
            .filter(|(_, coefficient)| *coefficient != zero)
            .collect()
    }
    let zero = p.zero();
    let rows = rows
        .iter()
        .map(|row| {
            let row = &row.polynomials;
            let entries = row
                .entries
                .iter()
                .map(|(column, coefficients)| (*column, nonzero(coefficients, 0, &zero)))
                .collect::<Vec<_>>();
            (entries, nonzero(&row.denominator, 1, &zero))
        })
        .collect::<Vec<_>>();
    let mut kernel = Kernel::new(p);
    let mut sum = Raw::zero(p);
    // With D_0 normalized to one, match each channel of D y' = A y.
    for k in 0..order {
        let (solved, pending) = y.split_at_mut(k + 1);
        let (previous, current) = derivative.split_at_mut(k);
        let next = &mut pending[0];
        let current = &mut current[0];
        for e in 0..channels {
            for (i, (entries, denominator)) in rows.iter().enumerate() {
                let index = e * n + i;
                sum.set_zero();
                for (column, coefficients) in entries {
                    let shift = column / n;
                    if shift > e {
                        continue;
                    }
                    let source = (e - shift) * n + column % n;
                    for &(l, coefficient) in coefficients {
                        if l > k {
                            break;
                        }
                        kernel.mul_add(&mut sum, coefficient, &solved[k - l][source]);
                    }
                }
                for &(l, coefficient) in denominator {
                    if l > k {
                        break;
                    }
                    kernel.mul_sub(&mut sum, coefficient, &previous[k - l][index]);
                }
                current[index] = sum.to_complex();
                next[index] = p.scale(&current[index], 1, (k + 1) as i64);
            }
        }
    }
}

/// A retained local Taylor or rational segment, validated from `center` to
/// `end`. Seed coefficients are indexed by Taylor power, then component.
#[derive(Clone, Debug)]
pub struct TaylorSegment {
    pub center: C,
    pub end: C,
    /// Stored Taylor coefficients used to build the chart. If `pade` is
    /// present, use `evaluate_local` for the accepted/saved function.
    pub coefficients: Vec<Vec<C>>,
    pub pade: Option<Arc<pade::RationalCandidate>>,
    pub working_bits: u32,
    pub coordinate: TaylorCoordinate,
    pub conditioning_digits: u32,
}

impl TaylorSegment {
    pub fn evaluate_local(&self, point: &C) -> Result<(Vec<C>, u32)> {
        let p = Precision {
            bits: self.working_bits,
        };
        if let Some(candidate) = &self.pade {
            let values = candidate.evaluate(p, point)?.0;
            let seed_values = evaluate_taylor(p, &self.coefficients, point).0;
            let seed = ConditioningChart::new(p, &self.coefficients)?.check(
                p,
                point,
                &seed_values,
                self.conditioning_digits,
            )?;
            let checked = candidate
                .check_conditioning(p, point, &values, self.conditioning_digits)?
                .min(seed);
            Ok((values, checked))
        } else {
            let values = evaluate_taylor(p, &self.coefficients, point).0;
            let checked = ConditioningChart::new(p, &self.coefficients)?.check(
                p,
                point,
                &values,
                self.conditioning_digits,
            )?;
            Ok((values, checked))
        }
    }
}

pub(crate) type MappedTaylorChart<Chart> = (Vec<Vec<C>>, Chart, Vec<C>);
type TransportTaylorChart<Chart> = (Arc<Vec<Vec<C>>>, Chart);

pub(crate) trait SeriesSystem {
    type State;
    type Chart;
    fn initial_state(&self, boundary: &BoundaryData) -> Result<Self::State>;
    fn precision(&self) -> Precision;
    fn dimension(&self) -> usize;
    fn poles(&self) -> &[C];
    /// The leading entries of [`Self::poles`] that are singular points of
    /// the source; any later entries are roots of declared nonzero domains.
    fn source_pole_count(&self) -> usize {
        self.poles().len()
    }
    /// Original rational rows and number of coupled epsilon orders, for an
    /// independently rounded defect certificate of the stored Taylor polynomial.
    fn exact_taylor_source(&self) -> Option<(&CompiledSystem, usize)> {
        None
    }
    /// Owners with a bounded high-order chart implementation provide its
    /// conservative workspace estimate. Other owners retain the former cap.
    fn extended_order_workspace_bytes(&self, _order: usize) -> Result<u128> {
        Err(Error::Unsupported(
            "series orders above 10000 require an allocation estimate from this chart owner".into(),
        ))
    }
    fn local_chart(
        &self,
        center: &C,
        values: &[C],
        order: usize,
        state: &Self::State,
    ) -> Result<(Vec<Vec<C>>, Self::Chart)>;
    fn mapped_chart(
        &self,
        coordinate: &TaylorCoordinate,
        center: &C,
        values: &[C],
        order: usize,
        state: &Self::State,
    ) -> Result<MappedTaylorChart<Self::Chart>> {
        let _ = (coordinate, center, values, order, state);
        Err(Error::Unsupported(
            "this series system has no mapped local-chart compiler".into(),
        ))
    }
    fn local_chart_with_options(
        &self,
        center: &C,
        values: &[C],
        order: usize,
        state: &Self::State,
        _options: &FlowOptions,
        context: &RunContext,
    ) -> Result<(Vec<Vec<C>>, Self::Chart)> {
        context.cancellation.check()?;
        let chart = self.local_chart(center, values, order, state)?;
        context.cancellation.check()?;
        Ok(chart)
    }
    fn identity_transport_chart(
        &self,
        center: &C,
        values: &[C],
        order: usize,
        state: &Self::State,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<TransportTaylorChart<Self::Chart>> {
        let (coefficients, chart) =
            self.local_chart_with_options(center, values, order, state, options, context)?;
        Ok((Arc::new(coefficients), chart))
    }
    #[allow(clippy::too_many_arguments)] // Shared source options and cancellation context.
    fn mapped_chart_with_options(
        &self,
        coordinate: &TaylorCoordinate,
        center: &C,
        values: &[C],
        order: usize,
        state: &Self::State,
        _options: &FlowOptions,
        context: &RunContext,
    ) -> Result<MappedTaylorChart<Self::Chart>> {
        context.cancellation.check()?;
        let chart = self.mapped_chart(coordinate, center, values, order, state)?;
        context.cancellation.check()?;
        Ok(chart)
    }
    /// The step is in the chart's polynomial coordinate. Unavailable bounds
    /// reject the trial; they cannot be treated as a successful certificate.
    fn whole_segment_residual(&self, chart: &Self::Chart, step: &C) -> Result<Option<Vec<Float>>>;
    fn rhs(&self, point: &C, values: &[C], chart: &Self::Chart) -> Result<Vec<C>>;
    /// A source owner may distinguish arithmetic enclosure width from a real
    /// differential defect. Existing mandatory evidence remains the default.
    fn whole_segment_residual_with_budget(
        &self,
        chart: &Self::Chart,
        step: &C,
        _values: &[C],
        _tolerance: &Float,
    ) -> Result<Option<Vec<Float>>> {
        self.whole_segment_residual(chart, step)
    }
    /// [`Self::whole_segment_residual_with_budget`] for a trial step that
    /// can still be halved. A source owner may reject it as
    /// [`Error::Accuracy`] when its cheap certificate cannot certify the
    /// step, instead of computing the complete bound; an accepted trial
    /// still needs a certified bound within its budget.
    fn screened_whole_segment_residual(
        &self,
        chart: &Self::Chart,
        step: &C,
        values: &[C],
        tolerance: &Float,
    ) -> Result<Option<Vec<Float>>> {
        self.whole_segment_residual_with_budget(chart, step, values, tolerance)
    }

    fn pade_candidate(
        &self,
        _coordinate: &TaylorCoordinate,
        _center: &C,
        _coefficients: &[Vec<C>],
        _options: &crate::PadeOptions,
        _context: &RunContext,
    ) -> Result<Option<pade::RationalCandidate>> {
        Ok(None)
    }

    /// The largest step radius up to `cap` that the chart's own defect
    /// certificate predicts to fit the trial budgets, for the first proposal
    /// of a predicted chart; `None` when the chart has no prediction. Both
    /// measure a step by `|re| + |im|`. It chooses a proposal only: the trial
    /// checks decide.
    fn certified_step_radius(
        &self,
        _chart: &Self::Chart,
        _coefficients: &[Vec<C>],
        _step: &C,
        _tolerance: &Float,
    ) -> Option<Float> {
        None
    }

    fn accepted_state(
        &self,
        chart: &Self::Chart,
        point: &C,
        tolerance: &Float,
    ) -> Result<Option<Self::State>>;
}
impl SeriesSystem for CompiledSystem {
    type State = ();
    type Chart = OrdinaryResidualChart;
    fn exact_taylor_source(&self) -> Option<(&CompiledSystem, usize)> {
        Some((self, 1))
    }
    fn initial_state(&self, _: &BoundaryData) -> Result<()> {
        Ok(())
    }
    fn accepted_state(&self, _: &Self::Chart, _: &C, _: &Float) -> Result<Option<()>> {
        Ok(Some(()))
    }
    fn precision(&self) -> Precision {
        self.p
    }
    fn dimension(&self) -> usize {
        self.dimension()
    }
    fn poles(&self) -> &[C] {
        &self.poles
    }
    fn source_pole_count(&self) -> usize {
        self.source_poles
    }
    fn extended_order_workspace_bytes(&self, order: usize) -> Result<u128> {
        Ok(self.taylor_workspace_bytes(order, 1))
    }
    fn local_chart(
        &self,
        center: &C,
        values: &[C],
        order: usize,
        state: &(),
    ) -> Result<(Vec<Vec<C>>, Self::Chart)> {
        self.local_chart_with_options(
            center,
            values,
            order,
            state,
            &FlowOptions::default(),
            &RunContext::default(),
        )
    }
    fn local_chart_with_options(
        &self,
        center: &C,
        values: &[C],
        order: usize,
        _: &(),
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<(Vec<Vec<C>>, Self::Chart)> {
        context.cancellation.check()?;
        let coefficients = self.taylor(center, values, order)?;
        let chart = RationalResidualChart::new_with_options(
            self.p,
            &self.exact_source_rows,
            center,
            &coefficients,
            1,
            options,
            context,
        )?;
        Ok((coefficients, OrdinaryResidualChart::Complete(chart)))
    }
    #[cfg(feature = "native")]
    fn identity_transport_chart(
        &self,
        center: &C,
        values: &[C],
        order: usize,
        state: &(),
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<TransportTaylorChart<Self::Chart>> {
        if !certifies_charts(options) {
            let (coefficients, chart) =
                self.local_chart_with_options(center, values, order, state, options, context)?;
            return Ok((Arc::new(coefficients), chart));
        }
        context.cancellation.check()?;
        let generated = transport_trace::time(transport_trace::Slot::Generation, || {
            self.taylor_recurrence(center, values, order, 1)
        })?;
        let proof = transport_trace::time(transport_trace::Slot::Certificate, || {
            recurrence::Certificate::new(
                self.p,
                &self.exact_source_rows,
                center,
                &generated,
                &context.cancellation,
            )
        })?;
        let TaylorRecurrence {
            coefficients,
            derivative,
            rows,
        } = generated;
        drop((derivative, rows));
        let coefficients = Arc::new(coefficients);
        let chart = if let Some(proof) = proof {
            crate::path_ledger::count(crate::path_ledger::Path::CertificateRecurrence);
            OrdinaryResidualChart::from_recurrence(proof, center, &coefficients, context)
        } else {
            crate::path_ledger::count(crate::path_ledger::Path::CertificateResidualChart);
            OrdinaryResidualChart::Complete(transport_trace::time(
                transport_trace::Slot::ResidualChart,
                || {
                    RationalResidualChart::new_with_options(
                        self.p,
                        &self.exact_source_rows,
                        center,
                        &coefficients,
                        1,
                        options,
                        context,
                    )
                },
            )?)
        };
        Ok((coefficients, chart))
    }
    fn mapped_chart(
        &self,
        coordinate: &TaylorCoordinate,
        center: &C,
        values: &[C],
        order: usize,
        state: &(),
    ) -> Result<MappedTaylorChart<Self::Chart>> {
        self.mapped_chart_with_options(
            coordinate,
            center,
            values,
            order,
            state,
            &FlowOptions::default(),
            &RunContext::default(),
        )
    }
    #[allow(clippy::too_many_arguments)] // Shared source options and cancellation context.
    fn mapped_chart_with_options(
        &self,
        coordinate: &TaylorCoordinate,
        _: &C,
        values: &[C],
        order: usize,
        _: &(),
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<MappedTaylorChart<Self::Chart>> {
        context.cancellation.check()?;
        let mapped = self.in_coordinate(coordinate)?;
        let coefficients = mapped.taylor(&self.p.zero(), values, order)?;
        let chart = RationalResidualChart::new_with_options(
            self.p,
            &mapped.exact_source_rows,
            &self.p.zero(),
            &coefficients,
            1,
            options,
            context,
        )?;
        Ok((
            coefficients,
            OrdinaryResidualChart::Complete(chart),
            mapped.poles,
        ))
    }
    fn pade_candidate(
        &self,
        coordinate: &TaylorCoordinate,
        center: &C,
        coefficients: &[Vec<C>],
        options: &crate::PadeOptions,
        context: &RunContext,
    ) -> Result<Option<pade::RationalCandidate>> {
        let mapped;
        let (source, center) = if matches!(coordinate, TaylorCoordinate::Identity) {
            (self, center.clone())
        } else {
            mapped = self.in_coordinate(coordinate)?;
            (&mapped, self.p.zero())
        };
        pade::RationalCandidate::build(
            self.p,
            &source.exact_source_rows,
            &center,
            coefficients,
            1,
            options,
            context,
        )
        .map(Some)
    }
    fn whole_segment_residual(&self, chart: &Self::Chart, step: &C) -> Result<Option<Vec<Float>>> {
        chart.defect_bounds(self, step, None, false).map(Some)
    }
    fn whole_segment_residual_with_budget(
        &self,
        chart: &Self::Chart,
        step: &C,
        values: &[C],
        tolerance: &Float,
    ) -> Result<Option<Vec<Float>>> {
        chart
            .defect_bounds(self, step, Some((values, tolerance)), false)
            .map(Some)
    }
    fn screened_whole_segment_residual(
        &self,
        chart: &Self::Chart,
        step: &C,
        values: &[C],
        tolerance: &Float,
    ) -> Result<Option<Vec<Float>>> {
        chart
            .defect_bounds(self, step, Some((values, tolerance)), true)
            .map(Some)
    }
    fn certified_step_radius(
        &self,
        chart: &Self::Chart,
        coefficients: &[Vec<C>],
        step: &C,
        tolerance: &Float,
    ) -> Option<Float> {
        chart.predicted_radius(self.p, coefficients, step, tolerance)
    }
    fn rhs(&self, point: &C, values: &[C], _: &Self::Chart) -> Result<Vec<C>> {
        #[cfg(feature = "native")]
        if self.p.finite(point) && values.iter().all(|value| self.p.finite(value)) {
            return self.sparse_rhs(point, values);
        }
        self.dense_rhs(point, values)
    }
}

impl CompiledSystem {
    /// The entry-wise reference `A(point) values`, evaluating every entry.
    pub(crate) fn dense_rhs(&self, point: &C, values: &[C]) -> Result<Vec<C>> {
        self.matrix
            .iter()
            .map(|row| {
                row.iter()
                    .zip(values)
                    .try_fold(self.p.zero(), |sum, (entry, value)| {
                        Ok(self.p.add(
                            &sum,
                            &self.p.mul(&entry.series(self.p, point, 0)?[0], value),
                        ))
                    })
            })
            .collect()
    }

    /// `dense_rhs` without its structurally zero products.
    ///
    /// With a finite point and finite values, a zero numerator over a nonzero
    /// finite real constant denominator evaluates to a signed zero, and its
    /// product with a finite value is a signed zero; such an entry also cannot
    /// be a pole. Adding a signed zero leaves a nonzero component unchanged and
    /// turns `+0` into `+0`. A component can also be `-0`, when a sum of
    /// nonzero products underflows, and then `-0 + +0 = +0` would change its
    /// sign: the entry is skipped only while neither component of the partial
    /// sum is negative zero, and otherwise evaluated in full. Every evaluated
    /// entry uses the same Horner, pole test and quotient as
    /// `NumericRational::series(p, point, 0)` in reused registers, in the
    /// reference order, so returned values and errors are bit-for-bit those
    /// of `dense_rhs` (MPFR sticky status flags are not part of this contract;
    /// RustFlow never reads them).
    #[cfg(feature = "native")]
    fn sparse_rhs(&self, point: &C, values: &[C]) -> Result<Vec<C>> {
        use crate::numeric::kernel::{Kernel, Raw};
        let p = self.p;
        let mut kernel = Kernel::new(p);
        let (mut numerator, mut denominator, mut entry) = (Raw::zero(p), Raw::zero(p), Raw::zero(p));
        let mut sum = Raw::zero(p);
        let mut out = Vec::with_capacity(self.matrix.len());
        for row in &self.matrix {
            sum.set_zero();
            for (rational, value) in row.iter().zip(values) {
                // A negative-zero partial sum (from an underflowed sum of
                // nonzero products) becomes +0 when a +0 product is added.
                if rational.is_structural_zero(p) && !sum.has_negative_zero() {
                    continue;
                }
                numerator.set_zero();
                for a in rational.numerator.iter().rev() {
                    kernel.horner(&mut numerator, point, a);
                }
                denominator.set_zero();
                for a in rational.denominator.iter().rev() {
                    kernel.horner(&mut denominator, point, a);
                }
                if denominator.is_zero() {
                    return Err(Error::Numerical("expansion center is a pole".into()));
                }
                kernel.div(&mut entry, &numerator, &denominator);
                kernel.mul_add(&mut sum, &entry, value);
            }
            out.push(sum.to_complex());
        }
        Ok(out)
    }
}

impl NumericRational {
    /// Zero numerator over a nonzero finite real constant, stored within the
    /// working precision: never a pole, and the quotient takes the real
    /// denominator branch, giving a signed zero at every finite point.
    #[cfg(feature = "native")]
    fn is_structural_zero(&self, p: Precision) -> bool {
        self.numerator.iter().all(|a| a.re.is_zero() && a.im.is_zero())
            && matches!(self.denominator.as_slice(), [d] if d.re.is_finite()
                && !d.re.is_zero()
                && d.im.is_zero()
                && d.re.prec() <= p.bits
                && d.im.prec() <= p.bits)
    }
}

#[allow(clippy::too_many_arguments)] // Shared physical-coordinate defect check.
fn residual_is_small<S: SeriesSystem>(
    system: &S,
    chart: &S::Chart,
    coordinate: &TaylorCoordinate,
    center: &C,
    point: &C,
    step: &C,
    coefficients: &[Vec<C>],
    candidate: Option<&pade::RationalCandidate>,
    values: &[C],
    tolerance: &Float,
    location: &str,
    rejection: &mut String,
) -> Result<bool> {
    let p = system.precision();
    let local = coordinate.local_point(p, center, point)?;
    let jacobian = coordinate.jacobian_at(p, center, point)?;
    let rhs = match system.rhs(point, values, chart) {
        Ok(rhs) => rhs,
        Err(Error::Accuracy(message)) => {
            *rejection = format!("{location} right-hand side: {message}");
            return Ok(false);
        }
        Err(error) => return Err(error),
    };
    let rational_derivatives = candidate
        .map(|a| a.evaluate(p, &local).map(|a| a.1))
        .transpose()?;
    #[cfg(feature = "native")]
    let (mut kernel, mut sum, mut scaled) = {
        use crate::numeric::kernel::{Kernel, Raw};
        (Kernel::new(p), Raw::zero(p), Raw::zero(p))
    };
    #[cfg(feature = "native")]
    let fixed = if rational_derivatives.is_none() {
        fixed_taylor(p, coefficients, &local, true)
    } else {
        None
    };
    for (i, rhs) in rhs.iter().enumerate() {
        #[cfg(feature = "native")]
        let mut derivative = if let Some(fixed) = &fixed {
            fixed[i].clone()
        } else {
            // The same Horner and `scale(c, k, 1)` terms in reused registers.
            sum.set_zero();
            for k in (1..coefficients.len()).rev() {
                let coefficient = &coefficients[k][i];
                if kernel.scale_integer(&mut scaled, coefficient, k as i64) {
                    kernel.horner(&mut sum, &local, &scaled);
                } else {
                    kernel.horner(&mut sum, &local, &p.scale(coefficient, k as i64, 1));
                }
            }
            sum.to_complex()
        };
        #[cfg(not(feature = "native"))]
        let mut derivative = {
            let mut derivative = p.zero();
            for k in (1..coefficients.len()).rev() {
                derivative = p.add(
                    &p.mul(&derivative, &local),
                    &p.scale(&coefficients[k][i], k as i64, 1),
                );
            }
            derivative
        };
        if let Some(derivatives) = &rational_derivatives {
            derivative = derivatives[i].clone();
        }
        let derivative = p.div(&derivative, &jacobian);
        let defect = p.mul(step, &p.sub(&derivative, rhs));
        let magnitude = p.norm(&values[i]);
        let scale = if magnitude > p.real(1) {
            magnitude
        } else {
            p.real(1)
        };
        if !p.finite(&defect) {
            *rejection = format!("{location} nonfinite differential defect in component {i}");
            return Ok(false);
        }
        let error = p.norm(&defect);
        let budget = tolerance.clone() * scale;
        if error > budget {
            *rejection = format!(
                "{location} differential defect in component {i}: error={error}, budget={budget}"
            );
            return Ok(false);
        }
    }
    Ok(true)
}

pub(crate) fn transport_check_digits(p: Precision, options: &FlowOptions) -> u32 {
    let nominal = options
        .digits
        .saturating_add(8)
        .max((options.digits + options.guard_digits).saturating_sub(10));
    let available = (u64::from(p.bits) * 1000 / 3322) as u32;
    nominal.min(available.saturating_sub(3))
}

/// Whether the charts of a transport with `options` take the recurrence
/// certificate where its limits admit it (the identity coordinate, adaptive
/// integer residuals and no Pade candidate), rather than the complete
/// residual chart.
#[cfg(feature = "native")]
fn certifies_charts(options: &FlowOptions) -> bool {
    options.residual_arithmetic == crate::ResidualArithmetic::AdaptiveInteger
        && options.local_coordinate == LocalCoordinate::Identity
        && options.pade.is_none()
}

/// Releases, when dropped, the exact conversions a governed certificate
/// cached on this thread (`recurrence::release_governed_balls`).
#[cfg(feature = "native")]
struct ReleaseGovernedBalls;

#[cfg(feature = "native")]
impl Drop for ReleaseGovernedBalls {
    fn drop(&mut self) {
        recurrence::release_governed_balls();
    }
}

pub(crate) fn transport_series(
    system: &impl SeriesSystem,
    boundary: &BoundaryData,
    waypoints: &[C],
    options: &FlowOptions,
    context: &RunContext,
    saved: Option<&mut Vec<TaylorSegment>>,
) -> Result<FlowResult> {
    Ok(transport_series_with_state(system, boundary, waypoints, options, context, saved)?.0)
}

pub(crate) fn transport_series_with_state<S: SeriesSystem>(
    system: &S,
    boundary: &BoundaryData,
    waypoints: &[C],
    options: &FlowOptions,
    context: &RunContext,
    saved: Option<&mut Vec<TaylorSegment>>,
) -> Result<(FlowResult, S::State)> {
    transport_series_observed(
        system,
        boundary,
        waypoints,
        options,
        context,
        saved,
        |_, _| {},
    )
}

type CheckedStep<State> = Option<(C, Vec<C>, State, u32, bool)>;

/// Trial steps per Taylor chart, each half the previous one.
const LOCAL_TRIALS: usize = 32;

/// Whether trial `attempt` of a chart may be screened: only while a smaller
/// step could still follow, both locally and within the global predicate
/// budget (`predicates` already counts this trial). The last predicate of
/// either always gets the complete whole-segment bound.
fn screens_trial(attempt: usize, predicates: usize, max_steps: usize) -> bool {
    attempt + 1 < LOCAL_TRIALS && predicates < max_steps
}

/// Read-only checks within one fixed Taylor chart. Only the returned candidate
/// chosen by the controller may become committed state or a saved segment.
struct StepTrial<'a, S: SeriesSystem> {
    system: &'a S,
    chart: &'a S::Chart,
    coordinate: &'a TaylorCoordinate,
    center: &'a C,
    delta: &'a C,
    target: &'a C,
    coefficients: &'a [Vec<C>],
    tolerance: &'a Float,
    conditioning: &'a ConditioningChart,
    conditioning_digits: u32,
    pade: Option<&'a pade::RationalCandidate>,
    context: &'a RunContext,
    retained_bytes: u128,
}
impl<S: SeriesSystem> StepTrial<'_, S> {
    /// Re-enclose precisely the same dyadic polynomial against the same
    /// rational source. Increasing interval arithmetic precision cannot
    /// restore a wrong Taylor coefficient or relax the error budget.
    fn recertify(&self, minimum_bits: u32, step: &C, values: &[C]) -> Result<Option<Vec<Float>>> {
        let Some((system, channels)) = self.system.exact_taylor_source() else {
            return Ok(None);
        };
        let p = Precision {
            bits: minimum_bits.min(system.p.bits.saturating_mul(2)),
        };
        if p.bits <= system.p.bits {
            return Ok(None);
        }
        self.context.cancellation.check()?;
        let mapped;
        let (compiled, center) = match self.coordinate {
            TaylorCoordinate::Identity => (system, self.center.clone()),
            _ => {
                mapped = system.in_coordinate(self.coordinate)?;
                (&mapped, system.p.zero())
            }
        };
        // The old chart coexists with a new one of at most twice its limb
        // width. Include the actual transformed source degrees in the estimate.
        let workspace = compiled.taylor_workspace_bytes(self.coefficients.len() - 1, channels);
        if workspace
            .saturating_mul(3)
            .saturating_add(self.retained_bytes)
            > crate::series_limits::MAX_ESTIMATED_BYTES
        {
            return Ok(None);
        }
        let source = source::ExactSourceResidual::new(
            p,
            &compiled.exact_source_rows,
            &center,
            self.coefficients,
            channels,
        )?;
        self.context.cancellation.check()?;
        let bounds = match source.defect_bounds(p, step, Some((values, self.tolerance))) {
            Ok(bounds) => bounds,
            Err(Error::Accuracy(_) | Error::InsufficientPrecision { .. }) => return Ok(None),
            Err(error) => return Err(error),
        };
        // Preserve the original precision hint when tighter intervals still
        // cannot certify the candidate, including genuine cancellation loss.
        if source::bounds_fit_budget(p, &bounds, values, self.tolerance) {
            self.context.emit(Progress::Stage {
                name: format!("recertified the Taylor source defect at {} bits", p.bits),
            })?;
            Ok(Some(bounds))
        } else {
            Ok(None)
        }
    }

    /// With `screen`, the step can still be halved: the source owner may
    /// reject an uncertified whole-segment defect without its complete bound.
    fn evaluate(
        &self,
        step: &C,
        rejection: &mut String,
        diagnostics: &mut FlowDiagnostics,
        screen: bool,
    ) -> Result<CheckedStep<S::State>> {
        if let Some(candidate) = self.pade {
            diagnostics.pade_trials += 1;
            match self.evaluate_candidate(step, rejection, Some(candidate), screen) {
                Ok(Some(accepted)) => return Ok(Some(accepted)),
                Err(Error::Cancelled) => return Err(Error::Cancelled),
                Err(error) => *rejection = error.to_string(),
                Ok(None) => {}
            }
            diagnostics.pade_fallbacks += 1;
            diagnostics.last_pade_fallback = Some(rejection.clone());
        }
        self.evaluate_candidate(step, rejection, None, screen)
    }
    fn evaluate_candidate(
        &self,
        step: &C,
        rejection: &mut String,
        candidate: Option<&pade::RationalCandidate>,
        screen: bool,
    ) -> Result<CheckedStep<S::State>> {
        let p = self.system.precision();
        // A supplied endpoint may retain more bits than this compiled system.
        // Use the declared physical point for values, defects and branch state.
        let next = if step == self.delta {
            self.target.clone()
        } else {
            p.add(self.center, step)
        };
        if next == *self.center {
            return Err(Error::InsufficientPrecision {
                minimum_bits: p.bits.saturating_mul(2),
                context: "physical continuation step rounds back to its center".into(),
            });
        }
        let displacement = p.sub(&next, self.center);
        let local = self.coordinate.local_point(p, self.center, &next)?;
        let (values, tail) = if let Some(candidate) = candidate {
            (
                candidate.evaluate(p, &local)?.0,
                vec![p.real(0); self.system.dimension()],
            )
        } else {
            transport_trace::time(transport_trace::Slot::Tail, || {
                evaluate_taylor(p, self.coefficients, &local)
            })
        };
        for (i, (value, tail)) in values.iter().zip(&tail).enumerate() {
            let magnitude = p.norm(value);
            let scale = if magnitude > p.real(1) {
                magnitude
            } else {
                p.real(1)
            };
            let budget = self.tolerance.clone() * scale;
            let good = p.finite(value) && *tail <= budget;
            if !good {
                *rejection = format!(
                    "Taylor tail in component {i}: error={tail}, budget={budget}, finite_value={}",
                    p.finite(value)
                );
                return Ok(None);
            }
        }
        if !transport_trace::time(transport_trace::Slot::PointDefects, || {
            residual_is_small(
                self.system,
                self.chart,
                self.coordinate,
                self.center,
                &next,
                &displacement,
                self.coefficients,
                candidate,
                &values,
                self.tolerance,
                "endpoint",
                rejection,
            )
        })? {
            return Ok(None);
        }
        // The final retained terms can vanish for sparse systems. Keep the
        // independent midpoint defect as well as the endpoint defect above.
        let midpoint_defect_is_small = || -> Result<bool> {
            let midpoint = p.coordinate_midpoint(self.center, &next)?;
            let half = p.sub(&midpoint, self.center);
            let local_middle = self.coordinate.local_point(p, self.center, &midpoint)?;
            let middle = if let Some(candidate) = candidate {
                candidate.evaluate(p, &local_middle)?.0
            } else {
                evaluate_taylor(p, self.coefficients, &local_middle).0
            };
            residual_is_small(
                self.system,
                self.chart,
                self.coordinate,
                self.center,
                &midpoint,
                &half,
                self.coefficients,
                candidate,
                &middle,
                self.tolerance,
                "midpoint",
                rejection,
            )
        };
        if !transport_trace::time(transport_trace::Slot::PointDefects, midpoint_defect_is_small)? {
            return Ok(None);
        }
        let enclosure = transport_trace::time(transport_trace::Slot::WholeSegment, || {
            if let Some(candidate) = candidate {
                candidate
                    .defect_bounds(p, &local, &values, self.tolerance)
                    .map(Some)
            } else if screen {
                self.system.screened_whole_segment_residual(
                    self.chart,
                    &local,
                    &values,
                    self.tolerance,
                )
            } else {
                self.system.whole_segment_residual_with_budget(
                    self.chart,
                    &local,
                    &values,
                    self.tolerance,
                )
            }
        });
        let majorant = match enclosure {
            Ok(Some(bounds)) => Some(bounds),
            Ok(None) => {
                *rejection = "whole-segment differential defect bound is unavailable".into();
                return Ok(None);
            }
            Err(Error::Accuracy(message)) => {
                *rejection = format!("whole-segment differential defect: {message}");
                return Ok(None);
            }
            Err(error @ Error::InsufficientPrecision { minimum_bits, .. })
                if candidate.is_none() =>
            {
                Some(
                    transport_trace::time(transport_trace::Slot::Recertify, || {
                        self.recertify(minimum_bits, &local, &values)
                    })?
                    .ok_or(error)?,
                )
            }
            Err(error) => return Err(error),
        };
        if let Some(bounds) = majorant {
            if bounds.len() != values.len() {
                return Err(Error::InvalidInput("residual bound dimensions".into()));
            }
            for (i, (bound, value)) in bounds.iter().zip(&values).enumerate() {
                let magnitude = p.norm(value);
                let scale = if magnitude > p.real(1) {
                    magnitude
                } else {
                    p.real(1)
                };
                let budget = self.tolerance.clone() * scale;
                if !bound.is_finite() || *bound < p.real(0) || *bound > budget {
                    *rejection = format!(
                        "whole-segment differential defect in component {i}: bound={bound}, budget={budget}"
                    );
                    return Ok(None);
                }
            }
        }
        let checked = if let Some(candidate) = candidate {
            // Preserve the existing arithmetic safeguard for seed coefficients;
            // compare that diagnostic with the Taylor value, not the rational value.
            let seed_values = evaluate_taylor(p, self.coefficients, &local).0;
            let seed =
                self.conditioning
                    .check(p, &local, &seed_values, self.conditioning_digits)?;
            seed.min(candidate.check_conditioning(p, &local, &values, self.conditioning_digits)?)
        } else {
            transport_trace::time(transport_trace::Slot::Conditioning, || {
                self.conditioning
                    .check(p, &local, &values, self.conditioning_digits)
            })?
        };
        let state = self
            .system
            .accepted_state(self.chart, &next, self.tolerance)?;
        if state.is_none() {
            *rejection = "local branch or state admission failed".into();
        }
        Ok(state.map(|state| (next, values, state, checked, candidate.is_some())))
    }
}

/// Metadata follows the exact same acceptance gate as values and state.
#[allow(clippy::too_many_arguments)]
pub(crate) fn transport_series_observed<S: SeriesSystem>(
    system: &S,
    boundary: &BoundaryData,
    waypoints: &[C],
    options: &FlowOptions,
    context: &RunContext,
    mut saved: Option<&mut Vec<TaylorSegment>>,
    mut observe: impl FnMut(&S::Chart, &S::State),
) -> Result<(FlowResult, S::State)> {
    // The exact conversions a governed certificate cached on this thread
    // are held by this transport's admission: release them when it ends.
    #[cfg(feature = "native")]
    let _release = ReleaseGovernedBalls;
    options.validate()?;
    context.cancellation.check()?;
    let p = system.precision();
    let extended_workspace = if options.series_order > crate::series_limits::LEGACY_MAX_ORDER {
        Some(system.extended_order_workspace_bytes(options.series_order)?)
    } else {
        None
    };
    let mut retained_bytes = saved.as_ref().map_or(0, |segments| {
        segments
            .iter()
            .map(|segment| {
                (segment.coefficients.iter().map(Vec::len).sum::<usize>() as u128).saturating_mul(
                    crate::series_limits::complex_bytes(Precision {
                        bits: segment.working_bits,
                    }),
                )
            })
            .fold(0_u128, u128::saturating_add)
    });
    if let Some(workspace) = extended_workspace {
        crate::series_limits::admit_bytes(
            options.series_order,
            workspace.saturating_add(retained_bytes),
            "Taylor transport with retained segments",
        )?;
    }
    if boundary.values.len() != system.dimension()
        || !p.finite(&boundary.point)
        || boundary.values.iter().any(|v| !p.finite(v))
        || waypoints.iter().any(|v| !p.finite(v))
    {
        return Err(Error::InvalidInput("invalid boundary or path".into()));
    }
    let mut state = system.initial_state(boundary)?;
    let mut center = boundary.point.clone();
    let mut values = boundary.values.clone();
    let mut diagnostics = FlowDiagnostics {
        working_bits: p.bits,
        expansion_order: options.series_order,
        ..Default::default()
    };
    let traced = transport_trace::begin_transport().is_some();
    let started = traced.then(std::time::Instant::now);
    for (waypoint, target) in waypoints.iter().enumerate() {
        let mut previous_step: Option<C> = None;
        while center != *target {
            let mut trace = traced.then(|| {
                let nearest = |points: &[C]| {
                    points
                        .iter()
                        .map(|s| transport_trace::magnitude(&p.norm(&p.sub(&center, s))))
                        .fold(f64::INFINITY, f64::min)
                };
                let split = system.source_pole_count().min(system.poles().len());
                serde_json::json!({
                    "i": diagnostics.steps,
                    "wp": waypoint,
                    "c": transport_trace::point(&center),
                    "dist": transport_trace::magnitude(&p.norm(&p.sub(target, &center))),
                    "r_pole": nearest(&system.poles()[..split]),
                    "r_guard": nearest(&system.poles()[split..]),
                    "order": options.series_order,
                    "bits": p.bits,
                    "trials": [],
                })
            });
            if let Some(workspace) = extended_workspace {
                crate::series_limits::admit_bytes(
                    options.series_order,
                    workspace.saturating_add(retained_bytes),
                    "Taylor transport with retained segments",
                )?;
            }
            context.emit(Progress::Step {
                index: diagnostics.steps,
            })?;
            if diagnostics.predicate_evaluations >= options.max_steps {
                return Err(Error::Limit(
                    "Taylor continuation step budget exhausted".into(),
                ));
            }
            let delta = p.sub(target, &center);
            if !p.finite(&delta) || delta == p.zero() {
                return Err(Error::Accuracy(
                    "distinct continuation coordinates have an unresolved displacement".into(),
                ));
            }
            let distance = p.norm(&delta);
            let coordinate = match options.local_coordinate {
                LocalCoordinate::Identity => TaylorCoordinate::Identity,
                LocalCoordinate::BalancedMobius => {
                    TaylorCoordinate::balanced(p, &center, target, system.poles())?
                }
            };
            let mut step = delta.clone();
            // The first local trial: later than zero when a prediction has
            // already shortened the proposal by that many halvings.
            let mut first_trial = 0;
            // Only identity-coordinate Taylor charts predict their first
            // proposal; mapped and Padé charts keep the halving proposals.
            let predicted = options.step_size_strategy == StepSizeStrategy::Predicted
                && matches!(coordinate, TaylorCoordinate::Identity)
                && options.pade.is_none();
            context.cancellation.check()?;
            let (coefficients, chart) = if matches!(coordinate, TaylorCoordinate::Identity) {
                // Only singular points of the source bound the disk: the
                // solution is analytic wherever the connection is, also at a
                // root of a declared nonzero domain (`exclude_polynomials`).
                let singular =
                    &system.poles()[..system.source_pole_count().min(system.poles().len())];
                let radius = singular
                    .iter()
                    .map(|s| p.norm(&p.sub(&center, s)))
                    .min_by(|a, b| a.partial_cmp(b).unwrap());
                if let Some(radius) = radius {
                    if radius == p.real(0) {
                        return Err(Error::Numerical(
                            "path reached a differential-equation pole".into(),
                        ));
                    }
                    // Bracketed and predicted continuation can start farther
                    // inside the same convergence disk: a failed proposal still
                    // uses the shared backtracking and candidate-specific
                    // acceptance checks.
                    let safe = match options.step_size_strategy {
                        StepSizeStrategy::Bracketed => radius * 3 / 4,
                        StepSizeStrategy::Predicted if predicted => radius / 2,
                        StepSizeStrategy::Predicted | StepSizeStrategy::Halving => radius / 3,
                    };
                    if let Some(serde_json::Value::Object(map)) = &mut trace {
                        map.insert("cap_pole".into(), transport_trace::magnitude(&safe).into());
                    }
                    if distance > safe {
                        step = p.mul(
                            &delta,
                            &p.div(&C::new(safe, p.real(0)), &C::new(distance, p.real(0))),
                        );
                    }
                } else if let Some(previous) = &previous_step {
                    // Entire systems have no pole-based scale. Reuse the last
                    // accepted step instead of repeatedly rejecting the full
                    // remaining interval. Every proposal still passes all checks.
                    let proposal = p.norm(&p.scale(previous, 2, 1));
                    if distance > proposal {
                        step = p.mul(
                            &delta,
                            &p.div(&C::new(proposal, p.real(0)), &C::new(distance, p.real(0))),
                        );
                    }
                }
                system.identity_transport_chart(
                    &center,
                    &values,
                    options.series_order,
                    &state,
                    options,
                    context,
                )?
            } else {
                let (coefficients, chart, poles) = system.mapped_chart_with_options(
                    &coordinate,
                    &center,
                    &values,
                    options.series_order,
                    &state,
                    options,
                    context,
                )?;
                if let Some(radius) = poles
                    .iter()
                    .map(|pole| p.norm(pole))
                    .min_by(|a, b| a.partial_cmp(b).unwrap())
                {
                    if radius == p.real(0) {
                        return Err(Error::Numerical(
                            "mapped chart starts on an excluded domain".into(),
                        ));
                    }
                    // Positive real local steps preserve the declared straight
                    // physical leg. Actual transformed poles bound this proposal.
                    let proposed =
                        coordinate.physical_point(p, &center, &C::new(radius / 3, p.real(0)))?;
                    let candidate = p.sub(&proposed, &center);
                    if p.norm(&candidate) < distance {
                        step = candidate;
                    }
                }
                (Arc::new(coefficients), chart)
            };
            // Regulator fitting and endpoint matching consume guard digits too.
            // Keep the same truncation target under either proposal policy.
            let tolerance = p.tolerance(transport_check_digits(p, options));
            if predicted {
                crate::path_ledger::count(crate::path_ledger::Path::PredictedProposal);
                // Start at the largest step whose retained Taylor tail meets
                // 2^-16 of the tolerance, within the pole-based proposal.
                // This chooses a proposal only; acceptance is unchanged.
                let cap = p.norm(&step);
                let predicted_radius =
                    step_prediction::tail_radius(&coefficients, &values, &tolerance, &cap);
                if let (Some(serde_json::Value::Object(map)), Some(radius)) =
                    (&mut trace, &predicted_radius)
                {
                    map.insert("cap_tail".into(), transport_trace::magnitude(radius).into());
                }
                if let Some(radius) = predicted_radius
                    && radius < cap
                {
                    step = p.mul(
                        &step,
                        &p.div(&C::new(radius, p.real(0)), &C::new(cap, p.real(0))),
                    );
                }
                // The chart's defect certificate predicts the endpoint and
                // whole-segment defects, coupling included, which the
                // retained tail does not see. Start at the largest step it
                // predicts to fit the budget (the tail at 2^-32 of it),
                // within the tail and pole proposals. Acceptance is
                // unchanged. The certificate measures a step by
                // `|re| + |im|`, which at order N moves its tail by up to
                // 2^(N/2) against the Euclidean length.
                let cap = step.re.norm() + step.im.norm();
                let certified = transport_trace::time(transport_trace::Slot::Prediction, || {
                    #[cfg(test)]
                    if SKIP_CERTIFIED_PROPOSAL.with(|skip| skip.get()) {
                        return None;
                    }
                    system.certified_step_radius(&chart, &coefficients, &step, &tolerance)
                });
                if let (Some(serde_json::Value::Object(map)), Some(radius)) =
                    (&mut trace, &certified)
                {
                    map.insert("cap_cert".into(), transport_trace::magnitude(radius).into());
                }
                if let Some(radius) = certified
                    && radius < cap
                {
                    // A prediction counts as the whole halvings it skips, so
                    // the trials reach 2^-(LOCAL_TRIALS - 1) of the
                    // unshortened proposal, as without it, and stop within a
                    // factor two below that with the accuracy error. Rounding
                    // the count up instead would stop them up to a factor two
                    // above it, short of a step the unpredicted trials reach.
                    let skipped = transport_trace::log2(&cap)
                        .zip(transport_trace::log2(&radius))
                        .map_or(0.0, |(cap, radius)| (cap - radius).floor());
                    first_trial = if skipped > 0.0 {
                        (skipped as usize).min(LOCAL_TRIALS - 1)
                    } else {
                        0
                    };
                    step = p.mul(
                        &step,
                        &p.div(&C::new(radius, p.real(0)), &C::new(cap, p.real(0))),
                    );
                }
            }
            let conditioning = transport_trace::time(
                transport_trace::Slot::ConditioningChart,
                || ConditioningChart::new(p, &coefficients),
            )?;
            if let Some(serde_json::Value::Object(map)) = &mut trace {
                map.insert(
                    "proposal".into(),
                    transport_trace::magnitude(&p.norm(&step)).into(),
                );
                // Root-test radius of the highest retained power.
                let last = coefficients.len() - 1;
                let root = coefficients[last]
                    .iter()
                    .zip(&values)
                    .filter_map(|(c, v)| {
                        let c = transport_trace::log2(&p.norm(c))?;
                        let v = transport_trace::log2(&p.norm(v)).unwrap_or(0.0).max(0.0);
                        Some(-(c - v) / last as f64)
                    })
                    .fold(f64::INFINITY, f64::min);
                map.insert("r_root".into(), root.exp2().into());
            }
            let pade = if let Some(pade_options) = &options.pade {
                match system.pade_candidate(
                    &coordinate,
                    &center,
                    &coefficients,
                    pade_options,
                    context,
                ) {
                    Ok(Some(candidate)) => Some(Arc::new(candidate)),
                    Err(Error::Cancelled) => return Err(Error::Cancelled),
                    result => {
                        diagnostics.pade_fallbacks += 1;
                        diagnostics.last_pade_fallback = Some(match result {
                            Err(error) => error.to_string(),
                            _ => "source owner supports Taylor candidates only".into(),
                        });
                        None
                    }
                }
            } else {
                None
            };
            let trial = StepTrial {
                system,
                chart: &chart,
                coordinate: &coordinate,
                center: &center,
                delta: &delta,
                target,
                coefficients: &coefficients,
                tolerance: &tolerance,
                conditioning: &conditioning,
                conditioning_digits: options.digits,
                pade: pade.as_deref(),
                context,
                retained_bytes,
            };
            let bracketed = options.step_size_strategy == StepSizeStrategy::Bracketed;
            let mut accepted = None;
            let mut failed_upper = None;
            let mut rejection = String::new();
            let mut first_rejection = None;
            for attempt in first_trial..LOCAL_TRIALS {
                context.cancellation.check()?;
                if diagnostics.predicate_evaluations >= options.max_steps {
                    return Err(Error::Limit(
                        "Taylor continuation predicate budget exhausted".into(),
                    ));
                }
                diagnostics.predicate_evaluations += 1;
                // A trial that can still be halved may be screened; the last
                // one, locally or of the global budget, always gets the
                // complete whole-segment bound.
                let screen = screens_trial(
                    attempt,
                    diagnostics.predicate_evaluations,
                    options.max_steps,
                );
                let outcome = trial.evaluate(&step, &mut rejection, &mut diagnostics, screen)?;
                if let Some(serde_json::Value::Object(map)) = &mut trace
                    && let Some(serde_json::Value::Array(trials)) = map.get_mut("trials")
                {
                    let reason = if outcome.is_some() {
                        "accepted".to_string()
                    } else {
                        transport_trace::compact(&rejection)
                    };
                    trials.push(serde_json::json!([
                        transport_trace::magnitude(&p.norm(&step)),
                        reason
                    ]));
                }
                if let Some(candidate) = outcome {
                    if attempt == first_trial {
                        crate::path_ledger::count(crate::path_ledger::Path::FirstTrialAccepted);
                    }
                    accepted = Some(candidate);
                    break;
                }
                crate::path_ledger::count(crate::path_ledger::Path::RejectedTrial);
                first_rejection.get_or_insert_with(|| rejection.clone());
                if bracketed {
                    failed_upper = Some(step.clone());
                }
                // Every policy halves a rejected proposal. A prediction only
                // chooses the first proposal: when neither a pole nor the tail
                // shortens it, a predicted chart follows exactly the halving path.
                step = p.scale(&step, 1, 2);
                diagnostics.rejected_steps += 1;
                if diagnostics.predicate_evaluations >= options.max_steps {
                    return Err(Error::Limit(format!(
                        "Taylor continuation step budget exhausted ({} accepted, {} rejected, {} predicates) at {center} toward {target}",
                        diagnostics.steps,
                        diagnostics.rejected_steps,
                        diagnostics.predicate_evaluations,
                    )));
                }
            }
            let mut accepted = accepted.ok_or_else(|| Error::Accuracy(format!(
                "Taylor tail or local chart did not meet tolerance after {} local rejections ({} accepted, {} rejected, {} predicates overall) at {center} toward {target}; first rejection: {}; last rejection: {rejection}",
                LOCAL_TRIALS - first_trial,
                diagnostics.steps, diagnostics.rejected_steps, diagnostics.predicate_evaluations,
                first_rejection.as_deref().unwrap_or("unavailable"),
            )))?;
            if let Some(mut upper) = failed_upper {
                // This is only a bounded proposal search, not a monotonicity
                // assumption. Every selected trial independently passes all checks.
                for _ in 0..2 {
                    context.cancellation.check()?;
                    if diagnostics.predicate_evaluations >= options.max_steps {
                        break;
                    }
                    let proposal = p.scale(&p.add(&step, &upper), 1, 2);
                    if proposal == step || proposal == upper {
                        break;
                    }
                    diagnostics.predicate_evaluations += 1;
                    if let Some(candidate) =
                        trial.evaluate(&proposal, &mut rejection, &mut diagnostics, true)?
                    {
                        accepted = candidate;
                        step = proposal;
                        diagnostics.superseded_successes += 1;
                    } else {
                        upper = proposal;
                        diagnostics.rejected_steps += 1;
                    }
                }
            }
            context.cancellation.check()?;
            let (next, next_values, next_state, conditioning_digits, used_pade) = accepted;
            if let Some(serde_json::Value::Object(mut map)) = trace.take() {
                map.insert(
                    "step".into(),
                    transport_trace::magnitude(&p.norm(&p.sub(&next, &center))).into(),
                );
                map.insert("cond_digits".into(), conditioning_digits.into());
                map.insert("t".into(), transport_trace::take_clock().into());
                transport_trace::record("chart", || serde_json::Value::Object(map));
            }
            if used_pade {
                diagnostics.pade_steps += 1;
            }
            diagnostics.conditioning_digits = Some(
                diagnostics
                    .conditioning_digits
                    .map_or(conditioning_digits, |old| old.min(conditioning_digits)),
            );
            values = next_values;
            state = next_state;
            observe(&chart, &state);
            drop(chart);
            if let Some(segments) = saved.as_deref_mut() {
                let coefficients = Arc::unwrap_or_clone(coefficients);
                retained_bytes = retained_bytes.saturating_add(
                    (coefficients.iter().map(Vec::len).sum::<usize>() as u128)
                        .saturating_mul(crate::series_limits::complex_bytes(p)),
                );
                segments.push(TaylorSegment {
                    center: center.clone(),
                    end: next.clone(),
                    coefficients,
                    pade: if used_pade { pade } else { None },
                    working_bits: p.bits,
                    coordinate: coordinate.clone(),
                    conditioning_digits: options.digits,
                });
            }
            previous_step = Some(step);
            center = next;
            diagnostics.steps += 1;
        }
    }
    if traced {
        transport_trace::end_transport(|| {
            serde_json::json!({
                "start": transport_trace::point(&boundary.point),
                "end": transport_trace::point(&center),
                "waypoints": waypoints.len(),
                "dim": system.dimension(),
                "order": options.series_order,
                "bits": p.bits,
                "steps": diagnostics.steps,
                "rejected": diagnostics.rejected_steps,
                "predicates": diagnostics.predicate_evaluations,
                "seconds": started.map_or(0.0, |t| t.elapsed().as_secs_f64()),
            })
        });
    }
    Ok((
        FlowResult {
            point: center,
            values,
            diagnostics,
        },
        state,
    ))
}

pub(crate) fn plan_path(
    p: Precision,
    poles: &[C],
    start: &C,
    end: &C,
    side: i64,
) -> Result<Vec<C>> {
    if ![-1, 1].contains(&side) || !p.finite(start) || !p.finite(end) {
        return Err(Error::InvalidInput(
            "invalid contour endpoints or side".into(),
        ));
    }
    let mut disks = Vec::new();
    for (i, pole) in poles.iter().enumerate() {
        let mut radius = p.norm(&p.sub(start, pole));
        let end_distance = p.norm(&p.sub(end, pole));
        if end_distance < radius {
            radius = end_distance;
        }
        if radius == p.real(0) {
            return Err(Error::InvalidInput("contour endpoint is a pole".into()));
        }
        for (j, other) in poles.iter().enumerate() {
            if i != j && pole != other {
                let distance = p.norm(&p.sub(pole, other));
                if distance < radius {
                    radius = distance;
                }
            }
        }
        disks.push((pole, radius / 4));
    }
    let mut segments = vec![(start.clone(), end.clone())];
    let mut output = Vec::new();
    let mut iterations = 0;
    while let Some((a, b)) = segments.pop() {
        iterations += 1;
        if iterations > 4096 {
            return Err(Error::Limit(
                "contour planning exceeds 4096 subdivisions".into(),
            ));
        }
        let delta = p.sub(&b, &a);
        let length = p.norm(&delta);
        if length == p.real(0) {
            output.push(b);
            continue;
        }
        let obstruction = disks
            .iter()
            .filter_map(|(pole, radius)| {
                let t = p.div(&p.sub(pole, &a), &delta).re;
                if t <= p.real(0) || t >= p.real(1) {
                    return None;
                }
                let projection = p.add(&a, &p.mul(&delta, &C::new(t.clone(), p.real(0))));
                (p.norm(&p.sub(pole, &projection)) < *radius).then_some((t, *pole, radius))
            })
            .min_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
        if let Some((_, pole, radius)) = obstruction {
            let normal = p.div(
                &p.mul(&delta, &p.complex(0, side)),
                &C::new(length, p.real(0)),
            );
            let waypoint = p.add(
                pole,
                &p.mul(&normal, &C::new(radius.clone() * 2, p.real(0))),
            );
            segments.push((waypoint.clone(), b));
            segments.push((a, waypoint));
        } else {
            output.push(b);
        }
    }
    Ok(output)
}

pub(crate) fn evaluate_taylor(
    p: Precision,
    coefficients: &[Vec<C>],
    h: &C,
) -> (Vec<C>, Vec<Float>) {
    let n = coefficients[0].len();
    let mut tail = vec![p.real(0); n];
    let start = coefficients
        .len()
        .saturating_sub(step_prediction::TAIL_TERMS);
    #[cfg(feature = "native")]
    let out = if let Some(out) = fixed_taylor(p, coefficients, h, false) {
        out
    } else {
        use crate::numeric::kernel::{Kernel, Raw};
        let mut kernel = Kernel::new(p);
        let mut out = (0..n).map(|_| Raw::zero(p)).collect::<Vec<_>>();
        for row in coefficients.iter().rev() {
            // Index like the allocating loop: a short row panics, never
            // truncates.
            for (i, sum) in out.iter_mut().enumerate() {
                kernel.horner(sum, h, &row[i]);
            }
        }
        out.into_iter().map(Raw::into_complex).collect::<Vec<_>>()
    };
    #[cfg(not(feature = "native"))]
    let out = {
        let mut out = vec![p.zero(); n];
        for k in (0..coefficients.len()).rev() {
            for i in 0..n {
                out[i] = p.add(&p.mul(&out[i], h), &coefficients[k][i]);
            }
        }
        out
    };
    let mut power = p.powi(h, start as i64);
    for row in coefficients.iter().skip(start) {
        for (i, c) in row.iter().enumerate() {
            tail[i] += p.norm(&p.mul(c, &power));
        }
        power = p.mul(&power, h);
    }
    (out, tail)
}

#[cfg(all(test, feature = "native"))]
#[path = "ode/taylor_fixed_tests.rs"]
mod taylor_fixed_tests;

#[cfg(test)]
mod recurrence_tests {
    use super::*;

    /// The last trial a global predicate budget allows is never screened: it
    /// gets the complete whole-segment bound instead of an accuracy
    /// rejection that could only be followed by a budget failure.
    #[test]
    fn the_last_global_predicate_is_never_screened() {
        assert!(screens_trial(0, 1, 2));
        assert!(!screens_trial(0, 1, 1));
        assert!(!screens_trial(3, 8192, 8192));
        assert!(screens_trial(3, 8191, 8192));
        assert!(!screens_trial(LOCAL_TRIALS - 1, 1, 8192));
    }

    #[test]
    fn denominator_factor_cache_retains_native_content_and_multiplicity() {
        let polynomial: RationalPolynomial<IntegerRing, u16> =
            parse!("-42*(factor_cache_x-1)^7*(factor_cache_x+2)^3")
                .try_to_rational_polynomial(&Q, &Z, None)
                .unwrap();
        let mut cache = ahash::HashMap::default();
        let factors = denominator_factors(&polynomial.numerator, &mut cache).unwrap();
        let again = denominator_factors(&polynomial.numerator, &mut cache).unwrap();
        assert!(Arc::ptr_eq(&factors, &again));
        assert_eq!(cache.len(), 1);
        assert!(factors.iter().any(|(_, multiplicity)| *multiplicity == 7));
        assert!(factors.iter().any(|(_, multiplicity)| *multiplicity == 3));
        assert_eq!(
            factors
                .iter()
                .fold(polynomial.numerator.one(), |out, (factor, multiplicity)| {
                    out * &factor.pow(*multiplicity)
                }),
            polynomial.numerator
        );
    }

    #[test]
    fn large_exact_row_clearing_preserves_the_connection() -> Result<()> {
        // Each source coefficient fits in double's exponent range, but clearing
        // the two denominators creates coefficients of order 10^400. Collection
        // must remain exact regardless of this intermediate normalization.
        let x = symbol!("large_cleared_row::x");
        let epsilon = Atom::var(symbol!("large_cleared_row::eps"));
        let large = Atom::num(Integer::from(10).pow(200));
        let source = DifferentialSystem {
            variable: x,
            matrix: vec![
                vec![
                    Atom::Zero,
                    &large * (&epsilon + Atom::num(1)) / (&large + Atom::var(x)),
                    &large / (&large + Atom::num(1) + Atom::var(x)),
                ],
                vec![Atom::Zero; 3],
                vec![Atom::Zero; 3],
            ],
        };
        for working in [40, 80] {
            let p = Precision::decimal(working)?;
            let system = source.compile(
                p,
                &ahash::HashMap::from_iter([(epsilon.clone(), p.scale(&p.i(1), 1, 2))]),
            )?;
            assert_eq!(system.polynomial_rows[0].entries.len(), 2);
            let values = vec![p.zero(), p.i(1), p.i(1)];
            for center in [p.zero(), p.complex(0, -79_245)] {
                let actual = system.taylor(&center, &values, 8)?;
                let expected = rational_series_taylor(&system, &center, &values, 8)?;
                for (a, b) in actual.iter().flatten().zip(expected.iter().flatten()) {
                    assert!(p.close(a, b, working - 10), "{a} != {b}");
                }
            }
            let result = system.transport(
                &BoundaryData {
                    point: p.zero(),
                    values,
                },
                &[p.i(1)],
                &FlowOptions {
                    digits: 20,
                    guard_digits: working - 20,
                    series_order: 8,
                    ..Default::default()
                },
                &RunContext::default(),
            )?;
            // Integrating each positive rational term from 0 to 1 bounds the
            // difference from 5/2 by 3/10^200, far below either check tolerance.
            assert!(p.close(&result.values[0], &p.scale(&p.i(5), 1, 2), working - 10));
        }
        Ok(())
    }

    // Independent reference recurrence: first expand each rational matrix entry,
    // then match coefficients of y' = M y without clearing denominators.
    fn rational_series_taylor(
        system: &CompiledSystem,
        center: &C,
        values: &[C],
        order: usize,
    ) -> Result<Vec<Vec<C>>> {
        let p = system.p;
        let matrix = system
            .matrix
            .iter()
            .map(|row| {
                row.iter()
                    .map(|entry| entry.series(p, center, order.saturating_sub(1)))
                    .collect::<Result<Vec<_>>>()
            })
            .collect::<Result<Vec<_>>>()?;
        let mut y = vec![vec![p.zero(); values.len()]; order + 1];
        y[0] = values.to_vec();
        for k in 0..order {
            for (i, row) in matrix.iter().enumerate() {
                let mut sum = p.zero();
                for (j, entry) in row.iter().enumerate() {
                    for (l, a) in entry.iter().enumerate().take(k + 1) {
                        sum = p.add(&sum, &p.mul(a, &y[k - l][j]));
                    }
                }
                y[k + 1][i] = p.scale(&sum, 1, (k + 1) as i64);
            }
        }
        Ok(y)
    }

    #[cfg(feature = "native")]
    fn same_bits(a: &C, b: &C) -> bool {
        [(&a.re, &b.re), (&a.im, &b.im)].into_iter().all(|(a, b)| {
            a.prec() == b.prec()
                && a.as_raw().is_nan() == b.as_raw().is_nan()
                && a.as_raw().is_sign_negative() == b.as_raw().is_sign_negative()
                && (a.as_raw().is_nan() || a.as_raw() == b.as_raw())
        })
    }

    #[cfg(feature = "native")]
    fn kernel_test_system(p: Precision) -> CompiledSystem {
        let x = Atom::var(symbol!("kernel_recurrence_x"));
        let epsilon = Atom::var(symbol!("kernel_recurrence_eps"));
        let first = &x - Atom::num(1);
        let second = &x + Atom::num(2);
        let i = Atom::var(crate::family::imaginary_parameter());
        DifferentialSystem {
            variable: symbol!("kernel_recurrence_x"),
            matrix: vec![
                vec![
                    (x.clone().pow(3) + Atom::num(2)) / first.clone().pow(2),
                    &epsilon / &second,
                    Atom::new(),
                    (&i * &x + Atom::num(3)) / (&x * &x + Atom::num(5)),
                ],
                vec![Atom::num(1) / (&first * &second), Atom::new(), x.clone().pow(7), Atom::new()],
                vec![Atom::new(); 4],
                vec![Atom::new(), &i / &first, Atom::num(-7) / Atom::num(3), &epsilon * &x],
            ],
        }
        .compile(
            p,
            &ahash::HashMap::from_iter([(epsilon, p.rational(&Rational::from((1, 37))))]),
        )
        .unwrap()
    }

    #[cfg(feature = "native")]
    #[test]
    fn native_recurrence_and_sparse_rhs_match_allocating_references() {
        for bits in [53, 201, 933] {
            let p = Precision { bits };
            let system = kernel_test_system(p);
            let wide = Precision { bits: bits + 37 };
            let mut values = vec![
                p.complex(1, -2),
                p.zero(),
                wide.rational(&Rational::from((-5, 3))),
                p.parse("0.25", "-0").unwrap(),
            ];
            values[1].re = -values[1].re.clone();
            for center in [
                p.zero(),
                p.rational(&Rational::from((1, 3))),
                p.complex(0, -3),
                p.parse("-0.5", "0.75").unwrap(),
            ] {
                for order in [0, 1, 7, 30] {
                    // The MPFR kernel; the fixed-width one has its own tests.
                    let actual = system
                        .taylor_recurrence_with(&center, &values, order, 1, false)
                        .unwrap();
                    let (y, derivative) =
                        system.taylor_recurrence_reference(&center, &values, order, 1).unwrap();
                    for (a, b) in actual.coefficients.iter().flatten().zip(y.iter().flatten()) {
                        assert!(same_bits(a, b), "{a:?} != {b:?}");
                    }
                    for (a, b) in actual.derivative.iter().flatten().zip(derivative.iter().flatten()) {
                        assert!(same_bits(a, b));
                    }
                    // The MPFR Horner kernel, which rounds like the fold.
                    FORCE_MPFR_HORNER.with(|force| force.set(true));
                    let (tail_values, _) = evaluate_taylor(p, &actual.coefficients, &center);
                    FORCE_MPFR_HORNER.with(|force| force.set(false));
                    let reference = actual.coefficients.iter().rev().fold(
                        vec![p.zero(); values.len()],
                        |sum, row| sum.iter().zip(row).map(|(s, c)| p.add(&p.mul(s, &center), c)).collect(),
                    );
                    for (a, b) in tail_values.iter().zip(&reference) {
                        assert!(same_bits(a, b));
                    }
                }
                // Points near and at poles, a zero, and nonfinite values.
                for point in [
                    center.clone(),
                    p.i(1),
                    p.i(-2),
                    p.complex(0, 0),
                    p.parse("0", "2.2360679774997896964091736687").unwrap(),
                ] {
                    let chart = OrdinaryResidualChart::Complete(
                        RationalResidualChart::new_with_options(
                            p,
                            &system.exact_source_rows,
                            &center,
                            &[values.clone()],
                            1,
                            &FlowOptions::default(),
                            &RunContext::default(),
                        )
                        .unwrap(),
                    );
                    let mut infinite = values.clone();
                    infinite[2].re = Float::with_val(bits, f64::INFINITY);
                    for values in [&values, &infinite] {
                        let actual = SeriesSystem::rhs(&system, &point, values, &chart);
                        let expected = system.dense_rhs(&point, values);
                        match (actual, expected) {
                            (Ok(a), Ok(b)) => {
                                for (a, b) in a.iter().zip(&b) {
                                    assert!(same_bits(a, b), "{a:?} != {b:?}");
                                }
                            }
                            (Err(a), Err(b)) => assert_eq!(a.to_string(), b.to_string()),
                            (a, b) => panic!("{a:?} versus {b:?}"),
                        }
                    }
                }
            }
            assert!(SeriesSystem::rhs(&system, &p.i(1), &values, &OrdinaryResidualChart::Complete(
                RationalResidualChart::new_with_options(
                    p, &system.exact_source_rows, &p.zero(), &[values.clone()], 1,
                    &FlowOptions::default(), &RunContext::default(),
                ).unwrap(),
            )).is_err());
        }
    }

    #[test]
    #[should_panic(expected = "index out of bounds")]
    fn short_taylor_rows_panic_instead_of_truncating() {
        // Both backends index each row like the allocating loop. Truncating
        // `[[1], [], [1]]` at h = 2 would silently return 3.
        let p = Precision { bits: 53 };
        let _ = evaluate_taylor(p, &[vec![p.i(1)], vec![], vec![p.i(1)]], &p.i(2));
    }

    #[cfg(feature = "native")]
    #[test]
    fn sparse_rhs_keeps_the_sign_of_an_underflowed_partial_sum() {
        // An exact sum of two nonzero products can underflow to -0; adding
        // the next structural +0 product must then give +0, as the dense fold
        // does. Witness: 53 bits, default range, m = next_up(0), q = next_up(m).
        let p = Precision { bits: 53 };
        let x = symbol!("kernel_signed_zero_x");
        let one = || Atom::num(1);
        let system = DifferentialSystem {
            variable: x,
            matrix: vec![
                vec![one(), one(), Atom::new(), Atom::new()],
                vec![Atom::new(); 4],
                vec![Atom::new(); 4],
                vec![Atom::new(); 4],
            ],
        }
        .compile(p, &Default::default())
        .unwrap();
        let mut m = rug::Float::new(53);
        m.next_up();
        let mut q = m.clone();
        q.next_up();
        let (m, q) = (Float::from_raw(m), Float::from_raw(q));
        let zero = || Float::with_val(53, 0);
        let real = |a: Float| C::new(a, zero());
        let imaginary = |a: Float| C::new(zero(), a);
        let point = p.zero();
        let chart = OrdinaryResidualChart::Complete(
            RationalResidualChart::new_with_options(
                p,
                &system.exact_source_rows,
                &point,
                &[vec![p.zero(); 4]],
                1,
                &FlowOptions::default(),
                &RunContext::default(),
            )
            .unwrap(),
        );
        let pole = NumericRational {
            numerator: vec![p.i(1)],
            denominator: vec![p.zero(), p.i(1)],
        };
        let mut witnessed = 0;
        for imaginary_part in [false, true] {
            let component = |a: Float| if imaginary_part { imaginary(a) } else { real(a) };
            for last in [1, -1] {
                for denominator in [1, -1, 3, -5] {
                    for with_pole in [false, true] {
                        let mut system = system.clone();
                        system.matrix[0][2].denominator = vec![p.i(denominator)];
                        assert!(system.matrix[0][2].is_structural_zero(p));
                        if with_pole {
                            system.matrix[0][3] = pole.clone();
                        }
                        let values = vec![
                            component(m.clone()),
                            component(-q.clone()),
                            p.i(last),
                            p.i(1),
                        ];
                        let sparse = SeriesSystem::rhs(&system, &point, &values, &chart);
                        let dense = system.dense_rhs(&point, &values);
                        match (sparse, dense) {
                            (Ok(sparse), Ok(dense)) => {
                                assert!(!with_pole);
                                for (a, b) in sparse.iter().zip(&dense) {
                                    assert!(same_bits(a, b), "{a:?} != {b:?}");
                                }
                                // The witness: the first two products leave -0.
                                let part = if imaginary_part { &dense[0].im } else { &dense[0].re };
                                assert!(part.is_zero());
                                witnessed += 1;
                            }
                            (Err(a), Err(b)) => {
                                assert!(with_pole);
                                assert_eq!(a.to_string(), b.to_string());
                            }
                            (a, b) => panic!("{a:?} versus {b:?}"),
                        }
                    }
                }
            }
        }
        assert_eq!(witnessed, 16);
        // Astra's case: last value +1 over +1 turns the -0 into +0.
        let values = vec![real(m.clone()), real(-q.clone()), p.i(1), p.i(1)];
        let dense = system.dense_rhs(&point, &values).unwrap();
        assert!(dense[0].re.is_zero() && !dense[0].re.is_sign_negative());
        let sparse = SeriesSystem::rhs(&system, &point, &values, &chart).unwrap();
        assert!(sparse[0].re.is_zero() && !sparse[0].re.is_sign_negative());
    }

    #[test]
    fn cleared_recurrence_matches_rational_series_at_complex_centers() {
        let p = Precision::decimal(80).unwrap();
        let x = Atom::var(symbol!("recurrence_x"));
        let epsilon = Atom::var(symbol!("recurrence_eps"));
        let first = &x - Atom::num(1);
        let second = &x + Atom::num(2);
        let system = DifferentialSystem {
            variable: symbol!("recurrence_x"),
            matrix: vec![
                vec![
                    (x.clone().pow(3) + Atom::num(2)) / first.clone().pow(2),
                    &epsilon / &second,
                    Atom::new(),
                ],
                vec![Atom::num(1) / (&first * &second), Atom::new(), x.pow(20)],
                vec![Atom::new(); 3],
            ],
        }
        .compile(
            p,
            &ahash::HashMap::from_iter([(epsilon, p.rational(&Rational::from((1, 37))))]),
        )
        .unwrap();
        assert_eq!(system.polynomial_rows[0].denominator.len(), 4);
        assert_eq!(system.polynomial_rows[0].entries.len(), 2);
        assert!(system.polynomial_rows[2].entries.is_empty());
        let values = vec![p.i(2), p.complex(3, 1), p.i(7)];
        for center in [p.zero(), p.parse("0.375", "0.25").unwrap()] {
            for order in [0, 1, 12, 32] {
                let finite = system.taylor(&center, &values, order).unwrap();
                let reference = rational_series_taylor(&system, &center, &values, order).unwrap();
                for (a, b) in finite.iter().flatten().zip(reference.iter().flatten()) {
                    assert!(p.close(a, b, 65), "order {order}: {a} != {b}");
                }
                assert!(finite.iter().skip(1).all(|row| row[2] == p.zero()));
            }
        }
        assert!(matches!(
            system.taylor(&p.i(1), &values, 12),
            Err(Error::Numerical(_))
        ));
    }

    #[test]
    fn sparse_channels_match_independent_augmented_rational_recurrence() {
        let p = Precision::decimal(80).unwrap();
        let x = symbol!("channel_recurrence_x");
        // Noncommuting, nonzero A_0, A_1 and A_2 prevent a canonical-only
        // implementation or reversed epsilon indexing from passing this check.
        let matrices = [
            vec![
                vec![parse!("1/(channel_recurrence_x-1)"), Atom::one()],
                vec![Atom::new(), parse!("channel_recurrence_x")],
            ],
            vec![
                vec![Atom::new(), parse!("1/(channel_recurrence_x+2)^2")],
                vec![parse!("channel_recurrence_x^3"), Atom::new()],
            ],
            vec![
                vec![
                    parse!("(channel_recurrence_x+1)/(channel_recurrence_x-1)"),
                    Atom::new(),
                ],
                vec![Atom::one(), Atom::num(2)],
            ],
        ];
        let rows = (0..2)
            .map(|i| matrices.iter().flat_map(|m| m[i].clone()).collect())
            .collect::<Vec<Vec<Atom>>>();
        let compiled = compile_rows(x, &rows, p, &Default::default()).unwrap();
        let mut lifted = vec![vec![Atom::new(); 6]; 6];
        for e in 0..3 {
            for (shift, matrix) in matrices.iter().enumerate().take(e + 1) {
                for i in 0..2 {
                    for j in 0..2 {
                        lifted[e * 2 + i][(e - shift) * 2 + j] = matrix[i][j].clone();
                    }
                }
            }
        }
        let reference = DifferentialSystem {
            variable: x,
            matrix: lifted,
        }
        .compile(p, &Default::default())
        .unwrap();
        let values = vec![p.i(2), p.complex(3, 1), p.i(-1), p.i(7), p.zero(), p.i(11)];
        for center in [p.zero(), p.parse("0.375", "0.25").unwrap()] {
            for order in [0, 1, 6, 17] {
                let sparse = compiled
                    .taylor_channels(&center, &values, order, 3)
                    .unwrap();
                let dense = rational_series_taylor(&reference, &center, &values, order).unwrap();
                for (a, b) in sparse.iter().flatten().zip(dense.iter().flatten()) {
                    assert!(p.close(a, b, 65), "order {order}: {a} != {b}");
                }
            }
        }
        assert!(matches!(
            compiled.taylor_channels(&p.i(1), &values, 6, 3),
            Err(Error::Numerical(_))
        ));
        assert!(matches!(
            compiled.taylor_channels(&p.zero(), &values, 6, 2),
            Err(Error::InvalidInput(_))
        ));
    }

    #[test]
    fn polynomial_clearing_reports_degree_overflow() {
        let a: RationalPolynomial<IntegerRing, u16> = parse!("overflow_x^40000")
            .try_to_rational_polynomial(&Q, &Z, None)
            .unwrap();
        assert!(matches!(
            multiply_polynomials(&a.numerator, &a.numerator),
            Err(Error::Limit(_))
        ));
    }
}

#[cfg(test)]
#[path = "ode/source_tests.rs"]
mod source_tests;

#[cfg(test)]
#[path = "ode/endpoint_tests.rs"]
mod endpoint_tests;

#[cfg(test)]
#[path = "ode/exclusion_tests.rs"]
mod exclusion_tests;

#[cfg(test)]
#[path = "ode/prepared_tests.rs"]
mod prepared_tests;

#[cfg(test)]
#[path = "ode/high_order_tests.rs"]
mod high_order_tests;

#[cfg(test)]
#[path = "ode/transport_accuracy_tests.rs"]
mod transport_accuracy_tests;

#[cfg(test)]
#[path = "ode/step_size_tests.rs"]
mod step_size_tests;

#[cfg(all(test, feature = "native"))]
#[path = "ode/prediction_tests.rs"]
mod prediction_tests;
