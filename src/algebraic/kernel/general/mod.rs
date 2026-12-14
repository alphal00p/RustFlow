//! Numerical kernel of a general algebraic connection.
//!
//! [`CanonicalKernel`](super::CanonicalKernel) requires a connection in
//! canonical d-log form. [`AlgebraicKernel`] transports along straight segments,
//! real or complex, in one numerical pass as well, for connections
//! `A = sum_j epsilon^j A_j` with entries rational in the variables and registered
//! square roots, including `A_0 != 0`.
//!
//! The path-independent exact data are extracted once per system by
//! [`AlgebraicKernel::new`]: every entry as products of registered roots times
//! integer polynomials over irreducible factors (see
//! [`ExactConnection`](super::super::connection::ExactConnection)). For one
//! segment, the polynomials are restricted exactly to the segment parameter with
//! integer arithmetic, the singular points are decided exactly and their distances
//! computed, as for canonical systems. At every chart center the restricted
//! polynomials are Taylor-shifted exactly and rounded once; the series of the
//! entries follow by products with series of root products and divisions by the
//! factors in double-double or multiprecision arithmetic. The recurrence
//! `(k + 1) Y_(e, k + 1) = sum_(o <= e) sum_l A_(o, l) Y_(e - o, k - l)` gives the
//! solution.
//!
//! The error estimate is that of one pass. The truncation of a chart is bounded
//! on the whole step by the products of the connection and the solution that the
//! recurrence leaves out, and by the remainders of the entries' series, which follow
//! from those of every product, quotient and square root (see [`series`]); the rounding
//! of the entries, of the recurrence and of the evaluation is added. Local and
//! inherited errors are propagated by the smaller of two bounds for every
//! coefficient: a componentwise one in the order of the dependencies, with block
//! propagators or Gronwall bounds inside the strongly connected blocks of `A_0`
//! (see [`growth`]), and one by signed propagators of the whole connection (see
//! [`propagator`]). `docs/algebraic-kernel.md` records the method, its scope and
//! its tests.
// Error bounds are compared so that a NaN fails the test: `!(bound <= limit)`.
#![allow(clippy::neg_cmp_op_on_partial_ord)]
use super::super::connection::{ExactConnection, Radicand};
use super::super::segment::{Segment, gaussian_coordinates, shifted};
use super::super::{AlgebraicKinematicSystem, PreparedAlgebraicConnection};
use super::*;
use crate::Progress;
use std::sync::{Arc, OnceLock};
use symbolica::domains::float::RoundingDirection::Nearest;

mod chart;
mod growth;
mod limbs;
mod path;
mod propagator;
mod real;
mod rows;
mod series;

use chart::{ORDER_RESERVE_DIGITS, Run, Steps};
use growth::{Blocks, ErrorState};
use limbs::LimbArithmetic;
pub use path::{ImaginaryDirection, PathPrescription, PlannedCrossing, PlannedPath, SideRule};
use propagator::{Closure, SignedState, smaller};
use real::RealArithmetic;
pub use rows::{LaurentEndpoint, MAX_LAURENT_POLE_ORDER, RegularEndpoint};
use series::{Dyadic, Numbers};

/// What one run tells [`AlgebraicKernel::transport`] besides its result.
#[derive(Debug, Default)]
struct Report {
    /// Relaxations of the local budget.
    relaxations: std::cell::Cell<usize>,
    /// Largest error estimate of a coefficient, on the scale
    /// `max(1, |coefficient|)`, in all and from the inherited boundary error
    /// alone. Set by a run that reached the end.
    estimate: std::cell::Cell<Option<f64>>,
    inherited: std::cell::Cell<f64>,
    /// Whether the rounding of the charts exceeds their truncation.
    rounded: std::cell::Cell<bool>,
}

/// Repetitions of a run with a tighter local budget, where its estimate misses the
/// request by the amplification of local errors alone.
const MAX_BUDGET_TIGHTENINGS: usize = 3;

/// Limbs of the fixed-size arithmetic that holds `bits` bits and every number of
/// a boundary, if there is one: beyond it, and for numbers of extreme size, MPFR
/// numbers are used.
fn fixed_size_limbs(bits: u32, request: &KernelRequest<'_>) -> Option<usize> {
    let limbs = [3, 4, 5, 6, 8].into_iter().find(|&limbs| {
        let held = match limbs {
            3 => RealArithmetic::bits(LimbArithmetic::<3>),
            4 => RealArithmetic::bits(LimbArithmetic::<4>),
            5 => RealArithmetic::bits(LimbArithmetic::<5>),
            6 => RealArithmetic::bits(LimbArithmetic::<6>),
            _ => RealArithmetic::bits(LimbArithmetic::<8>),
        };
        bits <= held
    })?;
    let moderate = |value: &Float| {
        let exponent = value.as_raw().get_exp().unwrap_or(0);
        exponent.unsigned_abs() < 100_000
    };
    request
        .coefficients
        .iter()
        .flatten()
        .all(|value| moderate(&value.re) && moderate(&value.im))
        .then_some(limbs)
}

/// One straight segment with everything that is exact about it.
struct Line<'a> {
    segment: Segment<'a>,
    singularities: Singularities,
}

/// A boundary and the part of its errors that earlier segments of a path have
/// added.
struct Boundary<'a> {
    request: &'a KernelRequest<'a>,
    transport_errors: Option<&'a [Vec<Float>]>,
    /// The steps of the whole path.
    steps: &'a Steps,
}

/// Diagnostics of a path from those of its first segments and of the next one.
fn joined(first: &KernelDiagnostics, next: &KernelDiagnostics) -> KernelDiagnostics {
    KernelDiagnostics {
        steps: first.steps + next.steps,
        rejected_steps: first.rejected_steps + next.rejected_steps,
        working_bits: first.working_bits.max(next.working_bits),
        budget_digits: first.budget_digits.min(next.budget_digits),
        series_order: first.series_order.max(next.series_order),
        largest_step_ratio: first.largest_step_ratio.max(next.largest_step_ratio),
        integrated_norm: first.integrated_norm + next.integrated_norm,
        amplification: first.amplification * next.amplification,
        inherited_error: first.inherited_error,
        truncation_error: first.truncation_error + next.truncation_error,
        rounding_error: first.rounding_error + next.rounding_error,
        precision_escalations: first.precision_escalations + next.precision_escalations,
        budget_relaxations: first.budget_relaxations + next.budget_relaxations,
        row_form_expansions: first.row_form_expansions + next.row_form_expansions,
        row_form_fallbacks: first.row_form_fallbacks + next.row_form_fallbacks,
        row_form_widened: first.row_form_widened + next.row_form_widened,
    }
}

/// The zeros of the restrictions of all singular polynomials. A zero on the
/// closed segment rejects the path.
fn singularities_of(segment: &Segment<'_>, context: &RunContext) -> Result<Singularities> {
    Singularities::of_lines(
        "connection",
        segment.singular.iter().map(|(real, imaginary)| {
            let zero = Integer::zero();
            (0..real.len().max(imaginary.len()))
                .map(|power| {
                    let part =
                        |line: &[Integer]| Rational::from(line.get(power).unwrap_or(&zero).clone());
                    (part(real), part(imaginary))
                })
                .collect()
        }),
        true,
        context,
    )
}

fn nonfinite_account() -> Error {
    Error::Numerical(
        "nonfinite error account in an algebraic kernel chart: beyond the binary64 range".into(),
    )
}

fn nonfinite_value() -> Error {
    Error::Numerical(
        "nonfinite value in algebraic kernel transport: beyond the binary64 range of its error accounts"
            .into(),
    )
}

/// How a product of registered roots becomes a series.
#[derive(Debug)]
struct MonomialPlan {
    /// Roots of complex radicands in the product.
    complex: Vec<usize>,
    /// Index into [`AlgebraicKernel::root_products`] of the product of the
    /// square roots of real factors, if there is one.
    product: Option<usize>,
}

/// Path-independent data of the numerical kernel of one algebraic system.
///
/// Construction performs the exact preparation of the system once (see
/// [`AlgebraicKinematicSystem::prepare_connection`]); the result is immutable
/// and can be shared by reference between threads.
#[derive(Debug)]
pub struct AlgebraicKernel {
    connection: Arc<ExactConnection>,
    /// `connection.positions[rows[i]]` are the nonzero positions of row `i`.
    rows: Vec<Range<usize>>,
    blocks: Blocks,
    /// For every number of epsilon orders of a request, the dependencies of every
    /// row, for the signed propagators; `None` for systems whose propagators are
    /// too large.
    closures: Vec<OnceLock<Option<Closure>>>,
    /// Largest power of every factor in the denominator of a term.
    largest_powers: Vec<u32>,
    /// Series of the entries on real segments.
    real_plan: Plan,
    /// Series of the entries on complex segments, where every root is followed
    /// by its value.
    complex_plan: Plan,
    /// Products of square roots of factors: an earlier product, if any, times
    /// the square root of one factor.
    root_products: Vec<(Option<usize>, usize)>,
}

/// How the terms of the connection become series in a chart.
#[derive(Debug)]
struct Plan {
    /// Factors whose series a chart needs.
    used_factors: Vec<bool>,
    /// Powers of the factors in the denominator of every term after its root
    /// product has absorbed the factors of even power.
    term_powers: Vec<Vec<(usize, i32)>>,
    /// Rounded operations that form the constant of every term: its rational
    /// number, the values of the factors and roots, and their products.
    operations: Vec<f64>,
    monomials: Vec<MonomialPlan>,
}

impl AlgebraicKernel {
    /// Extract the exact data of `system` for `orders` epsilon orders. The
    /// conversions of the matrix entries run on up to `workers` threads; more
    /// than one requires a Symbolica licence.
    pub fn new(
        system: &AlgebraicKinematicSystem,
        orders: usize,
        workers: usize,
        context: &RunContext,
    ) -> Result<Self> {
        Ok(Self::from_connection(Arc::new(ExactConnection::new(
            system, orders, workers, context,
        )?)))
    }

    /// The kernel of an exact preparation that is already available.
    pub fn from_prepared(prepared: &PreparedAlgebraicConnection) -> Self {
        Self::from_connection(prepared.connection())
    }

    fn from_connection(connection: Arc<ExactConnection>) -> Self {
        let mut rows = Vec::with_capacity(connection.dimension);
        let mut next = 0;
        for row in 0..connection.dimension {
            let start = next;
            while connection
                .positions
                .get(next)
                .is_some_and(|position| position.row == row)
            {
                next += 1;
            }
            rows.push(start..next);
        }
        let mut depends = vec![Vec::new(); connection.dimension];
        for position in &connection.positions {
            if position.order == 0 {
                depends[position.row].push(position.column);
            }
        }
        // Every root of a real radicand is a product of square roots of
        // factors; factors of even power leave the square root.
        let mut root_products = Vec::<(Option<usize>, usize)>::new();
        let mut product_index = BTreeMap::<Vec<usize>, usize>::new();
        let mut even_powers = Vec::with_capacity(connection.monomials.len());
        let mut used_factors = vec![false; connection.factors.len()];
        let monomials = connection
            .monomials
            .iter()
            .map(|monomial| {
                let mut powers = BTreeMap::<usize, i32>::new();
                let mut complex = Vec::new();
                for &root in monomial {
                    match &connection.roots[root].radicand {
                        Radicand::Real { factors, .. } => {
                            for &(factor, power) in factors {
                                *powers.entry(factor).or_default() += power;
                            }
                        }
                        Radicand::Complex { .. } => complex.push(root),
                    }
                }
                let odd = powers
                    .iter()
                    .filter(|(_, power)| power.rem_euclid(2) == 1)
                    .map(|(&factor, _)| factor)
                    .collect::<Vec<_>>();
                let mut product = None;
                for length in 1..=odd.len() {
                    used_factors[odd[length - 1]] = true;
                    product = Some(*product_index.entry(odd[..length].to_vec()).or_insert_with(
                        || {
                            root_products.push((product, odd[length - 1]));
                            root_products.len() - 1
                        },
                    ));
                }
                even_powers.push(
                    powers
                        .into_iter()
                        .map(|(factor, power)| (factor, power.div_euclid(2)))
                        .filter(|(_, power)| *power != 0)
                        .collect::<Vec<_>>(),
                );
                MonomialPlan { complex, product }
            })
            .collect();
        let mut largest_powers = vec![0_u32; connection.factors.len()];
        let term_powers = connection
            .terms
            .iter()
            .map(|term| {
                let mut powers = BTreeMap::<usize, i32>::new();
                for &(factor, power) in &term.denominator {
                    largest_powers[factor] = largest_powers[factor].max(power);
                    *powers.entry(factor).or_default() += power as i32;
                }
                for &(factor, power) in &even_powers[term.monomial] {
                    *powers.entry(factor).or_default() -= power;
                }
                powers.retain(|_, power| *power != 0);
                for &factor in powers.keys() {
                    used_factors[factor] = true;
                }
                powers.into_iter().collect()
            })
            .collect();
        for root in &connection.roots {
            if let Radicand::Complex { denominator, .. } = &root.radicand {
                for &(factor, _) in denominator {
                    used_factors[factor] = true;
                }
            }
        }
        // A conversion and a product or quotient for every power of a factor,
        // and a few operations for every constant, square root and product.
        let root_operations = connection
            .roots
            .iter()
            .map(|root| {
                let powers = match &root.radicand {
                    Radicand::Real { factors, .. } => factors
                        .iter()
                        .map(|(_, power)| u64::from(power.unsigned_abs()))
                        .sum::<u64>(),
                    Radicand::Complex { denominator, .. } => denominator
                        .iter()
                        .map(|(_, power)| u64::from(*power))
                        .sum::<u64>(),
                };
                24 + 2 * powers
            })
            .collect::<Vec<_>>();
        let operations = connection
            .terms
            .iter()
            .map(|term| {
                let roots = connection.monomials[term.monomial]
                    .iter()
                    .map(|&root| root_operations[root])
                    .sum::<u64>();
                let powers = term
                    .denominator
                    .iter()
                    .map(|(_, power)| u64::from(*power))
                    .sum::<u64>();
                (16 + roots + 3 * powers).max(128) as f64
            })
            .collect::<Vec<f64>>();
        // On a complex segment every root is followed by its value, and every
        // factor of a denominator or of a radicand's denominator has a series.
        let mut complex_used = vec![false; connection.factors.len()];
        let complex_term_powers = connection
            .terms
            .iter()
            .map(|term| {
                term.denominator
                    .iter()
                    .map(|&(factor, power)| {
                        complex_used[factor] = true;
                        (factor, power as i32)
                    })
                    .collect()
            })
            .collect();
        for root in &connection.roots {
            match &root.radicand {
                Radicand::Real { factors, .. } => {
                    for &(factor, power) in factors {
                        if power < 0 {
                            complex_used[factor] = true;
                        }
                    }
                }
                Radicand::Complex { denominator, .. } => {
                    for &(factor, _) in denominator {
                        complex_used[factor] = true;
                    }
                }
            }
        }
        // The value of a root and its complex products cost a few operations more.
        let complex_operations = connection
            .terms
            .iter()
            .zip(&operations)
            .map(|(term, operations)| {
                operations + 16.0 * connection.monomials[term.monomial].len() as f64
            })
            .collect();
        let complex_plan = Plan {
            used_factors: complex_used,
            term_powers: complex_term_powers,
            operations: complex_operations,
            monomials: connection
                .monomials
                .iter()
                .map(|monomial| MonomialPlan {
                    complex: monomial.clone(),
                    product: None,
                })
                .collect(),
        };
        let kernel = Self {
            blocks: Blocks::new(&depends),
            closures: (0..connection.orders).map(|_| OnceLock::new()).collect(),
            rows,
            largest_powers,
            real_plan: Plan {
                used_factors,
                term_powers,
                operations,
                monomials,
            },
            complex_plan,
            root_products,
            connection,
        };
        // Requests for all orders are the rule.
        kernel.closure(kernel.connection.orders);
        kernel
    }

    /// The dependencies of a request for `count` epsilon orders. What a transport
    /// reports depends on the epsilon orders of its request, not on those that the
    /// kernel holds.
    fn closure(&self, count: usize) -> Option<&Closure> {
        self.closures[count - 1]
            .get_or_init(|| Closure::of_connection(&self.connection, count))
            .as_ref()
    }

    /// Number of master integrals.
    pub fn dimension(&self) -> usize {
        self.connection.dimension
    }

    /// Number of epsilon orders of the connection, the largest number of
    /// epsilon orders of a boundary.
    pub fn orders(&self) -> usize {
        self.connection.orders
    }

    /// The variables, in the order of the coordinates.
    pub fn variables(&self) -> &[Symbol] {
        &self.connection.variables
    }

    /// Number of nonzero positions over all epsilon orders.
    pub fn nonzero_entries(&self) -> usize {
        self.connection.positions.len()
    }

    /// Number of terms of all distinct numerator polynomials.
    pub fn numerator_terms(&self) -> usize {
        self.connection.numerator_terms()
    }

    /// Number of distinct irreducible factors of denominators and radicands.
    pub fn factor_count(&self) -> usize {
        self.connection.factors.len()
    }

    /// Number of distinct irreducible singular polynomials.
    pub fn singular_polynomials(&self) -> usize {
        self.connection.singular.len()
    }

    /// Sizes of the strongly connected blocks of `A_0` with a coupling among
    /// their own components: the blocks in which errors can grow
    /// exponentially.
    pub fn coupled_blocks(&self) -> Vec<usize> {
        self.blocks
            .blocks
            .iter()
            .enumerate()
            .filter(|(index, block)| {
                block.iter().any(|&row| {
                    self.rows[row].clone().any(|position| {
                        let position = &self.connection.positions[position];
                        position.order == 0 && self.blocks.block_of[position.column] == *index
                    })
                })
            })
            .map(|(_, block)| block.len())
            .collect()
    }

    /// Components that can be nonzero: those with a nonzero boundary
    /// coefficient and whatever they feed.
    fn active(&self, request: &KernelRequest<'_>) -> Vec<bool> {
        let n = self.connection.dimension;
        let count = request.coefficients.len();
        let mut active = request
            .coefficients
            .iter()
            .flatten()
            .map(|value| !(value.re.is_zero() && value.im.is_zero()))
            .collect::<Vec<_>>();
        for e in 0..count {
            // Blocks come after the blocks they depend on; inside a block a
            // few passes reach every component.
            for block in &self.blocks.blocks {
                for _ in 0..block.len() {
                    let mut changed = false;
                    for &row in block {
                        if active[e * n + row] {
                            continue;
                        }
                        let fed = self.rows[row].clone().any(|position| {
                            let position = &self.connection.positions[position];
                            position.order <= e
                                && active[(e - position.order) * n + position.column]
                        });
                        if fed {
                            active[e * n + row] = true;
                            changed = true;
                        }
                    }
                    if !changed {
                        break;
                    }
                }
            }
        }
        active
    }

    /// Whether the numbers of a request that a double-double run imports at
    /// its start lie in the double-double domain, component by component, as
    /// for the canonical kernel.
    /// No coordinate is imported: every polynomial is restricted exactly.
    fn request_in_domain(&self, request: &KernelRequest<'_>) -> bool {
        let floor = request.relative_floor();
        let value = |(value, error): (&C, &Float)| {
            let bound = account_f64(error) + floor;
            let component = |x: &Float| {
                let modulus = x.to_f64().abs();
                x.is_zero() || in_domain(modulus) || below_its_error(modulus, bound)
            };
            component(&value.re) && component(&value.im)
        };
        let error = |error: &Float| error.is_zero() || in_domain(error.to_f64().abs());
        request
            .coefficients
            .iter()
            .flatten()
            .zip(request.errors.iter().flatten())
            .all(value)
            && request.errors.iter().flatten().all(error)
    }

    /// Transport boundary coefficients along the straight line from
    /// `request.source` to `request.destination`.
    ///
    /// The options are read as by [`CanonicalKernel::transport`]: `digits` is
    /// the accuracy to reach on the scale `max(1, |coefficient|)`,
    /// `guard_digits` the additional digits of the local error budget of each
    /// chart, and `series_order` the largest Taylor order of a chart.
    /// Double-double arithmetic is used when
    /// `digits + guard_digits + arithmetic_guard_digits` fits it and every
    /// number lies in its domain, and multiprecision arithmetic otherwise:
    /// numbers of a fixed size of up to 508 bits, MPFR numbers beyond. A budget that
    /// rounding alone exceeds is relaxed or the arithmetic escalated, as there;
    /// a relaxed budget applies from the chart that needs it. Where the path
    /// amplifies local errors by more than the guard digits, the run is repeated
    /// with a tighter budget, see [`KernelDiagnostics::budget_digits`].
    ///
    /// The call fails with [`Error::Accuracy`] if the error estimate including
    /// the inherited boundary error misses the requested digits, with
    /// [`Error::Unsupported`] if the segment meets a singular point, with
    /// [`Error::Limit`] if `max_steps` accepted and rejected steps do not reach its
    /// end, with [`Error::InsufficientPrecision`] if the precision attempts do not
    /// suffice, and with [`Error::Numerical`] if a value or an error account of a
    /// chart is not finite.
    pub fn transport(
        &self,
        request: &KernelRequest<'_>,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<KernelSolution> {
        self.transport_path(request, &[], options, context)
    }

    /// Transport boundary coefficients along the straight segments from
    /// `request.source` through the `waypoints` to `request.destination`.
    ///
    /// Every segment is restricted exactly and tested for singular points before
    /// the first one is transported, and the errors of one segment are inherited
    /// by the next. [`KernelSolution::transport_errors`] are those of the whole
    /// path, the diagnostics cover all segments, and `max_steps` bounds the steps
    /// of all of them, those of runs that had to be repeated included. See
    /// [`Self::transport`].
    pub fn transport_path(
        &self,
        request: &KernelRequest<'_>,
        waypoints: &[BTreeMap<Symbol, Atom>],
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<KernelSolution> {
        self.validate(request, options, context)?;
        let connection = &*self.connection;
        let count = request.coefficients.len();
        let points = std::iter::once(request.source)
            .chain(waypoints)
            .chain(std::iter::once(request.destination))
            .map(|point| gaussian_coordinates(&connection.variables, point))
            .collect::<Result<Vec<_>>>()?;
        let lines = points
            .windows(2)
            .map(|ends| {
                let segment = {
                    let _stage = stage(Stage::Pullback);
                    Segment::new_gaussian(connection, &ends[0], &ends[1], count, context)?
                };
                let _stage = stage(Stage::Compilation);
                let singularities = singularities_of(&segment, context)?;
                Ok(Line {
                    segment,
                    singularities,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        // All segments and all arithmetics share the step budget.
        let steps = Steps::new(options.max_steps);
        let mut solution = None::<KernelSolution>;
        for line in &lines {
            solution = Some(match solution {
                None => self.transport_line(
                    line,
                    &Boundary {
                        request,
                        transport_errors: None,
                        steps: &steps,
                    },
                    options,
                    context,
                )?,
                Some(previous) => {
                    // The errors of the first segment are complete; the claim of the
                    // boundary limits that of the result once, not at every
                    // waypoint.
                    let request = KernelRequest::new(
                        request.source,
                        request.destination,
                        previous.germ.as_ref(),
                        &previous.coefficients,
                        &previous.errors,
                        request.verified_digits,
                    )
                    .with_complete_errors(true);
                    let mut next = self.transport_line(
                        line,
                        &Boundary {
                            request: &request,
                            transport_errors: Some(&previous.transport_errors),
                            steps: &steps,
                        },
                        options,
                        context,
                    )?;
                    next.diagnostics = joined(&previous.diagnostics, &next.diagnostics);
                    next
                }
            });
        }
        Ok(solution.expect("a path has at least one segment"))
    }

    /// Everything about a request that does not depend on its path.
    fn validate(
        &self,
        request: &KernelRequest<'_>,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<()> {
        options.validate()?;
        context.cancellation.check()?;
        let connection = &*self.connection;
        let count = request.coefficients.len();
        if count == 0
            || request
                .coefficients
                .iter()
                .any(|row| row.len() != connection.dimension)
            || request.errors.len() != count
            || request
                .errors
                .iter()
                .any(|row| row.len() != connection.dimension)
        {
            return Err(Error::InvalidInput(
                "algebraic kernel boundary dimensions".into(),
            ));
        }
        if request
            .coefficients
            .iter()
            .flatten()
            .any(|value| !value.re.is_finite() || !value.im.is_finite())
        {
            return Err(Error::InvalidInput(
                "nonfinite algebraic kernel boundary".into(),
            ));
        }
        if count > connection.orders {
            return Err(Error::InvalidInput(format!(
                "algebraic kernel holds {} epsilon orders, {count} are requested",
                connection.orders
            )));
        }
        if request.verified_digits < options.digits {
            return Err(Error::Accuracy(
                "boundary accuracy is below the requested digits".into(),
            ));
        }
        match (connection.roots.is_empty(), request.germ) {
            (true, None) => {}
            (false, Some(germ))
                if germ.sheets.len() == connection.roots.len()
                    && connection
                        .roots
                        .iter()
                        .all(|root| germ.sheets.contains_key(&root.symbol)) => {}
            _ => {
                return Err(Error::InvalidInput(
                    "algebraic root germ must name exactly the registered roots".into(),
                ));
            }
        }
        let local_digits = options
            .digits
            .checked_add(options.guard_digits)
            .ok_or_else(|| Error::Limit("working precision overflow".into()))?;
        if local_digits > MAX_LOCAL_DIGITS {
            return Err(Error::Unsupported(format!(
                "the algebraic kernel keeps its error accounts in binary64 and supports at most {MAX_LOCAL_DIGITS} digits plus guard digits; use the checked interface"
            )));
        }
        Ok(())
    }

    /// Transport along one prepared segment, in the arithmetic that the request
    /// needs.
    fn transport_line(
        &self,
        line: &Line<'_>,
        boundary: &Boundary<'_>,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<KernelSolution> {
        let request = boundary.request;
        let active = self.active(request);
        // Digits of the local error budget, and of the multiprecision arithmetic
        // that they need.
        let mut local_digits = options.digits + options.guard_digits;
        let needed = |local_digits: u32| {
            local_digits
                .checked_add(options.arithmetic_guard_digits)
                .and_then(|digits| digits.checked_add(ARITHMETIC_RESERVE_DIGITS))
                .map(|digits| digits.max(40))
                .ok_or_else(|| Error::Limit("working precision overflow".into()))
        };
        let mut digits = needed(local_digits)?;
        let fits_double = |local_digits: u32| {
            local_digits.saturating_add(options.arithmetic_guard_digits) <= DOUBLE_DOUBLE_DIGITS
        };
        let mut double = fits_double(local_digits) && self.request_in_domain(request);
        let mut attempts = Attempts::default();
        let mut precision_attempts = 0;
        let mut tightenings = 0;
        loop {
            context.cancellation.check()?;
            let report = Report::default();
            let p = Precision::decimal(digits)?;
            macro_rules! run {
                ($arithmetic:expr) => {{
                    let numbers = {
                        let _stage = stage(Stage::Compilation);
                        Numbers::new($arithmetic, self, &line.segment)
                    };
                    self.run(
                        &numbers,
                        &active,
                        boundary,
                        &line.singularities,
                        options,
                        context,
                        local_digits,
                        double,
                        &report,
                        attempts,
                    )
                }};
            }
            let outcome = if double {
                run!(DoubleDouble)
            } else {
                match fixed_size_limbs(p.bits, request) {
                    Some(3) => run!(LimbArithmetic::<3>),
                    Some(4) => run!(LimbArithmetic::<4>),
                    Some(5) => run!(LimbArithmetic::<5>),
                    Some(6) => run!(LimbArithmetic::<6>),
                    Some(8) => run!(LimbArithmetic::<8>),
                    _ => run!(p),
                }
            };
            let relaxed = report.relaxations.get() > 0;
            match outcome {
                Err(Error::InsufficientPrecision {
                    minimum_bits,
                    context,
                }) => {
                    attempts.escalations += 1;
                    if double {
                        double = false;
                        attempts.relaxations = report.relaxations.get();
                        continue;
                    }
                    if precision_attempts == options.max_precision_attempts {
                        return Err(Error::InsufficientPrecision {
                            minimum_bits,
                            context: format!(
                                "precision retry budget exhausted; last diagnostic: {context}"
                            ),
                        });
                    }
                    precision_attempts += 1;
                    digits = Precision::refinement_digits(digits, minimum_bits)?;
                }
                Err(Error::Accuracy(message)) => {
                    // Not a run that reached its end.
                    let Some(estimate) = report.estimate.get() else {
                        return Err(Error::Accuracy(message));
                    };
                    let request_accuracy = 10.0_f64.powi(-(options.digits as i32));
                    if !(report.inherited.get() <= request_accuracy) {
                        return Err(Error::Accuracy(if relaxed {
                            format!(
                                "{message}; the inherited boundary error alone gives {:.3e}, so multiprecision arithmetic was not tried",
                                report.inherited.get()
                            )
                        } else {
                            message
                        }));
                    }
                    if double && relaxed {
                        // The rounding of double-double arithmetic.
                        attempts.escalations += 1;
                        attempts.relaxations = report.relaxations.get();
                        double = false;
                        continue;
                    }
                    // The path amplifies local errors by more than the guard
                    // digits: a tighter local budget makes up for it, and more bits
                    // where the rounding dominates.
                    let missing = (estimate / request_accuracy).log10().ceil().max(0.0) + 1.0;
                    let missing = missing * (1 + tightenings) as f64;
                    let tighter = local_digits.saturating_add(missing.min(1e6) as u32);
                    if tightenings == MAX_BUDGET_TIGHTENINGS
                        || !missing.is_finite()
                        || tighter > MAX_LOCAL_DIGITS
                    {
                        return Err(Error::Accuracy(message));
                    }
                    tightenings += 1;
                    let rounded = report.rounded.get();
                    if rounded && !double {
                        digits = digits.saturating_add(tighter - local_digits);
                    }
                    local_digits = tighter;
                    digits = digits.max(needed(local_digits)?);
                    if double && (rounded || !fits_double(local_digits)) {
                        attempts.escalations += 1;
                        double = false;
                    }
                }
                other => return other,
            }
        }
    }

    /// One integration with the local budget `10^-budget_digits`.
    ///
    /// A run fails with `InsufficientPrecision` at a chart where rounding alone
    /// exceeds that budget. With `relax`, the budget is first relaxed to one
    /// digit above the rounding estimate of that chart, while at least one guard
    /// digit beyond the request remains, as for the canonical kernel; the charts
    /// before it have met the tighter budget.
    #[allow(clippy::too_many_arguments)]
    fn run<A: RealArithmetic>(
        &self,
        numbers: &Numbers<'_, A>,
        active: &[bool],
        boundary: &Boundary<'_>,
        singularities: &Singularities,
        options: &FlowOptions,
        context: &RunContext,
        budget_digits: u32,
        relax: bool,
        report: &Report,
        attempts: Attempts,
    ) -> Result<KernelSolution> {
        let ar = numbers.ar;
        let request = boundary.request;
        let n = self.connection.dimension;
        let count = request.coefficients.len();
        let size = n * count;
        let mut values = request
            .coefficients
            .iter()
            .flatten()
            .map(|value| (ar.import(&value.re), ar.import(&value.im)))
            .collect::<Vec<_>>();
        let modulus =
            |value: &(A::Number, A::Number)| ar.magnitude(&value.0).hypot(ar.magnitude(&value.1));
        // The scale of the checked interface: max(1, |boundary|).
        let mut weights = Vec::with_capacity(size);
        for value in &values {
            let magnitude = modulus(value);
            if !magnitude.is_finite() {
                return Err(Error::InvalidInput(
                    "algebraic kernel boundary beyond the binary64 range".into(),
                ));
            }
            weights.push(magnitude.max(1.0));
        }
        let mut errors = Vec::with_capacity(size);
        let mut inherited = 0.0_f64;
        for (error, weight) in request.errors.iter().flatten().zip(&weights) {
            let converted = account_f64(error);
            if error.is_negative() || !(converted >= 0.0) || !converted.is_finite() {
                return Err(Error::InvalidInput(
                    "algebraic kernel boundary errors must be finite and nonnegative".into(),
                ));
            }
            inherited = inherited.max(div_up(converted, *weight));
            errors.push(converted);
        }
        inherited += request.relative_floor();
        // Componentwise bounds with and without the inherited error.
        let bound = errors
            .iter()
            .zip(&weights)
            .map(|(error, &weight)| {
                error
                    + if request.errors_are_complete {
                        0.0
                    } else {
                        scaled_decimal_floor(weight, request.verified_digits)
                    }
            })
            .collect::<Vec<_>>();
        // What earlier segments of the path have added.
        let added = match boundary.transport_errors {
            Some(errors) => errors.iter().flatten().map(account_f64).collect(),
            None => vec![0.0; size],
        };
        let starts = [bound, added];
        let mut signed = SignedState::new(starts.clone());
        let mut state = ErrorState::new(&self.blocks, starts);
        let mut diagnostics = KernelDiagnostics {
            working_bits: ar.bits(),
            budget_digits,
            amplification: 1.0,
            inherited_error: inherited,
            precision_escalations: attempts.escalations,
            budget_relaxations: attempts.relaxations,
            ..Default::default()
        };
        let rounding_floor = std::cell::Cell::new(0.0);
        let mut run = Run {
            numbers,
            count,
            singularities,
            active,
            budget: 10.0_f64.powi(-(budget_digits as i32)),
            max_order: options.series_order,
            rounding_floor: &rounding_floor,
            last: std::cell::Cell::new(None),
            reserve: std::cell::Cell::new(ORDER_RESERVE_DIGITS),
            steps: boundary.steps,
        };
        let one = Rational::one();
        let mut states = numbers.initial_states(request.germ)?;
        let mut center = Rational::zero();
        let closure = self.closure(count);
        while center < one {
            context.emit(Progress::Step {
                index: diagnostics.steps,
            })?;
            boundary.steps.check(&center)?;
            // The sharpest bounds at the center that are at hand.
            let before = match closure {
                Some(closure) => signed.current(closure, &state.bounds),
                None => state.bounds.clone(),
            };
            let (next, accepted) = match run.step(
                &center,
                &values,
                &before[0],
                &states,
                &mut diagnostics,
                context,
            ) {
                Ok(step) => step,
                Err(error @ Error::InsufficientPrecision { .. }) if relax => {
                    let floor = rounding_floor.take();
                    let relaxed = (-(10.0 * floor).log10()).floor();
                    let relaxations = report.relaxations.get();
                    if relaxations < MAX_BUDGET_RELAXATIONS
                        && floor > 0.0
                        && relaxed.is_finite()
                        && relaxed >= f64::from(options.digits + 1)
                        && relaxed < f64::from(diagnostics.budget_digits)
                    {
                        report.relaxations.set(relaxations + 1);
                        diagnostics.budget_relaxations += 1;
                        diagnostics.budget_digits = relaxed as u32;
                        run.budget = 10.0_f64.powi(-(relaxed as i32));
                        continue;
                    }
                    return Err(error);
                }
                Err(error) => return Err(error),
            };
            diagnostics.steps += 1;
            boundary.steps.add(1);
            diagnostics.truncation_error += accepted.truncation;
            diagnostics.rounding_error += accepted.rounding;
            diagnostics.amplification *= accepted.growth.largest;
            let entered = state.propagate(
                &self.blocks,
                &self.connection,
                &self.rows,
                &accepted.local,
                &accepted.growth,
            );
            if let Some(closure) = closure {
                signed.push(
                    closure,
                    accepted.propagator,
                    &entered,
                    &before,
                    &state.bounds,
                    |start| {
                        accepted
                            .growth
                            .carry(&self.blocks, &self.connection, &self.rows, start)
                    },
                );
            }
            // In double-double arithmetic the components of the values that
            // start the next chart lie in the domain, are zero with a zero
            // series or next to a nonzero component, or lie below the domain
            // with an error bound in it.
            if ar.bounded() {
                for ((value, &scale), &bound) in accepted
                    .values
                    .iter()
                    .zip(&accepted.scales)
                    .zip(&state.bounds[0])
                {
                    let (re, im) = (ar.magnitude(&value.0), ar.magnitude(&value.1));
                    let component = |modulus: f64| {
                        modulus == 0.0 || in_domain(modulus) || below_its_error(modulus, bound)
                    };
                    let held = if re == 0.0 && im == 0.0 {
                        below_its_error(0.0, bound)
                    } else {
                        component(re) && component(im)
                    };
                    if scale != 0.0 && !held {
                        return Err(outside_double_double("a coefficient at the end of a chart"));
                    }
                }
            }
            values = accepted.values;
            states = accepted.roots;
            center = next;
        }
        diagnostics.integrated_norm = diagnostics.amplification.ln();
        // The smaller of both bounds for every coefficient.
        if let Some(closure) = closure {
            smaller(&mut state.bounds, signed.bounds(closure));
        }
        let germ = if self.connection.roots.is_empty() {
            None
        } else {
            let at = Dyadic::new(&one)?;
            Some(RootGerm {
                sheets: numbers.sheets(&at, &states)?,
            })
        };
        let bits = ar.bits().max(107);
        let mut coefficients = Vec::with_capacity(count);
        let mut errors = Vec::with_capacity(count);
        let mut transport_errors = Vec::with_capacity(count);
        let mut worst = 0.0_f64;
        let mut worst_inherited = 0.0_f64;
        for e in 0..count {
            let mut row = Vec::with_capacity(n);
            let mut error_row = Vec::with_capacity(n);
            let mut transport_row = Vec::with_capacity(n);
            for i in 0..n {
                let index = e * n + i;
                let value = &values[index];
                let (total, transport) = (state.bounds[0][index], state.bounds[1][index]);
                // Bounds that leave the binary64 range miss every request.
                let finite = total.is_finite() && transport.is_finite();
                let (total, transport) = if finite {
                    (total, transport)
                } else {
                    (f64::INFINITY, f64::INFINITY)
                };
                let magnitude = modulus(value);
                if !magnitude.is_finite() {
                    return Err(nonfinite_value());
                }
                let scale = magnitude.max(1.0);
                worst = worst.max(div_up(total * WIDENING, scale));
                // The propagation is linear: the share of the inherited error
                // is the difference of the bounds with and without it.
                if finite {
                    let share = (total - transport).max(0.0);
                    worst_inherited = worst_inherited.max(div_up(share, scale));
                }
                row.push(C::new(ar.export(&value.0, bits), ar.export(&value.1, bits)));
                error_row.push(Float::with_val(bits, total * WIDENING));
                transport_row.push(Float::with_val(bits, transport * WIDENING));
            }
            coefficients.push(row);
            errors.push(error_row);
            transport_errors.push(transport_row);
        }
        report.inherited.set(worst_inherited);
        report.estimate.set(Some(worst));
        report
            .rounded
            .set(diagnostics.rounding_error > diagnostics.truncation_error);
        if !meets_digits(worst, options.digits) {
            return Err(Error::Accuracy(format!(
                "algebraic kernel error estimate {worst:.3e} misses the requested {} digits (inherited {:.3e}, propagated {worst_inherited:.3e}, truncation {:.3e}, rounding {:.3e}); provide a more accurate or closer boundary, or more guard digits",
                options.digits, inherited, diagnostics.truncation_error, diagnostics.rounding_error,
            )));
        }
        let arithmetic_cap =
            ((f64::from(ar.bits()) * std::f64::consts::LOG10_2) as u32).saturating_sub(4);
        let mut cap = request.verified_digits.min(arithmetic_cap).max(1);
        while cap > 1 && Precision::decimal(cap)?.bits > bits {
            cap -= 1;
        }
        let supported = if worst > 0.0 {
            (-(worst * (1.0 + 1e-9)).log10()).floor().clamp(0.0, 1e6) as u32
        } else {
            u32::MAX
        };
        let verified_digits = supported
            .saturating_sub(2)
            .min(cap.saturating_sub(2))
            .max(options.digits.min(cap));
        Ok(KernelSolution {
            coefficients,
            errors,
            transport_errors,
            germ,
            verified_digits,
            working_bits: bits,
            diagnostics,
        })
    }
}
