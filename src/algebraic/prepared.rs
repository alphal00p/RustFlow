//! Immutable exact preparation for repeated numerical registered-root compilation.
use super::connection::{ExactConnection, Radicand};
use super::segment::{Segment, real_coordinates};
use super::*;
use crate::ode::prepared::{FactoredRational, PreparedRows};
use std::sync::Arc;

#[derive(Clone, Debug)]
struct PreparedKernelTerm {
    shift: usize,
    row: usize,
    column: usize,
    roots: Vec<usize>,
}

/// Validated exact source and native root normalization for one fixed path.
///
/// The source snapshot is immutable. Each [`Self::compile`] freshly specializes
/// coefficients, source residuals and poles at its requested working precision;
/// no rounded values or boundary data are cached here. Source domain exclusions
/// are retained before cancellations, as in direct compilation.
#[derive(Clone, Debug)]
pub struct PreparedAlgebraicSystem {
    source: Arc<AlgebraicSystem>,
    entries: PreparedRows,
    normalized: Vec<PreparedKernelTerm>,
    residual_entries: PreparedRows,
    residual_terms: Vec<Vec<usize>>,
    term_count: usize,
    root_matrix: Option<PreparedRows>,
    domain_guards: Vec<Atom>,
}

impl AlgebraicSystem {
    /// Snapshot and normalize the exact system for repeated precision profiles.
    pub fn prepare(&self) -> Result<PreparedAlgebraicSystem> {
        self.prepare_with_context(&RunContext::default())
    }

    /// Prepare exact data with cancellation checks between native operations.
    /// Individual native algebra calls retain their existing interruption granularity.
    pub fn prepare_with_context(&self, context: &RunContext) -> Result<PreparedAlgebraicSystem> {
        let _stage = crate::stage_timing::stage(crate::stage_timing::Stage::ExactPreparation);
        context.cancellation.check()?;
        self.validate()?;
        context.cancellation.check()?;
        let root_atoms = self
            .roots
            .iter()
            .map(|r| Atom::var(r.symbol))
            .collect::<Vec<_>>();
        let mut allowed = BTreeSet::from([
            Atom::var(self.system.variable),
            Atom::var(imaginary_parameter()),
        ]);
        allowed.extend(root_atoms.iter().cloned());
        let mut entries = Vec::new();
        let mut normalized = Vec::new();
        let mut domain_entries = Vec::new();
        for (shift, matrix) in self.system.matrices.iter().enumerate() {
            context.cancellation.check()?;
            for (row, values) in matrix.iter().enumerate() {
                context.cancellation.check()?;
                for (column, value) in values.iter().enumerate() {
                    context.cancellation.check()?;
                    let normalized_entry = normalized_root_entry(value, &self.roots, &allowed)?;
                    domain_entries.extend(
                        normalized_entry
                            .inverse_coefficients
                            .into_iter()
                            .map(|coefficient| vec![coefficient]),
                    );
                    for (roots, coefficient) in normalized_entry.terms {
                        entries.push(vec![coefficient]);
                        normalized.push(PreparedKernelTerm {
                            shift,
                            row,
                            column,
                            roots,
                        });
                    }
                }
            }
        }
        // Retain exact row-wise denominator LCMs across all epsilon shifts
        // and root monomials. Ragged rows avoid a dense augmented matrix.
        let mut residual_terms = vec![Vec::<usize>::new(); self.system.matrices[0].len()];
        for (index, term) in normalized.iter().enumerate() {
            residual_terms[term.row].push(index);
        }
        let residual_entries = residual_terms
            .iter()
            .map(|indices| {
                if indices.is_empty() {
                    vec![Atom::new()]
                } else {
                    indices.iter().map(|&i| entries[i][0].clone()).collect()
                }
            })
            .collect::<Vec<_>>();
        let term_count = entries.len();
        let mut root_matrix = vec![vec![Atom::new(); self.roots.len()]; self.roots.len()];
        for (index, root) in self.roots.iter().enumerate() {
            context.cancellation.check()?;
            let r = encode_complex(&root.radicand).together().cancel();
            entries.push(vec![r.clone()]);
            entries.push(vec![Atom::num(1) / &r]); // zeros are branch singularities
            let logarithmic_derivative = (r.derivative(self.system.variable) / (&r * 2)).cancel();
            entries.push(vec![logarithmic_derivative.clone()]);
            root_matrix[index][index] = logarithmic_derivative;
        }
        // Retain norm poles even when multiplication by a numerator cancels them.
        let mut domain_guards = domain_entries
            .iter()
            .map(|row| rational(&row[0], &allowed).map(|r| r.denominator.to_expression()))
            .collect::<Result<Vec<_>>>()?;
        let mut source_conditions = registered_domain_conditions(
            &self
                .system
                .matrices
                .iter()
                .flatten()
                .flatten()
                .cloned()
                .collect::<Vec<_>>(),
            &self.roots,
            &BTreeSet::from([self.system.variable]),
        )?;
        source_conditions.extend(self.nonzero_conditions.iter().cloned());
        for condition in &source_conditions {
            context.cancellation.check()?;
            let condition = rational(condition, &allowed)?;
            for part in [
                condition.numerator.to_expression(),
                condition.denominator.to_expression(),
            ] {
                domain_entries.push(vec![Atom::one() / &part]);
                domain_guards.push(part);
            }
        }
        domain_guards.sort();
        domain_guards.dedup();
        domain_guards.retain(|a| !matches!(a.as_view(), AtomView::Num(_)));
        entries.extend(domain_entries);
        // A zero differential system with no roots still needs a valid native
        // compilation row, while it retains no artificial coupling terms.
        if entries.is_empty() {
            entries.push(vec![Atom::new()]);
        }
        context.cancellation.check()?;
        let residual_entries = PreparedRows::new(self.system.variable, &residual_entries, context)?;
        let entries = PreparedRows::new(self.system.variable, &entries, context)?;
        let root_matrix = if root_matrix.is_empty() {
            None
        } else {
            Some(PreparedRows::new(
                self.system.variable,
                &root_matrix,
                context,
            )?)
        };
        context.cancellation.check()?;
        Ok(PreparedAlgebraicSystem {
            source: Arc::new(self.clone()),
            entries,
            normalized,
            residual_entries,
            residual_terms,
            term_count,
            root_matrix,
            domain_guards,
        })
    }
}

/// The path-independent exact preparation of an algebraic system.
///
/// [`AlgebraicKinematicSystem::pullback`] and
/// [`AlgebraicSystem::prepare`] repeat their exact work for every path: the
/// conversion of every matrix entry to a rational function, the domain of the
/// source, the substitution of the path and the normalization of the result. This
/// type performs the path-independent part once and restricts the result to
/// straight segments with integer arithmetic on polynomials in one variable, see
/// [`Self::prepare_segment`]. It can be shared between threads.
#[derive(Clone, Debug)]
pub struct PreparedAlgebraicConnection {
    connection: Arc<ExactConnection>,
    epsilon: Symbol,
}

impl AlgebraicKinematicSystem {
    /// Perform the path-independent exact preparation for transports through
    /// the epsilon order `order` along straight segments. The conversions of
    /// the matrix entries run on up to `workers` threads; more than one
    /// requires a Symbolica licence.
    pub fn prepare_connection(
        &self,
        order: usize,
        workers: usize,
        context: &RunContext,
    ) -> Result<PreparedAlgebraicConnection> {
        let orders = order
            .checked_add(1)
            .ok_or_else(|| Error::Limit("epsilon order overflow".into()))?;
        Ok(PreparedAlgebraicConnection {
            connection: Arc::new(ExactConnection::new(self, orders, workers, context)?),
            epsilon: self.epsilon,
        })
    }
}

impl PreparedAlgebraicConnection {
    /// The version of the format of [`Self::to_bytes`]. A reader refuses the
    /// bytes of every other version.
    pub const FORMAT_VERSION: u32 = super::stored::FORMAT_VERSION;

    /// The source digest of this RustFlow, which [`Self::to_bytes`] stores and
    /// [`Self::from_bytes`] requires. A caller that keeps the bytes in files can
    /// put it into their names, so that builds of different RustFlow sources
    /// sharing a directory do not replace each other's files.
    pub const SOURCE_DIGEST: &'static str = env!("PORT_SOURCE_DIGEST");

    pub(crate) fn connection(&self) -> Arc<ExactConnection> {
        self.connection.clone()
    }

    /// The symbols, dimension and highest epsilon order of this connection:
    /// what [`Self::from_bytes`] compares.
    pub fn signature(&self) -> ConnectionSignature {
        super::stored::signature(&self.connection, self.epsilon)
    }

    /// The exact data of this connection as bytes, for [`Self::from_bytes`] in
    /// this or another process, on this or another platform. `key` is stored
    /// with them, and a reader must give the same; it may be empty.
    ///
    /// The bytes start with a magic and [`Self::FORMAT_VERSION`] and hold a
    /// BLAKE3 hash of the rest; the rest is the source digest of this RustFlow,
    /// the key, the [`signature`](Self::signature) with the symbols by their
    /// full names, and the exact data. Integers are stored as 64-bit integers or
    /// by their decimal digits and indices as 64-bit integers: the bytes do not
    /// depend on the platform or on Symbolica's arithmetic backend. They are
    /// the same for the same connection and key. The two-loop Higgs+jet system
    /// (447 masters, a million numerator terms) takes 6.9 MB.
    pub fn to_bytes(&self, key: &[u8]) -> Result<Vec<u8>> {
        super::stored::write(&self.connection, self.epsilon, key)
    }

    /// Read a connection that [`Self::to_bytes`] wrote, for a system of the
    /// given signature, with the same `key`: in a new process it replaces
    /// [`AlgebraicKinematicSystem::prepare_connection`], and the matrix entries
    /// need not even be parsed. The connection gives the same restrictions,
    /// kernels and transports, to the last bit, as the one that was written.
    ///
    /// Every failure is an [`Error::Cache`], never a panic. Bytes that are
    /// damaged, truncated, extended, foreign or of another version are refused by
    /// the magic, the format version and the hash; bytes of another RustFlow
    /// source or another key by the header; a connection of another system by
    /// the signature: the full names of the epsilon symbol, of the variables (as
    /// a set: Symbolica orders symbols as each process defined them, and the
    /// connection read keeps the writer's order) and of the roots (in their
    /// order), the dimension and the number of epsilon orders, with no name
    /// twice. Bytes behind a valid hash that `to_bytes` did not write are
    /// checked in one pass for what the restrictions and the kernel rely on:
    /// indices in range, the orders and degrees of polynomials and positions,
    /// factor lists with ascending distinct indices and powers within the bounds
    /// of a construction, sums of powers that fit their integers, nonzero
    /// radicands, integers and rationals in canonical form. They are refused
    /// where they would make the restrictions or the kernel panic or work
    /// without bound; passing is not a proof that they are the data of a
    /// construction. No length that the bytes state is allocated before the bytes
    /// are there. A caller can treat every error as a reason to prepare the
    /// connection again.
    ///
    /// The reader does not compare the matrix entries: a connection of other
    /// equations with the same signature is accepted. Telling equations apart is
    /// the caller's job, with a key that identifies them, for example a hash of
    /// their source. Neither does it check the version of Symbolica: the data
    /// are exact, and another version can at most order equal data differently
    /// in a new preparation. A connection is read with the symbols of the
    /// signature; no symbol is defined.
    pub fn from_bytes(bytes: &[u8], signature: &ConnectionSignature, key: &[u8]) -> Result<Self> {
        Ok(Self {
            connection: Arc::new(super::stored::read(bytes, signature, key)?),
            epsilon: signature.epsilon,
        })
    }

    /// The exact pullback to the straight segment from `start` to `end`,
    /// prepared for numerical compilation: the same system as
    /// `pullback(path, order)?.prepare()?` for the path
    /// `x = start + parameter (end - start)`.
    ///
    /// The coordinates are real rational numbers. Two differences in
    /// representation do not change the system: a common factor that the
    /// numerator and the denominator of an entry share only on this segment is
    /// not cancelled, and the excluded points are the zeros of the irreducible
    /// factors of the source's domain.
    pub fn prepare_segment(
        &self,
        parameter: Symbol,
        start: &BTreeMap<Symbol, Atom>,
        end: &BTreeMap<Symbol, Atom>,
        order: usize,
        context: &RunContext,
    ) -> Result<PreparedAlgebraicSystem> {
        let _stage = crate::stage_timing::stage(crate::stage_timing::Stage::ExactPreparation);
        let connection = &*self.connection;
        if parameter == self.epsilon
            || parameter == imaginary_parameter()
            || connection.variables.contains(&parameter)
            || connection.roots.iter().any(|root| root.symbol == parameter)
        {
            return Err(Error::InvalidInput(
                "algebraic path must use a distinct parameter".into(),
            ));
        }
        let orders = order
            .checked_add(1)
            .ok_or_else(|| Error::Limit("epsilon order overflow".into()))?;
        let segment = Segment::new(
            connection,
            &real_coordinates(&connection.variables, start)?,
            &real_coordinates(&connection.variables, end)?,
            orders,
            context,
        )?;
        PreparedAlgebraicSystem::from_segment(&segment, parameter, orders, context)
    }
}

/// A polynomial in the path parameter with integer coefficients as an
/// expression, times the imaginary unit if `imaginary`.
fn line_expression(coefficients: &[Integer], parameter: Symbol, imaginary: bool) -> Atom {
    let unit = |coefficient: &Integer| {
        if imaginary {
            Atom::num(Complex::new(
                Rational::zero(),
                Rational::from(coefficient.clone()),
            ))
        } else {
            Atom::num(coefficient.clone())
        }
    };
    coefficients
        .iter()
        .enumerate()
        .filter(|(_, coefficient)| !coefficient.is_zero())
        .fold(Atom::new(), |sum, (power, coefficient)| {
            sum + unit(coefficient) * Atom::var(parameter).pow(Atom::num(power as i64))
        })
}

impl PreparedAlgebraicSystem {
    /// The exact rows of a connection restricted to a segment.
    fn from_segment(
        segment: &Segment<'_>,
        parameter: Symbol,
        orders: usize,
        context: &RunContext,
    ) -> Result<Self> {
        let connection = segment.connection;
        let variables = Arc::new(vec![
            PolyVariable::Symbol(parameter),
            PolyVariable::Symbol(imaginary_parameter()),
        ]);
        let polynomial = |coefficients: &[Integer], imaginary: bool| {
            let mut result = MultivariatePolynomial::<IntegerRing, u16>::new(
                &Z,
                Some(coefficients.len()),
                variables.clone(),
            );
            for (power, coefficient) in coefficients.iter().enumerate() {
                let power = u16::try_from(power)
                    .map_err(|_| Error::Limit("path polynomial degree exceeds 65535".into()))?;
                result.append_monomial(coefficient.clone(), &[power, u16::from(imaginary)]);
            }
            Ok::<_, Error>(result)
        };
        let factors = segment
            .factors
            .iter()
            .map(|coefficients| polynomial(coefficients, false))
            .collect::<Result<Vec<_>>>()?;
        let n = connection.dimension;
        let scale = |power: i64| {
            let scale = Rational::from(segment.scale.pow(power.unsigned_abs()));
            if power >= 0 { scale } else { scale.inv() }
        };
        // The terms of every entry.
        let mut normalized = Vec::new();
        let mut entries = Vec::new();
        let mut residual_terms = vec![Vec::<usize>::new(); n];
        let mut matrices = vec![vec![vec![Atom::new(); n]; n]; orders];
        for position in &connection.positions {
            if position.order >= orders {
                continue;
            }
            context.cancellation.check()?;
            for index in position.terms.clone() {
                let term = &connection.terms[index];
                let line = &segment.numerators[index];
                if line.coefficients.is_empty() {
                    continue;
                }
                let content = line
                    .coefficients
                    .iter()
                    .fold(Integer::zero(), |gcd, coefficient| gcd.gcd(coefficient));
                let constant =
                    &(&term.constant * &scale(line.power)) * &Rational::from(content.clone());
                let coefficients = line
                    .coefficients
                    .iter()
                    .map(|coefficient| &(coefficient / &content) * constant.numerator_ref())
                    .collect::<Vec<_>>();
                let roots = connection.monomials[term.monomial].clone();
                let mut expression = line_expression(&coefficients, parameter, term.imaginary);
                let mut denominator = Atom::num(constant.denominator_ref().clone());
                for &(factor, power) in &term.denominator {
                    denominator *= line_expression(&segment.factors[factor], parameter, false)
                        .pow(Atom::num(i64::from(power)));
                }
                expression /= denominator;
                for &root in &roots {
                    expression *= Atom::var(connection.roots[root].symbol);
                }
                matrices[position.order][position.row][position.column] += expression;
                residual_terms[position.row].push(normalized.len());
                normalized.push(PreparedKernelTerm {
                    shift: position.order,
                    row: position.row,
                    column: position.column,
                    roots,
                });
                entries.push(vec![FactoredRational {
                    numerator: polynomial(&coefficients, term.imaginary)?,
                    constant: constant.denominator_ref().clone(),
                    denominator: term
                        .denominator
                        .iter()
                        .map(|&(factor, power)| (factor, power as usize))
                        .collect(),
                }]);
            }
        }
        let term_count = entries.len();
        let zero = || {
            Ok::<_, Error>(FactoredRational {
                numerator: polynomial(&[], false)?,
                constant: Integer::one(),
                denominator: Vec::new(),
            })
        };
        let residual_rows = residual_terms
            .iter()
            .map(|indices| {
                if indices.is_empty() {
                    return Ok(vec![zero()?]);
                }
                Ok(indices
                    .iter()
                    .map(|&index| entries[index][0].clone())
                    .collect())
            })
            .collect::<Result<Vec<_>>>()?;
        // The registered roots with their radicands on the segment.
        let roots = connection
            .roots
            .iter()
            .zip(&segment.radicands)
            .map(|(root, line)| {
                let power_of = |factor: usize, power: i32| {
                    let degree = connection.factors[factor].degree as i64;
                    Atom::num(scale(-degree * i64::from(power)))
                        * line_expression(&segment.factors[factor], parameter, false)
                            .pow(Atom::num(i64::from(power)))
                };
                let radicand = match (&root.radicand, line) {
                    (Radicand::Real { constant, factors }, _) => factors
                        .iter()
                        .fold(Atom::num(constant.clone()), |product, &(factor, power)| {
                            product * power_of(factor, power)
                        }),
                    (
                        Radicand::Complex {
                            constant,
                            denominator,
                            ..
                        },
                        Some((real, imaginary, degree)),
                    ) => denominator.iter().fold(
                        Atom::num(constant * &scale(-(*degree as i64)))
                            * (line_expression(real, parameter, false)
                                + line_expression(imaginary, parameter, true)),
                        |product, &(factor, power)| product * power_of(factor, -(power as i32)),
                    ),
                    (Radicand::Complex { .. }, None) => {
                        return Err(Error::Numerical(
                            "a complex radicand has no restriction".into(),
                        ));
                    }
                };
                let radicand = decoded(&radicand);
                if radicand.is_zero() {
                    return Err(Error::InvalidInput(
                        "algebraic path lies identically on a root branch locus".into(),
                    ));
                }
                Ok(SquareRoot {
                    symbol: root.symbol,
                    radicand,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let mut tail = Vec::new();
        let mut root_matrix = vec![vec![Atom::new(); roots.len()]; roots.len()];
        for (index, root) in roots.iter().enumerate() {
            context.cancellation.check()?;
            let r = encode_complex(&root.radicand).together().cancel();
            tail.push(vec![r.clone()]);
            tail.push(vec![Atom::num(1) / &r]); // zeros are branch singularities
            let logarithmic_derivative = (r.derivative(parameter) / (&r * 2)).cancel();
            tail.push(vec![logarithmic_derivative.clone()]);
            root_matrix[index][index] = logarithmic_derivative;
        }
        // Every singular polynomial of the source, in its own row.
        let mut domain_guards = Vec::new();
        for (real, imaginary) in &segment.singular {
            if real.len().max(imaginary.len()) <= 1 {
                continue;
            }
            domain_guards.push(
                (line_expression(real, parameter, false)
                    + line_expression(imaginary, parameter, true))
                .expand(),
            );
        }
        domain_guards.sort();
        domain_guards.dedup();
        tail.extend(
            domain_guards
                .iter()
                .map(|guard| vec![Atom::one() / encode_complex(guard)]),
        );
        let mut seen = ahash::HashSet::default();
        let entries = if entries.is_empty() {
            // A vanishing connection still needs one valid row; it belongs
            // to no term.
            if tail.is_empty() {
                tail.push(vec![Atom::new()]);
            }
            PreparedRows::new_after(parameter, &tail, &mut seen, context)?
        } else {
            let terms =
                PreparedRows::from_factored(parameter, &factors, &entries, &mut seen, context)?;
            if tail.is_empty() {
                terms
            } else {
                terms.followed_by(PreparedRows::new_after(
                    parameter, &tail, &mut seen, context,
                )?)?
            }
        };
        let residual_entries = PreparedRows::from_factored(
            parameter,
            &factors,
            &residual_rows,
            &mut ahash::HashSet::default(),
            context,
        )?;
        let root_matrix = if root_matrix.is_empty() {
            None
        } else {
            Some(PreparedRows::new(parameter, &root_matrix, context)?)
        };
        Ok(PreparedAlgebraicSystem {
            source: Arc::new(AlgebraicSystem {
                system: EpsilonSystem {
                    variable: parameter,
                    matrices,
                },
                roots,
                nonzero_conditions: domain_guards.clone(),
            }),
            entries,
            normalized,
            residual_entries,
            residual_terms,
            term_count,
            root_matrix,
            domain_guards,
        })
    }

    /// Read the immutable exact snapshot from which all profiles are compiled.
    pub fn source(&self) -> &AlgebraicSystem {
        &self.source
    }

    /// Compile every numerical object freshly at the requested precision.
    pub fn compile(&self, p: Precision) -> Result<CompiledAlgebraicSystem> {
        self.compile_with_context(p, &RunContext::default())
    }

    /// Fresh numerical compilation with checks before and after native compilers.
    pub fn compile_with_context(
        &self,
        p: Precision,
        context: &RunContext,
    ) -> Result<CompiledAlgebraicSystem> {
        if p.bits < 2 {
            return Err(Error::InvalidInput(
                "algebraic precision must be at least two bits".into(),
            ));
        }
        let _stage = crate::stage_timing::stage(crate::stage_timing::Stage::Compilation);
        context.cancellation.check()?;
        let source = &self.source;
        let mut residual_rows = self
            .residual_entries
            .compile(p, &Default::default(), context)?
            .polynomial_rows;
        for (row, indices) in residual_rows.iter_mut().zip(&self.residual_terms) {
            for (column, _) in &mut row.entries {
                *column = indices[*column];
            }
        }
        context.cancellation.check()?;
        let compiled = self.entries.compile(p, &Default::default(), context)?;
        context.cancellation.check()?;
        let terms = self
            .normalized
            .iter()
            .zip(&compiled.matrix)
            .map(|(term, values)| KernelTerm {
                shift: term.shift,
                row: term.row,
                column: term.column,
                roots: term.roots.clone(),
                coefficient: values[0].clone(),
            })
            .collect();
        let roots = source
            .roots
            .iter()
            .enumerate()
            .map(|(i, root)| RootKernel {
                definition: SquareRoot {
                    symbol: root.symbol,
                    radicand: decoded(&root.radicand),
                },
                value: compiled.matrix[self.term_count + 3 * i][0].clone(),
                logarithmic_derivative: compiled.matrix[self.term_count + 3 * i + 2][0].clone(),
            })
            .collect();
        context.cancellation.check()?;
        let root_system = self
            .root_matrix
            .as_ref()
            .map(|rows| rows.compile(p, &Default::default(), context))
            .transpose()?;
        context.cancellation.check()?;
        Ok(CompiledAlgebraicSystem {
            source: self.source.clone(),
            variable: source.system.variable,
            p,
            size: source.system.matrices[0].len(),
            count: source.system.matrices.len(),
            roots,
            root_system,
            terms,
            residual_rows,
            poles: compiled.poles,
            pole_polynomials: compiled.pole_polynomials,
            domain_guards: self.domain_guards.clone(),
        })
    }
}
