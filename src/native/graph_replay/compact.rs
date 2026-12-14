//! Exact replay directly on a compact raw graph.
//!
//! The reachable subgraph of a request is laid out once as compressed rows
//! over dense ranks: retained nodes in the post-order exact expansion visits
//! them, terminals in integral order, and the distinct coefficients of
//! retained edges as dense local identifiers. No rule is copied into ordered
//! maps and no integral or coefficient expression is hashed while rows are
//! combined.
//!
//! The arithmetic is that of the exact expander on the same rules: each
//! coefficient is specialized on the fiber once, backward substitution adds
//! the products of every terminal in child order, and forward substitution
//! visits pending rows in reverse post-order. Every coefficient sum therefore
//! receives the same terms in the same order, and the rows are identical
//! values in identical form.
use super::plan;
use crate::native::coefficient::{Coefficient, CoefficientField};
use crate::native::parallel::Workers;
use crate::native::raw_graph::RawGraph;
use crate::native::substitution::{Direction, ExactSubstitution, ForwardReason};
use crate::native::{CoefficientSum, EpsilonFiber, specialize_fraction};
use crate::{Error, Integral, Result, RunContext};
use std::collections::BTreeSet;
use std::sync::{Arc, Mutex};
use symbolica::domains::rational_polynomial::RationalPolynomial;
use symbolica::poly::PolyVariable;
use symbolica::poly::polynomial::MultivariatePolynomial;
use symbolica::prelude::*;

pub(super) type Polynomial = MultivariatePolynomial<IntegerRing, u16>;

/// Marks an integral outside the retained subgraph, or a rule node.
pub(super) const NONE: u32 = u32::MAX;

/// Coefficients specialized or converted per shared work item.
const CHUNK: usize = 256;

/// The reachable subgraph of one request as compressed rows over ranks.
pub(crate) struct Shape {
    /// The interned identifier of each requested target, in request order.
    pub(super) roots: Vec<Option<u32>>,
    /// Identifier to retained rank, or [`NONE`].
    pub(super) rank: Vec<u32>,
    /// Retained identifiers by rank, in post-order (children first).
    pub(super) nodes: Vec<u32>,
    /// Retained edges of each rank: `offsets[r]..offsets[r + 1]`.
    pub(super) offsets: Vec<u32>,
    pub(super) children: Vec<u32>,
    /// Local coefficient of each retained edge.
    pub(super) coefficient: Vec<u32>,
    /// Graph coefficient of each local coefficient.
    pub(super) used: Vec<u32>,
    /// Sum of inline and heap bytes of the distinct retained coefficient atoms.
    pub(super) used_bytes: usize,
    /// Terminal index of each rank, or [`NONE`] for a rule.
    pub(super) terminal: Vec<u32>,
    /// Rank of each terminal; terminals are in integral order.
    pub(super) terminals: Vec<u32>,
    /// Graph coefficients of every edge of a reachable rule, retained or
    /// not: the expressions whose symbols are the arithmetic variables.
    pub(super) reachable_coefficients: Vec<u32>,
    /// Reachable nodes, retained or not, and requested targets that are not
    /// interned (which the expander counts as leaves).
    pub(super) reachable: usize,
}

/// Reachable nodes of `roots` in post-order. The exact expander's order
/// (`expander`) takes roots from the last and children from the largest;
/// the other takes both from the first.
pub(super) fn post_order(
    graph: &RawGraph,
    roots: &[u32],
    expander: bool,
    context: &RunContext,
) -> Result<Vec<u32>> {
    let mut state = vec![0u8; graph.len()];
    let mut stack = if expander {
        roots.iter().map(|r| (*r, false)).collect::<Vec<_>>()
    } else {
        roots.iter().rev().map(|r| (*r, false)).collect::<Vec<_>>()
    };
    let mut order = Vec::new();
    let mut steps = 0usize;
    while let Some((node, finish)) = stack.pop() {
        steps += 1;
        if steps & 4095 == 0 {
            context.cancellation.check()?;
        }
        if finish {
            state[node as usize] = 2;
            order.push(node);
            continue;
        }
        match state[node as usize] {
            2 => continue,
            1 => return Err(Error::IncompleteReduction("cyclic native reduction".into())),
            _ => {}
        }
        state[node as usize] = 1;
        stack.push((node, true));
        if graph.has_rule(node) {
            let start = stack.len();
            stack.extend(graph.rule(node).map(|(c, _)| (c, false)));
            if !expander {
                stack[start..].reverse();
            }
        }
    }
    Ok(order)
}

impl Shape {
    /// Lay out the subgraph reachable from `targets`, retaining exactly the
    /// paths that reach a leaf, as the exact expander does.
    pub(crate) fn new(
        graph: &RawGraph,
        targets: &[Integral],
        context: &RunContext,
    ) -> Result<Self> {
        context.cancellation.check()?;
        let roots = targets.iter().map(|t| graph.id(t)).collect::<Vec<_>>();
        let interned = roots.iter().flatten().copied().collect::<Vec<_>>();
        let order = post_order(graph, &interned, true, context)?;
        let mut rank = vec![NONE; graph.len()];
        let mut nodes = Vec::new();
        for &node in &order {
            if !graph.has_rule(node) || graph.rule(node).any(|(c, _)| rank[c as usize] != NONE) {
                rank[node as usize] = nodes.len() as u32;
                nodes.push(node);
            }
        }
        let mut seen = vec![false; graph.distinct_coefficients()];
        let mut reachable_coefficients = Vec::new();
        for &node in &order {
            for (_, c) in graph.rule(node) {
                if !std::mem::replace(&mut seen[c as usize], true) {
                    reachable_coefficients.push(c);
                }
            }
        }
        let reachable = order.len() + roots.iter().filter(|r| r.is_none()).count();
        drop(order);
        let mut local = vec![NONE; graph.distinct_coefficients()];
        let mut used = Vec::new();
        let mut used_bytes = 0usize;
        let mut offsets = Vec::with_capacity(nodes.len() + 1);
        let mut children = Vec::new();
        let mut coefficient = Vec::new();
        let mut leaves = Vec::new();
        offsets.push(0);
        for (r, &node) in nodes.iter().enumerate() {
            if r & 4095 == 4095 {
                context.cancellation.check()?;
            }
            if graph.has_rule(node) {
                for (child, c) in graph.rule(node) {
                    let child = rank[child as usize];
                    if child != NONE {
                        if local[c as usize] == NONE {
                            local[c as usize] = used.len() as u32;
                            used.push(c);
                            used_bytes = used_bytes.saturating_add(graph.coefficient_bytes(c));
                        }
                        children.push(child);
                        coefficient.push(local[c as usize]);
                    }
                }
            } else {
                leaves.push(r as u32);
            }
            offsets.push(
                u32::try_from(children.len())
                    .map_err(|_| Error::Limit("compact replay edge overflow".into()))?,
            );
        }
        // Identifiers are ranks in integral order.
        leaves.sort_unstable_by_key(|r| nodes[*r as usize]);
        let mut terminal = vec![NONE; nodes.len()];
        for (t, &r) in leaves.iter().enumerate() {
            terminal[r as usize] = t as u32;
        }
        Ok(Self {
            roots,
            rank,
            nodes,
            offsets,
            children,
            coefficient,
            used,
            used_bytes,
            terminal,
            terminals: leaves,
            reachable_coefficients,
            reachable,
        })
    }

    pub(crate) fn retained(&self) -> usize {
        self.nodes.len()
    }

    pub(super) fn edges(&self, r: u32) -> std::ops::Range<usize> {
        self.offsets[r as usize] as usize..self.offsets[r as usize + 1] as usize
    }

    /// The retained rank of `target`'s root, if any.
    pub(super) fn root_rank(&self, root: Option<u32>) -> Option<u32> {
        root.map(|id| self.rank[id as usize]).filter(|r| *r != NONE)
    }
}

/// Arithmetic variables of a replay and the exact fiber they live on.
pub(super) struct Variables {
    /// Variables of the stored coefficients, including the regulator.
    pub(super) conversion: Arc<Vec<PolyVariable>>,
    /// Arithmetic variables: without the regulator on a fiber.
    pub(super) variables: Arc<Vec<PolyVariable>>,
    pub(super) regulator: Option<usize>,
    value: symbolica::domains::rational::Rational,
}

impl Variables {
    /// The variables of every reachable rule's coefficients, as the exact
    /// expander of those rules uses them.
    pub(super) fn new(
        graph: &RawGraph,
        shape: &Shape,
        fiber: &EpsilonFiber,
        context: &RunContext,
    ) -> Result<Self> {
        let mut symbols = BTreeSet::new();
        for (k, &c) in shape.reachable_coefficients.iter().enumerate() {
            if k & 1023 == 1023 {
                context.cancellation.check()?;
            }
            crate::family::scalar_symbols(graph.coefficient(c).as_view(), &mut symbols)?;
        }
        let conversion = symbols
            .into_iter()
            .map(|a| match a.as_view() {
                AtomView::Var(v) => PolyVariable::Symbol(v.get_symbol()),
                _ => unreachable!(),
            })
            .collect::<Vec<_>>();
        let regulator = conversion
            .iter()
            .position(|v| *v == PolyVariable::Symbol(fiber.symbol));
        let conversion = Arc::new(conversion);
        let variables = match regulator {
            Some(index) => {
                let mut reduced = conversion.as_ref().clone();
                reduced.remove(index);
                Arc::new(reduced)
            }
            None => conversion.clone(),
        };
        Ok(Self {
            conversion,
            variables,
            regulator,
            value: fiber.value.clone(),
        })
    }

    /// The same variables in maps of their own, so that a helper's
    /// polynomials share no reference count with this thread's.
    fn detached(&self) -> Self {
        let conversion = Arc::new(self.conversion.as_ref().clone());
        let variables = if self.regulator.is_some() {
            Arc::new(self.variables.as_ref().clone())
        } else {
            conversion.clone()
        };
        Self {
            conversion,
            variables,
            regulator: self.regulator,
            value: self.value.clone(),
        }
    }

    /// `a` as a fraction of integer polynomials on the fiber.
    fn specialize(&self, a: &Atom) -> Result<(Polynomial, Polynomial)> {
        let polynomial: RationalPolynomial<IntegerRing, u16> = a
            .try_to_rational_polynomial(&Q, &Z, Some(self.conversion.clone()))
            .map_err(|e| Error::Reduction(e.to_string()))?;
        match self.regulator {
            Some(index) => specialize_fraction(
                &polynomial.numerator,
                &polynomial.denominator,
                index,
                &self.value,
                &self.variables,
            ),
            None => Ok((polynomial.numerator, polynomial.denominator)),
        }
    }
}

/// Where a replay shares its independent work: the fit's blocked and idle
/// sample workers, if it runs inside a fit.
pub(super) fn with_workers<R>(context: &RunContext, f: impl FnOnce(Workers<'_>) -> R) -> R {
    let dags = context.symbolic_dags();
    let workers = dags.as_ref().map_or_else(Workers::default, |dags| {
        Workers::new(Some(dags.board()), dags.helpers())
    });
    f(workers)
}

/// Specialize the local coefficients of `shape`, each exactly once; chunks
/// are shared with `workers`, each helper with variables of its own.
pub(super) fn specialize(
    graph: &RawGraph,
    shape: &Shape,
    variables: &Variables,
    workers: Workers<'_>,
    context: &RunContext,
) -> Result<Vec<Vec<(Polynomial, Polynomial)>>> {
    let chunks = shape.used.chunks(CHUNK).collect::<Vec<_>>();
    let mut owner = variables.detached();
    workers
        .map_with(
            &chunks,
            &mut owner,
            || variables.detached(),
            |variables, chunk| {
                context.cancellation.check()?;
                chunk
                    .iter()
                    .map(|&c| variables.specialize(graph.coefficient(c)))
                    .collect::<Result<Vec<_>>>()
            },
        )
        .into_iter()
        .collect()
}

/// Specialized local coefficients, in order: chunks of integer polynomial
/// fractions, or the dense fractions a declined modular attempt kept of
/// them (one active `variable` of `variables`), which
/// [`modular::sparse`](crate::native::modular_replay::sparse) turns back
/// into the same polynomials.
pub(super) enum Specialized {
    Polynomials(Vec<Vec<(Polynomial, Polynomial)>>),
    Dense {
        fractions: Vec<crate::native::modular_replay::Fraction>,
        variables: Arc<Vec<PolyVariable>>,
        variable: Option<usize>,
    },
}

/// Canonical coefficients of specialized fractions, in the same order; the
/// chunks are shared with `workers`, and each is released once converted.
pub(super) fn convert(
    specialized: Specialized,
    workers: Workers<'_>,
    context: &RunContext,
) -> Result<Vec<Coefficient>> {
    fn shared<T>(chunks: Vec<T>) -> Vec<Mutex<Option<T>>> {
        chunks
            .into_iter()
            .map(|chunk| Mutex::new(Some(chunk)))
            .collect()
    }
    fn take<T>(chunk: &Mutex<Option<T>>, context: &RunContext) -> Result<T> {
        context.cancellation.check()?;
        Ok(chunk
            .lock()
            .map_err(|_| Error::Reduction("poisoned coefficient chunk".into()))?
            .take()
            .expect("each chunk is converted once"))
    }
    let converted = match specialized {
        Specialized::Polynomials(specialized) => {
            workers.map(&shared(specialized), |chunk| -> Result<Vec<Coefficient>> {
                let chunk: Vec<(Polynomial, Polynomial)> = take(chunk, context)?;
                Ok(chunk
                    .into_iter()
                    .map(|(n, d)| Coefficient::from_num_den(n, d))
                    .collect::<Vec<_>>())
            })
        }
        Specialized::Dense {
            fractions,
            variables,
            variable,
        } => {
            let mut fractions = fractions.into_iter();
            let dense = std::iter::from_fn(|| {
                let chunk = fractions.by_ref().take(CHUNK).collect::<Vec<_>>();
                (!chunk.is_empty()).then_some(chunk)
            })
            .collect::<Vec<_>>();
            workers.map(&shared(dense), |chunk| -> Result<Vec<Coefficient>> {
                let chunk: Vec<crate::native::modular_replay::Fraction> = take(chunk, context)?;
                // Variables of the chunk's own, as specialization gives
                // each helper.
                let variables = Arc::new(variables.as_ref().clone());
                let sparse = crate::native::modular_replay::sparse;
                Ok(chunk
                    .into_iter()
                    .map(|f| {
                        Coefficient::from_num_den(
                            sparse(&f.numerator, &variables, variable),
                            sparse(&f.denominator, &variables, variable),
                        )
                    })
                    .collect::<Vec<_>>())
            })
        }
    };
    let mut out = Vec::new();
    for chunk in converted {
        out.extend(chunk?);
    }
    Ok(out)
}

/// Specialize and convert the local coefficients of `shape` in one pass.
pub(super) fn coefficients(
    graph: &RawGraph,
    shape: &Shape,
    variables: &Variables,
    workers: Workers<'_>,
    context: &RunContext,
) -> Result<Vec<Coefficient>> {
    let chunks = shape.used.chunks(CHUNK).collect::<Vec<_>>();
    let mut owner = variables.detached();
    let converted = workers.map_with(
        &chunks,
        &mut owner,
        || variables.detached(),
        |variables, chunk| {
            context.cancellation.check()?;
            chunk
                .iter()
                .map(|&c| {
                    let (n, d) = variables.specialize(graph.coefficient(c))?;
                    Ok(Coefficient::from_num_den(n, d))
                })
                .collect::<Result<Vec<_>>>()
        },
    );
    let mut out = Vec::with_capacity(shape.used.len());
    for chunk in converted {
        out.extend(chunk?);
    }
    Ok(out)
}

/// One expanded row: terminal indices in increasing order and their
/// nonzero coefficients.
pub(super) type Row = Vec<(u32, Coefficient)>;

/// The direction of an exact replay of `shape` with `roots` requested
/// targets, as the expander's `substitution` would choose it.
pub(super) fn direction(
    graph: &RawGraph,
    shape: &Shape,
    substitution: ExactSubstitution,
    roots: usize,
    terminals: usize,
    context: &RunContext,
) -> Result<Direction> {
    match substitution {
        ExactSubstitution::TerminalLimit(maximum) => Ok(if terminals <= maximum {
            Direction::Backward
        } else {
            Direction::Forward(ForwardReason::TerminalLimit)
        }),
        ExactSubstitution::Adaptive => plan::direction(graph, shape, roots, context),
    }
}

/// Backward substitution: every retained rank is expanded once, children
/// first, and released after its last use, as is every coefficient. Rows of
/// the retained roots, in rank order of `roots`.
pub(super) fn backward(
    shape: &Shape,
    coefficients: Vec<Coefficient>,
    field: &CoefficientField,
    roots: &[u32],
    context: &RunContext,
) -> Result<Vec<Row>> {
    let ranks = shape.nodes.len();
    let mut uses = vec![0u32; ranks];
    for &root in roots {
        uses[root as usize] += 1;
    }
    for &child in &shape.children {
        uses[child as usize] += 1;
    }
    // Every edge reads its coefficient once, so a coefficient is released
    // with its last edge; the arithmetic is unchanged.
    let mut left = vec![0u32; coefficients.len()];
    for &c in &shape.coefficient {
        left[c as usize] += 1;
    }
    let mut coefficients = coefficients.into_iter().map(Some).collect::<Vec<_>>();
    let mut rows: Vec<Option<Row>> = Vec::with_capacity(ranks);
    rows.resize_with(ranks, || None);
    let mut sums: Vec<CoefficientSum> = Vec::with_capacity(shape.terminals.len());
    sums.resize_with(shape.terminals.len(), CoefficientSum::default);
    let mut touched = Vec::<u32>::new();
    for r in 0..ranks as u32 {
        context.cancellation.check()?;
        let terminal = shape.terminal[r as usize];
        let row = if terminal != NONE {
            vec![(terminal, field.one())]
        } else {
            for e in shape.edges(r) {
                let child = shape.children[e] as usize;
                let local = shape.coefficient[e] as usize;
                let coefficient = coefficients[local].as_ref().expect("read before its last edge");
                for (t, value) in rows[child].as_ref().expect("child expanded first") {
                    let product = field.mul(coefficient, value);
                    if !product.is_zero() {
                        let sum = &mut sums[*t as usize];
                        if sum.bins.is_empty() {
                            touched.push(*t);
                        }
                        sum.push(product, field);
                    }
                }
                left[local] -= 1;
                if left[local] == 0 {
                    coefficients[local] = None;
                }
                uses[child] -= 1;
                if uses[child] == 0 {
                    rows[child] = None;
                }
            }
            touched.sort_unstable();
            touched
                .drain(..)
                .filter_map(|t| {
                    let value = std::mem::take(&mut sums[t as usize]).finish(field);
                    (!value.is_zero()).then_some((t, value))
                })
                .collect()
        };
        rows[r as usize] = Some(row);
    }
    Ok(roots
        .iter()
        .map(|r| rows[*r as usize].take().unwrap_or_default())
        .collect())
}

/// Forward substitution of one root: pending ranks are visited from the
/// root down, so every parent is finished before its children.
/// `pending` holds one empty sum per rank and is left so.
pub(super) fn forward(
    shape: &Shape,
    coefficients: &[Coefficient],
    field: &CoefficientField,
    root: u32,
    pending: &mut [CoefficientSum],
    context: &RunContext,
) -> Result<Row> {
    context.cancellation.check()?;
    pending[root as usize].push(field.one(), field);
    let mut out = Vec::<(u32, CoefficientSum)>::new();
    for r in (0..=root).rev() {
        if pending[r as usize].bins.is_empty() {
            continue;
        }
        context.cancellation.check()?;
        let sum = std::mem::take(&mut pending[r as usize]);
        let terminal = shape.terminal[r as usize];
        if terminal != NONE {
            out.push((terminal, sum));
            continue;
        }
        let value = sum.finish(field);
        if value.is_zero() {
            continue;
        }
        for (k, e) in shape.edges(r).enumerate() {
            if k & 255 == 255 {
                context.cancellation.check()?;
            }
            let product = field.mul(&value, &coefficients[shape.coefficient[e] as usize]);
            if !product.is_zero() {
                pending[shape.children[e] as usize].push(product, field);
            }
        }
    }
    out.sort_unstable_by_key(|(t, _)| *t);
    let mut row = Vec::with_capacity(out.len());
    for (t, sum) in out {
        context.cancellation.check()?;
        let value = sum.finish(field);
        if !value.is_zero() {
            row.push((t, value));
        }
    }
    Ok(row)
}

/// Forward rows of `roots`, shared with `workers`; each helper uses its own
/// field and pending sums.
pub(super) fn forward_rows(
    shape: &Shape,
    coefficients: &[Coefficient],
    variables: &Arc<Vec<PolyVariable>>,
    roots: &[u32],
    workers: Workers<'_>,
    context: &RunContext,
) -> Result<Vec<Row>> {
    let ranks = shape.nodes.len();
    let state = |variables: Arc<Vec<PolyVariable>>| {
        let mut pending = Vec::with_capacity(ranks);
        pending.resize_with(ranks, CoefficientSum::default);
        (CoefficientField::new(variables), pending)
    };
    let mut owner = state(variables.clone());
    workers
        .map_with(
            roots,
            &mut owner,
            || state(Arc::new(variables.as_ref().clone())),
            |(field, pending), &root| {
                let row = forward(shape, coefficients, field, root, pending, context);
                if row.is_err() {
                    // An interrupted row leaves partial sums behind.
                    pending.fill_with(CoefficientSum::default);
                }
                row
            },
        )
        .into_iter()
        .collect()
}
