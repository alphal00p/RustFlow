//! Replay of a compact raw graph on one exact regulator fiber.
//!
//! Small reachable subgraphs, and fibers with more than one remaining
//! variable, are flattened exactly over the fiber's rational function field.
//! Larger univariate (or constant) subgraphs use the certified multi-prime
//! replay of [`super::modular_replay`], which returns the same canonical
//! coefficients; whenever it declines, the subgraph is replayed exactly.
//! Which path runs is a cost decision only ([`ReplayCost`]): an accepted
//! modular replay is proven equal to the exact one.
use super::modular_replay::{self as modular, Fraction, NO_LEAF, Program};
use super::raw_graph::RawGraph;
use super::*;
use symbolica::domains::factorized_rational_polynomial::{
    FactorizedRationalPolynomial, FromNumeratorAndFactorizedDenominator,
};
use symbolica::domains::rational_polynomial::RationalPolynomial;

/// How to flatten a raw graph on a fiber.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum ReplayMode {
    /// Exact rational-function arithmetic only: the reference that tests
    /// compare modular replays against.
    #[cfg_attr(not(test), allow(dead_code))]
    Exact,
    /// Certified modular replay for subgraphs with at least this many
    /// retained nodes, exact otherwise.
    Modular { minimum_nodes: usize },
}

/// Reachable subgraphs from this size on replay modularly by default.
pub(crate) const MODULAR_MIN_NODES: usize = 128;

impl Default for ReplayMode {
    fn default() -> Self {
        Self::Modular {
            minimum_nodes: MODULAR_MIN_NODES,
        }
    }
}

/// What a replay may spend on proving a modular replay.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum ReplayBudget {
    /// Replay exactly without bounding or reconstructing.
    Skip,
    /// Plan at most this many proof work units.
    Work(u128),
}

impl Default for ReplayBudget {
    fn default() -> Self {
        Self::Work(modular::proof::MAX_PROOF_WORK)
    }
}

/// Measured seconds per planned proof work unit, the reconstruction
/// included (10 to 13 ns on the dumped D186 and D187 graphs).
const SECONDS_PER_WORK: f64 = 12e-9;
/// Share of the measured exact replay a proof may be estimated to need.
const ADMIT_SHARE: f64 = 0.8;
/// Share of the measured exact replay a proof may plan once a modular
/// replay of the same target set was measured faster than the exact one.
const MEASURED_SHARE: f64 = 2.0;

/// The measured cost of replaying one target set of one graph, which
/// chooses how the next replay of the same set runs. Choosing never changes
/// the result: an accepted modular replay is proven equal to the exact one.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct ReplayCost {
    /// Seconds of the last exact expansion.
    pub(crate) exact: Option<f64>,
    /// Seconds of the last modular replay that passed admission, plus the
    /// exact expansion that followed if it declined after all.
    pub(crate) modular: Option<f64>,
    /// Seconds estimated for a proof that admission declined.
    pub(crate) estimate: Option<f64>,
}

impl ReplayCost {
    /// The budget of the next replay: the fixed default until the exact
    /// replay has been timed; then a modular replay only if one was measured
    /// faster, or, before any was measured, if its proof is estimated well
    /// below the exact replay.
    pub(crate) fn budget(&self) -> ReplayBudget {
        let Some(exact) = self.exact else {
            return ReplayBudget::default();
        };
        let share = match self.modular {
            Some(modular) if modular < exact => MEASURED_SHARE,
            Some(_) => return ReplayBudget::Skip,
            None if self.estimate.is_some_and(|e| e > ADMIT_SHARE * exact) => {
                return ReplayBudget::Skip;
            }
            None => ADMIT_SHARE,
        };
        // The measured share is the whole budget: the fixed default
        // applies only while the exact cost is unknown, so a 10 ms exact
        // replay never admits a 50 ms proof.
        ReplayBudget::Work((share * exact / SECONDS_PER_WORK).min(u128::MAX as f64) as u128)
    }

    /// Record how a replay ran.
    pub(crate) fn record(&mut self, report: &ReplayReport) {
        if report.modular {
            self.modular = Some(report.modular_seconds);
            self.estimate = None;
            return;
        }
        self.exact = Some(report.exact_seconds);
        if report.admitted {
            self.modular = Some(report.modular_seconds + report.exact_seconds);
        } else if matches!(
            report.declined.as_deref(),
            Some("Proof" | "Overflow" | "ProofMemory")
        ) {
            self.estimate = Some(report.proof.work as f64 * SECONDS_PER_WORK);
        }
    }
}

/// How one replay ran, for progress reports.
#[derive(Clone, Debug, Default)]
pub(crate) struct ReplayReport {
    pub(crate) retained: usize,
    pub(crate) modular: bool,
    pub(crate) declined: Option<String>,
    /// Whether the budget skipped the modular replay.
    pub(crate) skipped: bool,
    /// Whether the proof's planned work was admitted.
    pub(crate) admitted: bool,
    /// Seconds of the modular attempt and of the exact expansion.
    pub(crate) modular_seconds: f64,
    pub(crate) exact_seconds: f64,
    pub(crate) points: usize,
    pub(crate) primes: usize,
    pub(crate) max_degree: usize,
    pub(crate) restrictions: usize,
    pub(crate) forward: bool,
    pub(crate) seconds: [f64; 5],
    /// The acceptance proof: proven degree and height bounds, and the
    /// primes and points it checked.
    pub(crate) proof: ProofSummary,
}

/// What the acceptance proof of a modular replay needed.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct ProofSummary {
    pub(crate) degree: usize,
    pub(crate) bits: f64,
    pub(crate) primes: usize,
    pub(crate) points: usize,
    /// Planned work units of the admission or the proof.
    pub(crate) work: u128,
    /// Seconds spent bounding the rows, and checking them.
    pub(crate) bounds_seconds: f64,
    pub(crate) check_seconds: f64,
}

impl std::fmt::Display for ReplayReport {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.modular {
            write!(
                f,
                "modular: {} nodes, {} points, {} primes, degree {}, {} prunings{}; passes {:.3} s, interpolation {:.3} s, lifting {:.3} s, proof {:.3} s (bounds {:.3} s, checks {:.3} s; degree {}, {:.0} bits, {} primes, {} points), conversion {:.3} s",
                self.retained,
                self.points,
                self.primes,
                self.max_degree,
                self.restrictions,
                if self.forward { ", forward" } else { "" },
                self.seconds[0],
                self.seconds[1],
                self.seconds[2],
                self.seconds[3],
                self.proof.bounds_seconds,
                self.proof.check_seconds,
                self.proof.degree,
                self.proof.bits,
                self.proof.primes,
                self.proof.points,
                self.seconds[4],
            )
        } else if self.skipped {
            write!(
                f,
                "exact: {} nodes, modular skipped (measured costlier)",
                self.retained
            )
        } else if let Some(reason) = &self.declined {
            write!(
                f,
                "exact: {} nodes, modular declined ({reason}; proof degree {}, {:.0} bits, ~{:.1e} work, bounds {:.3} s)",
                self.retained,
                self.proof.degree,
                self.proof.bits,
                self.proof.work as f64,
                self.proof.bounds_seconds
            )
        } else {
            write!(f, "exact: {} nodes", self.retained)
        }
    }
}

/// The specialized guards of a raw graph on a fiber, as `replay_raw`.
fn fiber_guards(graph: &RawGraph, fiber: &EpsilonFiber, context: &RunContext) -> Result<Vec<Atom>> {
    let mut guards = BTreeSet::new();
    for guard in graph.guards() {
        context.cancellation.check()?;
        for factor in specialize_guard(guard, fiber)? {
            guards.insert(factor);
        }
    }
    Ok(guards.into_iter().collect())
}

/// Reachable nodes of `roots` in post-order (children first).
fn post_order(graph: &RawGraph, roots: &[u32], context: &RunContext) -> Result<Vec<u32>> {
    let mut state = ahash::HashMap::<u32, u8>::default();
    let mut stack = roots.iter().rev().map(|r| (*r, false)).collect::<Vec<_>>();
    let mut order = Vec::new();
    while let Some((node, finish)) = stack.pop() {
        if order.len() & 4095 == 4095 {
            context.cancellation.check()?;
        }
        if finish {
            state.insert(node, 2);
            order.push(node);
            continue;
        }
        match state.get(&node) {
            Some(2) => continue,
            Some(1) => {
                return Err(Error::IncompleteReduction("cyclic native reduction".into()));
            }
            _ => {}
        }
        state.insert(node, 1);
        stack.push((node, true));
        if graph.has_rule(node) {
            let children = graph.rule(node).map(|(c, _)| c).collect::<Vec<_>>();
            stack.extend(children.into_iter().rev().map(|c| (c, false)));
        }
    }
    Ok(order)
}

/// Flatten `targets` through a compact raw graph on one exact regulator
/// fiber, like [`replay_raw`], spending at most `budget` on a modular proof.
pub(crate) fn replay_graph(
    graph: &RawGraph,
    targets: &[Integral],
    fiber: &EpsilonFiber,
    substitution: ExactSubstitution,
    context: &RunContext,
    mode: ReplayMode,
    budget: ReplayBudget,
) -> Result<(RawReplay, ReplayReport)> {
    let (mut replays, report) = replay_graph_groups(
        graph,
        &[targets],
        fiber,
        substitution,
        context,
        mode,
        budget,
    )?;
    Ok((replays.pop().expect("one group"), report))
}

/// [`replay_graph`] of several target groups in one pass over the union of
/// their subgraphs. A target's row is its canonical flattening through the
/// graph, whichever other targets replay with it, so each group's replay
/// equals its own [`replay_graph`] replay; `budget` applies to the union.
pub(crate) fn replay_graph_groups(
    graph: &RawGraph,
    groups: &[&[Integral]],
    fiber: &EpsilonFiber,
    substitution: ExactSubstitution,
    context: &RunContext,
    mode: ReplayMode,
    budget: ReplayBudget,
) -> Result<(Vec<RawReplay>, ReplayReport)> {
    let mut unique = BTreeSet::new();
    let targets = groups
        .iter()
        .flat_map(|g| g.iter())
        .filter(|t| unique.insert(*t))
        .cloned()
        .collect::<Vec<_>>();
    let (rows, guards, report) =
        replay_rows(graph, &targets, fiber, substitution, context, mode, budget)?;
    let replays = groups
        .iter()
        .map(|group| {
            let rows = group
                .iter()
                .filter_map(|t| rows.get(t).map(|r| (t.clone(), r.clone())))
                .collect();
            assemble(graph, group, rows, guards.clone())
        })
        .collect::<Result<Vec<_>>>()?;
    Ok((replays, report))
}

/// The rows of `targets` and the graph's guards on the fiber.
fn replay_rows(
    graph: &RawGraph,
    targets: &[Integral],
    fiber: &EpsilonFiber,
    substitution: ExactSubstitution,
    context: &RunContext,
    mode: ReplayMode,
    budget: ReplayBudget,
) -> Result<(ExactRows, Vec<Atom>, ReplayReport)> {
    context.cancellation.check()?;
    let guards = fiber_guards(graph, fiber, context)?;
    let mut report = ReplayReport::default();
    let ids = targets
        .iter()
        .map(|t| graph.id(t))
        .collect::<Option<Vec<_>>>();
    let roots = ids.unwrap_or_else(|| targets.iter().filter_map(|t| graph.id(t)).collect());
    let order = post_order(graph, &roots, context)?;
    let mut retained = ahash::HashSet::<u32>::default();
    for &node in &order {
        if !graph.has_rule(node) || graph.rule(node).any(|(c, _)| retained.contains(&c)) {
            retained.insert(node);
        }
    }
    report.retained = retained.len();
    if let ReplayMode::Modular { minimum_nodes } = mode
        && retained.len() >= minimum_nodes
        && roots.len() == targets.len()
    {
        if let ReplayBudget::Work(max_work) = budget {
            let started = std::time::Instant::now();
            let rows = modular_rows(
                graph,
                targets,
                &order,
                &retained,
                fiber,
                context,
                max_work,
                &mut report,
            )?;
            report.modular_seconds = started.elapsed().as_secs_f64();
            match rows {
                Ok(rows) => {
                    report.modular = true;
                    return Ok((rows, guards, report));
                }
                Err(reason) => report.declined = Some(reason),
            }
        } else {
            report.skipped = true;
        }
    }
    let started = std::time::Instant::now();
    let reduction = graph.rules_of(order.iter().copied());
    let mut expander =
        Expander::on_fiber(&reduction, context, Some(fiber))?.with_substitution(substitution);
    let expansions = expander.expand_many(targets, 0)?;
    drop(expander);
    let rows = expansions
        .into_iter()
        .map(|(integral, terms)| {
            let terms = terms
                .iter()
                .map(|(i, c)| (i.clone(), coefficient_atom(c)))
                .collect::<LinearCombination>();
            (integral, terms)
        })
        .collect::<BTreeMap<_, _>>();
    report.exact_seconds = started.elapsed().as_secs_f64();
    Ok((rows, guards, report))
}

/// Exact rows keyed by target, nonzero entries only.
type ExactRows = BTreeMap<Integral, LinearCombination>;

fn assemble(
    graph: &RawGraph,
    targets: &[Integral],
    rows: ExactRows,
    guards: Vec<Atom>,
) -> Result<RawReplay> {
    let mut leaves = BTreeSet::new();
    let mut uncovered = BTreeSet::new();
    let mut rules = BTreeMap::new();
    for (integral, terms) in rows {
        for leaf in terms.keys() {
            if !graph.id(leaf).is_some_and(|id| graph.visited(id)) {
                uncovered.insert(leaf.clone());
            }
            leaves.insert(leaf.clone());
        }
        if graph.contains_rule(&integral) {
            rules.insert(integral, terms);
        }
    }
    if !uncovered.is_empty() {
        return Ok(RawReplay::Uncovered(uncovered));
    }
    let out = Reduction {
        rules,
        residuals: leaves.into_iter().collect(),
        nonzero_conditions: guards,
    };
    for target in targets {
        out.expand(target)?;
    }
    Ok(RawReplay::Reduced(out))
}

/// The modular rows of `targets`, or why the subgraph must replay exactly.
#[allow(clippy::too_many_arguments)]
fn modular_rows(
    graph: &RawGraph,
    targets: &[Integral],
    order: &[u32],
    retained: &ahash::HashSet<u32>,
    fiber: &EpsilonFiber,
    context: &RunContext,
    max_work: u128,
    report: &mut ReplayReport,
) -> Result<std::result::Result<ExactRows, String>> {
    // Distinct coefficients of retained edges, specialized exactly once.
    let mut local = ahash::HashMap::<u32, u32>::default();
    let mut used = Vec::new();
    for &node in order.iter().filter(|n| retained.contains(*n)) {
        for (child, c) in graph.rule(node) {
            if retained.contains(&child) {
                local.entry(c).or_insert_with(|| {
                    used.push(c);
                    used.len() as u32 - 1
                });
            }
        }
    }
    let mut symbols = BTreeSet::new();
    for &c in &used {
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
    let variables = Arc::new(
        conversion
            .iter()
            .enumerate()
            .filter(|(i, _)| Some(*i) != regulator)
            .map(|(_, v)| v.clone())
            .collect::<Vec<_>>(),
    );
    let conversion = Arc::new(conversion);
    let mut specialized = Vec::with_capacity(used.len());
    let mut active = BTreeSet::new();
    for (k, &c) in used.iter().enumerate() {
        if k & 255 == 255 {
            context.cancellation.check()?;
        }
        let polynomial: RationalPolynomial<IntegerRing, u16> = graph
            .coefficient(c)
            .try_to_rational_polynomial(&Q, &Z, Some(conversion.clone()))
            .map_err(|e| Error::Reduction(e.to_string()))?;
        let (numerator, denominator) = match regulator {
            Some(index) => specialize_fraction(
                &polynomial.numerator,
                &polynomial.denominator,
                index,
                &fiber.value,
                &variables,
            )?,
            None => (polynomial.numerator, polynomial.denominator),
        };
        for polynomial in [&numerator, &denominator]
            .into_iter()
            .filter(|p| p.nvars() > 0)
        {
            for exponents in polynomial.exponents_iter() {
                active.extend(
                    exponents
                        .iter()
                        .enumerate()
                        .filter(|(_, e)| **e != 0)
                        .map(|(i, _)| i),
                );
            }
        }
        specialized.push((numerator, denominator));
    }
    if active.len() > 1 {
        return Ok(Err(format!("{} variables", active.len())));
    }
    let variable = active.first().copied();
    let coefficients = specialized
        .iter()
        .map(|(n, d)| Fraction {
            numerator: modular::dense(n, variable).expect("one active variable"),
            denominator: modular::dense(d, variable).expect("one active variable"),
        })
        .collect::<Vec<_>>();

    // The retained subgraph as a post-ordered program; leaves in integral
    // order.
    let mut position = ahash::HashMap::<u32, u32>::default();
    let mut leaf_ids = Vec::new();
    let mut program = Program {
        offsets: vec![0],
        leaf: Vec::new(),
        children: Vec::new(),
        coefficient: Vec::new(),
        coefficients,
        roots: Vec::new(),
        leaves: 0,
    };
    let mut leaves = order
        .iter()
        .filter(|n| retained.contains(*n) && !graph.has_rule(**n))
        .copied()
        .collect::<Vec<_>>();
    leaves.sort_unstable();
    let leaf_index = leaves
        .iter()
        .enumerate()
        .map(|(k, id)| (*id, k as u32))
        .collect::<ahash::HashMap<_, _>>();
    for &node in order.iter().filter(|n| retained.contains(*n)) {
        position.insert(node, program.leaf.len() as u32);
        if graph.has_rule(node) {
            program.leaf.push(NO_LEAF);
            for (child, c) in graph.rule(node) {
                if retained.contains(&child) {
                    program.children.push(position[&child]);
                    program.coefficient.push(local[&c]);
                }
            }
        } else {
            program.leaf.push(leaf_index[&node]);
        }
        program.offsets.push(program.children.len() as u32);
    }
    program.leaves = leaves.len();
    leaf_ids.extend(leaves);
    let mut unique = BTreeSet::new();
    let mut roots = Vec::new();
    for target in targets {
        if unique.insert(target.clone()) {
            let id = graph.id(target).expect("interned target");
            roots.push((target.clone(), position.get(&id).copied()));
        }
    }
    program.roots = roots.iter().filter_map(|(_, p)| *p).collect();
    let mut telemetry = modular::Telemetry::default();
    let check = || context.cancellation.check();
    let started = std::time::Instant::now();
    let replayed = modular::replay(&program, &mut telemetry, max_work, &check)?;
    let total = started.elapsed().as_secs_f64();
    report.points = telemetry.points;
    report.primes = telemetry.primes;
    report.max_degree = telemetry.max_degree;
    report.restrictions = telemetry.restrictions;
    report.forward = telemetry.forward;
    report.admitted = telemetry.admitted;
    report.proof = ProofSummary {
        degree: telemetry.proof.max_degree,
        bits: telemetry.proof.max_bits,
        primes: telemetry.proof.primes,
        points: telemetry.proof.points,
        work: telemetry.proof.work,
        bounds_seconds: telemetry.proof.bounds_seconds,
        check_seconds: telemetry.proof.check_seconds,
    };
    report.seconds = [
        telemetry.evaluation,
        telemetry.interpolation,
        telemetry.lifting,
        total - telemetry.evaluation - telemetry.interpolation - telemetry.lifting,
        0.0,
    ];
    let started = std::time::Instant::now();
    let rows = match replayed {
        Ok(rows) => rows,
        Err(decline) => return Ok(Err(format!("{decline:?}"))),
    };
    drop(program);

    // Canonical coefficients, sharing denominator factorizations.
    let mut converter = Converter {
        variables: if variable.is_some() {
            Arc::new(vec![variables[variable.unwrap()].clone()])
        } else {
            Arc::new(Vec::new())
        },
        factors: Default::default(),
    };
    let mut out = ExactRows::new();
    let mut rows = rows.into_iter();
    for (target, position) in roots {
        context.cancellation.check()?;
        let row = if position.is_some() {
            rows.next().expect("one row per retained root")
        } else {
            Vec::new()
        };
        let terms = row
            .into_iter()
            .map(|(leaf, f)| (graph.integral(leaf_ids[leaf as usize]), converter.atom(&f)))
            .collect::<LinearCombination>();
        out.insert(target, terms);
    }
    report.seconds[4] = started.elapsed().as_secs_f64();
    Ok(Ok(out))
}

type Polynomial = MultivariatePolynomial<IntegerRing, u16>;

/// Converts reconstructed functions into the canonical factorized form of
/// exact replay, factoring each distinct denominator once.
struct Converter {
    variables: Arc<Vec<PolyVariable>>,
    factors: ahash::HashMap<Vec<Integer>, Vec<(Polynomial, usize)>>,
}

impl Converter {
    fn polynomial(&self, coefficients: &[Integer]) -> Polynomial {
        let mut p = Polynomial::new(&Z, Some(coefficients.len()), self.variables.clone());
        if self.variables.is_empty() {
            return match coefficients.first() {
                Some(c) => p.constant(c.clone()),
                None => p,
            };
        }
        for (k, c) in coefficients.iter().enumerate() {
            if !c.is_zero() {
                p.append_monomial(c.clone(), &[k as u16]);
            }
        }
        p
    }

    fn atom(&mut self, f: &modular::Function) -> Atom {
        let lcm = f
            .numerator
            .iter()
            .chain(&f.denominator)
            .fold(Integer::one(), |l, c| l.lcm(c.denominator_ref()));
        let scale = |c: &Rational| c.numerator_ref() * &(&lcm / c.denominator_ref());
        let numerator = f.numerator.iter().map(scale).collect::<Vec<_>>();
        let denominator = f.denominator.iter().map(scale).collect::<Vec<_>>();
        let n = self.polynomial(&numerator);
        let factors = match self.factors.get(&denominator) {
            Some(factors) => factors.clone(),
            // A constant denominator has no factors to share.
            None if self.variables.is_empty() => vec![(self.polynomial(&denominator), 1)],
            None => {
                let factors = self.polynomial(&denominator).factor();
                self.factors.insert(denominator.clone(), factors.clone());
                factors
            }
        };
        // Reconstructed fractions are reduced; keep the factorization only
        // if no factor divides the numerator, else let Symbolica cancel.
        let reduced = factors
            .iter()
            .all(|(base, _)| base.is_constant() || n.gcd(base).is_constant());
        let value = if reduced {
            FactorizedRationalPolynomial::from_num_den(n, factors, &Z, false)
        } else {
            FactorizedRationalPolynomial::from_num_den(
                n,
                vec![(self.polynomial(&denominator), 1)],
                &Z,
                true,
            )
        };
        rational_atom(&value)
    }
}
