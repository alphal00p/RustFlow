//! Finite-field support of a raw build's search frontier.
//!
//! A raw symbolic build next searches the terminal integrals whose
//! coefficients in its targets do not vanish on the builder's regulator
//! fiber. The exact frontier expansion computes those coefficients as
//! rational functions only to read off which ones are nonzero, and the raw
//! graph keeps none of them. Here the same dependency graph is evaluated at
//! pseudo-random points modulo word primes instead, with the regulator pinned
//! to the image of its fiber value and pseudo-random root weights.
//!
//! A nonzero image proves a nonzero coefficient, so the support never
//! contains an integral the exact expansion would drop. A zero image can hide
//! a nonzero coefficient only if every evaluated prime divides it at its
//! point, which has negligible probability. Such an integral would merely not
//! be searched yet: every replay checks that each surviving leaf is a searched
//! integral and reports an unsearched one, and the family's graph is then
//! extended by an exact search. The support thus only steers which integrals
//! are searched; no reduction is ever accepted on its evidence.
use super::rule_index::RuleIndex;
use crate::{CancellationToken, Integral, Result};
use ahash::HashMap;
use std::collections::BTreeSet;
use symbolica::{domains::finite_field::ToFiniteField, prelude::*};

const PRIMES: [u64; 3] = [2_147_483_647, 1_000_000_007, 1_000_000_009];
/// Images whose supports are united. Each must be regular at its point.
const IMAGES: usize = 2;
const MAX_POWER: u64 = 1 << 16;

type Residue = <Zp64 as Set>::Element;

/// Why an image is not available at a point.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Skip {
    /// A denominator vanishes at the point; another prime may be regular.
    Singular,
    /// The coefficients are not rational functions of plain symbols.
    Unsupported,
}

struct Point {
    field: Zp64,
    prime: u64,
    symbols: HashMap<Symbol, Residue>,
}

/// A pseudo-random nonzero residue, reproducible from its inputs.
fn draw(field: &Zp64, prime: u64, tag: &[u8], data: &[u8]) -> Residue {
    let mut hash = blake3::Hasher::new();
    hash.update(b"rustflow-raw-support-v1");
    hash.update(&prime.to_le_bytes());
    hash.update(tag);
    hash.update(data);
    let bytes = hash.finalize();
    let value = u64::from_le_bytes(bytes.as_bytes()[..8].try_into().unwrap());
    field.to_element(value % (prime - 1) + 1)
}

impl Point {
    fn new(prime: u64, pinned: (Symbol, &Rational)) -> std::result::Result<Self, Skip> {
        let field = Zp64::new(prime);
        let value = rational(&field, pinned.1)?;
        let mut symbols = HashMap::default();
        symbols.insert(pinned.0, value);
        Ok(Self {
            field,
            prime,
            symbols,
        })
    }

    fn coordinate(&mut self, symbol: Symbol) -> std::result::Result<Residue, Skip> {
        if let Some(value) = self.symbols.get(&symbol) {
            return Ok(*value);
        }
        if symbol.is_builtin() || symbol.get_evaluation_info().is_some() {
            return Err(Skip::Unsupported);
        }
        let value = draw(
            &self.field,
            self.prime,
            b"symbol",
            symbol.get_name().as_bytes(),
        );
        self.symbols.insert(symbol, value);
        Ok(value)
    }

    fn eval(&mut self, atom: AtomView<'_>) -> std::result::Result<Residue, Skip> {
        Ok(match atom {
            AtomView::Num(_) => rational(&self.field, &literal(atom)?)?,
            AtomView::Var(var) => self.coordinate(var.get_symbol())?,
            AtomView::Add(add) => {
                let mut sum = self.field.zero();
                for term in add.iter() {
                    let term = self.eval(term)?;
                    sum = self.field.add(&sum, &term);
                }
                sum
            }
            AtomView::Mul(mul) => {
                let mut product = self.field.one();
                for factor in mul.iter() {
                    let factor = self.eval(factor)?;
                    product = self.field.mul(&product, &factor);
                }
                product
            }
            AtomView::Pow(pow) => {
                let (base, exponent) = pow.get_base_exp();
                let exponent = literal(exponent)?;
                if !exponent.is_integer() {
                    return Err(Skip::Unsupported);
                }
                let exponent = exponent.numerator_ref().to_i64().ok_or(Skip::Unsupported)?;
                if exponent.unsigned_abs() > MAX_POWER {
                    return Err(Skip::Unsupported);
                }
                let mut base = self.eval(base)?;
                if exponent < 0 {
                    base = self.field.try_inv(&base).ok_or(Skip::Singular)?;
                }
                self.field.pow(&base, exponent.unsigned_abs())
            }
            AtomView::Fun(_) => return Err(Skip::Unsupported),
        })
    }
}

fn literal(atom: AtomView<'_>) -> std::result::Result<Rational, Skip> {
    if let AtomView::Num(num) = atom
        && let Coefficient::Complex(value) = num.get_coeff_view().to_owned()
        && value.im.is_zero()
    {
        return Ok(value.re);
    }
    Err(Skip::Unsupported)
}

fn rational(field: &Zp64, value: &Rational) -> std::result::Result<Residue, Skip> {
    let numerator = value.numerator_ref().to_finite_field(field);
    if value.is_integer() {
        return Ok(numerator);
    }
    let denominator = value.denominator_ref().to_finite_field(field);
    let inverse = field.try_inv(&denominator).ok_or(Skip::Singular)?;
    Ok(field.mul(&numerator, &inverse))
}

/// Coefficient images at each prime's point on one fiber, kept across the
/// raw frontier passes of a build, by coefficient id of the build's
/// [`RuleIndex`]. A build decides its frontier support many times over a
/// dependency graph that only grows, and an image depends on nothing but the
/// coefficient and the point (whose coordinates are drawn reproducibly from
/// the prime and the symbol's name), so a pass reuses the images earlier
/// passes evaluated instead of evaluating every coefficient again.
///
/// The images belong to one index: its coefficient ids number them.
#[derive(Default)]
pub(super) struct Images {
    fiber: Option<(Symbol, Rational)>,
    points: Vec<std::result::Result<Point, Skip>>,
    /// Per prime, each coefficient's image, by coefficient id.
    residues: Vec<Vec<Option<std::result::Result<Residue, Skip>>>>,
}

impl Images {
    /// Keep the images if `pinned` is their fiber; start afresh otherwise.
    fn pin(&mut self, pinned: (Symbol, &Rational)) {
        if self
            .fiber
            .as_ref()
            .is_some_and(|(symbol, value)| *symbol == pinned.0 && value == pinned.1)
        {
            return;
        }
        *self = Self {
            fiber: Some((pinned.0, pinned.1.clone())),
            points: PRIMES.iter().map(|&prime| Point::new(prime, pinned)).collect(),
            residues: PRIMES.iter().map(|_| Vec::new()).collect(),
        };
    }
}

/// One prime's point and its cached images.
struct PrimeImages<'a> {
    point: &'a mut Point,
    residues: &'a mut Vec<Option<std::result::Result<Residue, Skip>>>,
}

impl PrimeImages<'_> {
    /// The image of the coefficient numbered `id` in `index`.
    fn residue(&mut self, index: &RuleIndex, id: u32) -> std::result::Result<Residue, Skip> {
        let slot = id as usize;
        if slot >= self.residues.len() {
            self.residues.resize(index.coefficient_count().max(slot + 1), None);
        }
        if let Some(value) = self.residues[slot] {
            return value;
        }
        let value = self.point.eval(index.coefficient(id).as_view());
        self.residues[slot] = Some(value);
        value
    }
}

/// The dependency graph of a raw build's roots, laid out once per pass.
struct Graph {
    /// The reachable integrals' ids in the index, children before parents,
    /// in the order of `native::dependency_plan` (the same depth-first
    /// search).
    nodes: Vec<u32>,
    /// Each integral's rule as a range of `edges`; `None` for a terminal.
    rules: Vec<Option<std::ops::Range<usize>>>,
    /// Each rule's children (indices of `nodes`) and coefficient ids, in the
    /// rule's order.
    edges: Vec<(usize, u32)>,
    /// The integrals on a dependency path to a terminal integral with at
    /// least the requested number of lines.
    retained: Vec<bool>,
    /// The roots' indices, in the roots' order.
    roots: Vec<usize>,
}

impl Graph {
    fn new(
        index: &RuleIndex,
        roots: &[u32],
        minimum_lines: usize,
        cancellation: &CancellationToken,
    ) -> Result<Self> {
        /// Not reached, and on the search path; any other value is a
        /// finished integral's index in `nodes`.
        const UNSEEN: usize = usize::MAX;
        const OPEN: usize = usize::MAX - 1;
        enum Step {
            Enter(u32),
            Leave(u32),
        }
        let mut position = vec![UNSEEN; index.len()];
        let mut nodes = Vec::new();
        let mut stack = roots.iter().copied().map(Step::Enter).collect::<Vec<_>>();
        while let Some(step) = stack.pop() {
            cancellation.check()?;
            match step {
                Step::Leave(node) => {
                    position[node as usize] = nodes.len();
                    nodes.push(node);
                }
                Step::Enter(node) => {
                    match position[node as usize] {
                        UNSEEN => {}
                        OPEN => {
                            return Err(crate::Error::IncompleteReduction(
                                "cyclic native reduction".into(),
                            ));
                        }
                        _ => continue,
                    }
                    position[node as usize] = OPEN;
                    stack.push(Step::Leave(node));
                    if let Some(children) = index.rule(node) {
                        stack.extend(children.iter().map(|&(child, _)| Step::Enter(child)));
                    }
                }
            }
        }
        // Every child left the search before its parent did.
        let mut graph = Self {
            rules: Vec::with_capacity(nodes.len()),
            edges: Vec::new(),
            retained: Vec::with_capacity(nodes.len()),
            roots: roots.iter().map(|&root| position[root as usize]).collect(),
            nodes: Vec::new(),
        };
        for &node in &nodes {
            let keep = if let Some(children) = index.rule(node) {
                let first = graph.edges.len();
                graph.edges.extend(
                    children
                        .iter()
                        .map(|&(child, coefficient)| (position[child as usize], coefficient)),
                );
                graph.rules.push(Some(first..graph.edges.len()));
                graph.edges[first..].iter().any(|&(child, _)| graph.retained[child])
            } else {
                graph.rules.push(None);
                index.lines(node) >= minimum_lines
            };
            graph.retained.push(keep);
        }
        graph.nodes = nodes;
        Ok(graph)
    }
}

/// The retained integrals with a nonzero image of a random combination of
/// the roots' coefficients at the point of `images`.
fn image(
    graph: &Graph,
    index: &RuleIndex,
    mut images: PrimeImages<'_>,
    cancellation: &CancellationToken,
) -> Result<std::result::Result<Vec<bool>, Skip>> {
    let (field, modulus) = (images.point.field.clone(), images.point.prime);
    let mut row = vec![field.zero(); graph.nodes.len()];
    for (position, &root) in graph.roots.iter().enumerate() {
        if graph.retained[root] {
            let weight = draw(&field, modulus, b"root", &(position as u64).to_le_bytes());
            row[root] = field.add(&row[root], &weight);
        }
    }
    // Visit parents first, pushing each nonzero row entry through its rule
    // into the retained children.
    let mut visited = 0usize;
    for id in (0..graph.nodes.len()).rev() {
        if !graph.retained[id] || field.is_zero(&row[id]) {
            continue;
        }
        let Some(range) = graph.rules[id].clone() else {
            continue;
        };
        let weight = row[id];
        for &(child, coefficient) in &graph.edges[range] {
            visited += 1;
            if visited & 1023 == 0 {
                cancellation.check()?;
            }
            if !graph.retained[child] {
                continue;
            }
            let value = match images.residue(index, coefficient) {
                Ok(value) => value,
                Err(skip) => return Ok(Err(skip)),
            };
            let product = field.mul(&weight, &value);
            row[child] = field.add(&row[child], &product);
        }
    }
    Ok(Ok(row.iter().map(|value| !field.is_zero(value)).collect()))
}

/// The support of the roots' expansion over the terminal integrals with at
/// least `minimum_lines` lines on the fiber `pinned`, from the united images
/// at [`IMAGES`] regular points, or why it is not available; with the number
/// of integrals on a dependency path to such a terminal. `index` holds the
/// build's rules; `images` keeps the coefficient images for later calls on
/// the same fiber and index.
pub(super) fn frontier_support(
    index: &mut RuleIndex,
    roots: &[Integral],
    minimum_lines: usize,
    pinned: (Symbol, &Rational),
    images: &mut Images,
    cancellation: &CancellationToken,
) -> Result<(usize, std::result::Result<BTreeSet<Integral>, Skip>)> {
    let roots = roots.iter().map(|root| index.node(root)).collect::<Vec<_>>();
    let index = &*index;
    let graph = Graph::new(index, &roots, minimum_lines, cancellation)?;
    let retained = graph.retained.iter().filter(|&&keep| keep).count();
    images.pin(pinned);
    let mut nonzero = vec![false; graph.nodes.len()];
    let mut taken = 0;
    let mut skipped = Skip::Singular;
    for (point, residues) in images.points.iter_mut().zip(images.residues.iter_mut()) {
        cancellation.check()?;
        let point = match point {
            Ok(point) => point,
            Err(skip) => {
                skipped = *skip;
                continue;
            }
        };
        match image(&graph, index, PrimeImages { point, residues }, cancellation)? {
            Ok(witnessed) => {
                for (all, one) in nonzero.iter_mut().zip(witnessed) {
                    *all |= one;
                }
                taken += 1;
                if taken == IMAGES {
                    break;
                }
            }
            Err(Skip::Unsupported) => return Ok((retained, Err(Skip::Unsupported))),
            Err(Skip::Singular) => skipped = Skip::Singular,
        }
    }
    if taken < IMAGES {
        return Ok((retained, Err(skipped)));
    }
    let support = (0..graph.nodes.len())
        .filter(|&id| graph.retained[id] && nonzero[id] && graph.rules[id].is_none())
        .map(|id| index.integral(graph.nodes[id]).clone())
        .collect();
    Ok((retained, Ok(support)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reduction::LinearCombination;
    use std::collections::BTreeMap;

    fn atom(text: &str) -> Atom {
        Atom::parse(text, "raw_support", Default::default()).unwrap()
    }

    fn i(index: i16) -> Integral {
        Integral(vec![index])
    }

    fn support(
        rules: &BTreeMap<Integral, LinearCombination>,
        roots: &[Integral],
        minimum_lines: usize,
        pinned: (Symbol, &Rational),
    ) -> std::result::Result<BTreeSet<Integral>, Skip> {
        frontier_support(
            &mut RuleIndex::new(rules),
            roots,
            minimum_lines,
            pinned,
            &mut Images::default(),
            &CancellationToken::default(),
        )
        .unwrap()
        .1
    }

    #[test]
    fn modular_support_drops_exact_cancellations_and_keeps_fiber_zeros_out() {
        let eps = symbol!("raw_support::raw_support_eps");
        let rules = BTreeMap::from([
            // 1 -> 3 + x 4 ; 2 -> 3 - x 4 + (eps - 1/2) 5 ; 3 -> 6/(x - eps)
            (
                i(1),
                BTreeMap::from([(i(3), atom("1")), (i(4), atom("raw_support_x"))]),
            ),
            (
                i(2),
                BTreeMap::from([
                    (i(3), atom("1")),
                    (i(4), atom("-raw_support_x")),
                    (i(5), atom("raw_support_eps - 1/2")),
                ]),
            ),
            (
                i(3),
                BTreeMap::from([(i(6), atom("1/(raw_support_x - raw_support_eps)"))]),
            ),
            // 7 -> 4 - 4: the coefficient cancels exactly.
            (
                i(7),
                BTreeMap::from([(i(4), atom("raw_support_x - raw_support_x"))]),
            ),
        ]);
        let roots = [i(1), i(2), i(7)];
        // 5 vanishes on the fiber eps = 1/2; 4 survives through 1 and 2.
        let half = Rational::from((1, 2));
        assert_eq!(
            support(&rules, &roots, 0, (eps, &half)),
            Ok(BTreeSet::from([i(4), i(6)]))
        );
        let three = Rational::from(3);
        assert_eq!(
            support(&rules, &roots, 0, (eps, &three)),
            Ok(BTreeSet::from([i(4), i(5), i(6)]))
        );
    }

    #[test]
    fn modular_support_declines_functions_and_respects_retention() {
        let eps = symbol!("raw_support::raw_support_eps2");
        let rules = BTreeMap::from([(
            i(1),
            BTreeMap::from([(i(2), atom("raw_support_f(raw_support_eps2)"))]),
        )]);
        let one = Rational::from(1);
        assert_eq!(
            support(&rules, &[i(1)], 0, (eps, &one)),
            Err(Skip::Unsupported)
        );
        // A terminal with fewer lines than requested is never part of the
        // support, and neither is a rule all of whose children are such.
        let two = Integral(vec![1, 1]);
        let low = Integral(vec![1, 0]);
        let rules = BTreeMap::from([
            (
                Integral(vec![2, 1]),
                BTreeMap::from([(two.clone(), atom("1")), (low.clone(), atom("2"))]),
            ),
            (Integral(vec![1, 2]), BTreeMap::from([(low.clone(), atom("3"))])),
        ]);
        let roots = [Integral(vec![2, 1]), Integral(vec![1, 2])];
        let (retained, found) = frontier_support(
            &mut RuleIndex::new(&rules),
            &roots,
            2,
            (eps, &one),
            &mut Images::default(),
            &CancellationToken::default(),
        )
        .unwrap();
        assert_eq!((retained, found), (2, Ok(BTreeSet::from([two.clone()]))));
        assert_eq!(
            support(&rules, &roots, 1, (eps, &one)),
            Ok(BTreeSet::from([two, low]))
        );
    }

    #[test]
    fn a_cycle_is_an_incomplete_reduction() {
        let eps = symbol!("raw_support::raw_support_eps3");
        let rules = BTreeMap::from([
            (i(1), BTreeMap::from([(i(2), atom("1"))])),
            (i(2), BTreeMap::from([(i(1), atom("1"))])),
        ]);
        let one = Rational::from(1);
        assert!(matches!(
            frontier_support(
                &mut RuleIndex::new(&rules),
                &[i(1)],
                0,
                (eps, &one),
                &mut Images::default(),
                &CancellationToken::default(),
            ),
            Err(crate::Error::IncompleteReduction(_))
        ));
    }

    /// The indexed pass, its index updated and its images kept across passes
    /// over a graph that grows and has rules replaced, decides what the
    /// original pass over `native::dependency_plan` decided: the same
    /// retained count and the same support, singular primes skipped and
    /// unsupported coefficients declined alike.
    #[test]
    fn indexed_passes_with_kept_images_decide_as_the_original_pass() {
        let eps = symbol!("raw_support::raw_support_epsr");
        let pool = [
            "1",
            "-2",
            "3/7",
            "raw_support_x",
            "raw_support_y - 2",
            "raw_support_x - raw_support_x",
            "raw_support_epsr - 1/2",
            "1/(raw_support_x - raw_support_epsr)",
            "(raw_support_y + raw_support_epsr)^-2",
            "raw_support_x*raw_support_y/(raw_support_epsr + 3)",
            "1/2147483647",
            "raw_support_x^3 - 5/1000000009",
        ]
        .map(atom);
        let unsupported = atom("raw_support_g(raw_support_x)");
        let mut state = 0x9e37_79b9_7f4a_7c15u64;
        let mut next = move |bound: usize| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state % bound as u64) as usize
        };
        let fibers = [
            Rational::from((1, 2)),
            Rational::from(3),
            Rational::from(-3),
            Rational::from((5, 1_000_000_007)),
        ];
        let context = crate::RunContext::default();
        let cancellation = CancellationToken::default();
        let mut compared = (0, 0, 0);
        for round in 0..24 {
            // A random order of distinct integrals; rules only point later.
            let mut nodes = BTreeSet::new();
            while nodes.len() < 36 {
                nodes.insert(Integral((0..3).map(|_| next(4) as i16 - 1).collect()));
            }
            let mut nodes = nodes.into_iter().collect::<Vec<_>>();
            for k in (1..nodes.len()).rev() {
                nodes.swap(k, next(k + 1));
            }
            let mut rules = BTreeMap::<Integral, LinearCombination>::new();
            let mut index = RuleIndex::new(&rules);
            // Adds rules to a share of the terminals and replaces a share of
            // the rules, in the map and in the index alike.
            let grow = |rules: &mut BTreeMap<Integral, LinearCombination>,
                            index: &mut RuleIndex,
                            next: &mut dyn FnMut(usize) -> usize,
                            share: usize,
                            replaced: usize| {
                for (k, node) in nodes.iter().enumerate() {
                    let share = if rules.contains_key(node) { replaced } else { share };
                    if k + 1 >= nodes.len() || next(100) >= share {
                        continue;
                    }
                    let mut terms = BTreeMap::new();
                    for _ in 0..1 + next(4) {
                        let child = nodes[k + 1 + next(nodes.len() - k - 1)].clone();
                        let coefficient = if round % 6 == 5 && next(40) == 0 {
                            unsupported.clone()
                        } else {
                            pool[next(pool.len())].clone()
                        };
                        terms.insert(child, coefficient);
                    }
                    index.insert(node, &terms);
                    rules.insert(node.clone(), terms);
                }
            };
            grow(&mut rules, &mut index, &mut next, 45, 0);
            let roots = (0..3).map(|_| nodes[next(8)].clone()).collect::<Vec<_>>();
            let mut kept = fibers.clone().map(|_| Images::default());
            for _pass in 0..4 {
                for (fiber, images) in fibers.iter().zip(kept.iter_mut()) {
                    for minimum_lines in 0..=3 {
                        let found = frontier_support(
                            &mut index,
                            &roots,
                            minimum_lines,
                            (eps, fiber),
                            images,
                            &cancellation,
                        )
                        .unwrap();
                        let (order, retained) =
                            super::super::dependency_plan(&rules, &roots, minimum_lines, &context)
                                .unwrap();
                        let expected = reference_support(
                            &rules,
                            &order,
                            &retained,
                            &roots,
                            (eps, fiber),
                            &cancellation,
                        )
                        .unwrap();
                        assert_eq!(found, (retained.len(), expected.clone()));
                        match expected {
                            Ok(_) => compared.0 += 1,
                            Err(Skip::Singular) => compared.1 += 1,
                            Err(Skip::Unsupported) => compared.2 += 1,
                        }
                    }
                }
                assert!(index.matches(&rules));
                // A later pass: some terminals have been searched, and some
                // rules replaced.
                grow(&mut rules, &mut index, &mut next, 30, 8);
            }
        }
        // Every outcome was exercised.
        assert!(compared.0 > 0 && compared.1 > 0 && compared.2 > 0, "{compared:?}");
    }

    /// The pass before [`Images`], [`Graph`] and [`RuleIndex`], verbatim: the
    /// reference the indexed pass must reproduce.
    fn reference_image(
        rules: &BTreeMap<Integral, LinearCombination>,
        order: &[Integral],
        ids: &HashMap<&Integral, usize>,
        roots: &[Integral],
        point: &mut Point,
        cancellation: &CancellationToken,
    ) -> Result<std::result::Result<Vec<bool>, Skip>> {
        let field = point.field.clone();
        let mut row = vec![field.zero(); ids.len()];
        for (index, root) in roots.iter().enumerate() {
            if let Some(&id) = ids.get(root) {
                let weight = draw(&field, point.prime, b"root", &(index as u64).to_le_bytes());
                row[id] = field.add(&row[id], &weight);
            }
        }
        // `order` lists children before parents: visit parents first, pushing
        // each nonzero row entry through its rule into the retained children.
        let mut visited = 0usize;
        for node in order.iter().rev() {
            let Some(&id) = ids.get(node) else {
                continue;
            };
            if field.is_zero(&row[id]) {
                continue;
            }
            let Some(terms) = rules.get(node) else {
                continue;
            };
            let weight = row[id];
            for (child, coefficient) in terms {
                visited += 1;
                if visited & 1023 == 0 {
                    cancellation.check()?;
                }
                let Some(&child) = ids.get(child) else {
                    continue;
                };
                let value = match point.eval(coefficient.as_view()) {
                    Ok(value) => value,
                    Err(skip) => return Ok(Err(skip)),
                };
                let product = field.mul(&weight, &value);
                row[child] = field.add(&row[child], &product);
            }
        }
        Ok(Ok(row.iter().map(|value| !field.is_zero(value)).collect()))
    }

    fn reference_support(
        rules: &BTreeMap<Integral, LinearCombination>,
        order: &[Integral],
        retained: &BTreeSet<Integral>,
        roots: &[Integral],
        pinned: (Symbol, &Rational),
        cancellation: &CancellationToken,
    ) -> Result<std::result::Result<BTreeSet<Integral>, Skip>> {
        let mut ids = HashMap::default();
        let mut nodes = Vec::new();
        for node in order {
            if retained.contains(node) && !ids.contains_key(node) {
                ids.insert(node, nodes.len());
                nodes.push(node);
            }
        }
        let mut nonzero = vec![false; nodes.len()];
        let mut images = 0;
        let mut skipped = Skip::Singular;
        for prime in PRIMES {
            cancellation.check()?;
            let mut point = match Point::new(prime, pinned) {
                Ok(point) => point,
                Err(skip) => {
                    skipped = skip;
                    continue;
                }
            };
            match reference_image(rules, order, &ids, roots, &mut point, cancellation)? {
                Ok(witnessed) => {
                    for (all, one) in nonzero.iter_mut().zip(witnessed) {
                        *all |= one;
                    }
                    images += 1;
                    if images == IMAGES {
                        break;
                    }
                }
                Err(Skip::Unsupported) => return Ok(Err(Skip::Unsupported)),
                Err(Skip::Singular) => skipped = Skip::Singular,
            }
        }
        if images < IMAGES {
            return Ok(Err(skipped));
        }
        Ok(Ok(nodes
            .into_iter()
            .zip(nonzero)
            .filter(|(node, nonzero)| *nonzero && !rules.contains_key(*node))
            .map(|(node, _)| node.clone())
            .collect()))
    }

    /// From an independent review: a coefficient nonzero exactly but
    /// divisible by both primes of the images vanishes in both, so the
    /// support pass drops the leaf behind it, which the exact pass would
    /// search. That leaf is never marked searched, so a replay through the
    /// graph such a build leaves reports it uncovered (the table then extends
    /// the graph with it as a direct target) and never returns it as a
    /// master; a target that does not reach it still replays.
    #[test]
    fn a_leaf_lost_to_both_images_is_reported_uncovered_by_replays() {
        use super::super::graph_replay::{ReplayBudget, ReplayMode, replay_graph};
        use super::super::raw_graph::RawGraph;
        use super::super::substitution::ExactSubstitution;
        use super::super::{EpsilonFiber, RawReplay};
        use crate::RunContext;
        use crate::reduction::Reduction;

        const UNLUCKY: &str = "2147483647*1000000007";
        let eps = atom("eps").get_symbol().unwrap();
        let value = Rational::from((1, 11));
        let fiber = EpsilonFiber {
            symbol: eps,
            value: value.clone(),
        };
        for coefficient in [
            UNLUCKY.to_owned(),
            format!("{UNLUCKY}*(eps+3)"),
            format!("x*{UNLUCKY}/(eps-5)"),
        ] {
            // 10 -> c [1] + [2], 11 -> x [2]; c is nonzero on the fiber.
            let rules: BTreeMap<Integral, LinearCombination> = [
                (i(10), vec![(i(1), atom(&coefficient)), (i(2), atom("1"))]),
                (i(11), vec![(i(2), atom("x"))]),
            ]
            .into_iter()
            .map(|(lhs, terms)| (lhs, terms.into_iter().collect()))
            .collect();
            // The false zero: the exact support is {1, 2}.
            assert_eq!(
                support(&rules, &[i(10), i(11)], 0, (eps, &value)),
                Ok(BTreeSet::from([i(2)])),
                "{coefficient}"
            );
            // What the raw build leaves: [2] searched without a rule (a
            // master), [1] never searched.
            let reduction = Reduction {
                rules,
                residuals: vec![i(2)],
                nonzero_conditions: Vec::new(),
            };
            let graph = RawGraph::new(reduction, BTreeSet::from([i(10), i(11), i(2)])).unwrap();
            for substitution in [
                ExactSubstitution::TerminalLimit(usize::MAX),
                ExactSubstitution::TerminalLimit(0),
                ExactSubstitution::Adaptive,
                ExactSubstitution::TerminalLimit(3),
            ] {
                for mode in [ReplayMode::Exact, ReplayMode::Modular { minimum_nodes: 0 }] {
                    let replay = |target: i16| {
                        replay_graph(
                            &graph,
                            &[i(target)],
                            &fiber,
                            substitution,
                            &RunContext::default(),
                            mode,
                            ReplayBudget::default(),
                        )
                        .unwrap()
                        .0
                    };
                    match replay(10) {
                        RawReplay::Uncovered(leaves) => {
                            assert_eq!(leaves, BTreeSet::from([i(1)]), "{coefficient} {mode:?}")
                        }
                        RawReplay::Reduced(..) => panic!(
                            "{coefficient} {mode:?}: an unsearched leaf was returned as a master"
                        ),
                    }
                    assert!(
                        matches!(replay(11), RawReplay::Reduced(..)),
                        "{coefficient} {mode:?}"
                    );
                }
            }
        }
    }
}
