//! A raw build's rules indexed by integer ids: the only place a raw build
//! holds them.
//!
//! Between two searches a raw build walks its whole dependency graph twice:
//! [`super::structural_frontier`] validates it and collects its leaves, and
//! the finite-field frontier support ([`super::raw_support`]) evaluates it.
//! Over a rule map, every walk looked up each integral by value and every
//! support pass hashed each visited coefficient again, although a pass adds a
//! few hundred rules to a graph of up to 190,000 (D186's `part0`: 32 passes
//! of 0.5 to 0.9 s each for the support and up to 0.4 s for the structural
//! walk, on its owner alone).
//!
//! The index numbers each integral and each distinct coefficient when a rule
//! first mentions it, and stores each rule's children with their coefficient
//! ids in the rule's own order. [`super::FrontierCache::insert_rules`], the
//! only way a build's search loop changes its rules, records every rule it
//! adds or replaces here, and a raw build keeps no other copy of its rules:
//! ordered maps repeat an integral allocation for every rule side and edge
//! and a coefficient expression for every edge (D186's `part0`: 191,000
//! rules with 1,004,000 terms over 125,500 distinct coefficients). The build
//! starts an extension from an index of the earlier graph
//! ([`RuleIndex::from_graph`]) and assembles its graph from the index
//! ([`RawGraph::from_index`]), each numbering exactly as the ordered maps
//! would. A walk over the index pushes and pops the same integrals in the
//! same order as the walk over the map it replaces, so it returns the same
//! leaves, raises the same error first, and visits the same coefficients in
//! the same order. Ids follow the order of insertion, which the build fixes;
//! no hash or thread timing decides anything.
use super::raw_graph::RawGraph;
use crate::{CancellationToken, Error, Integral, Result, reduction::LinearCombination};
use std::collections::{BTreeMap, BTreeSet};
use symbolica::atom::Atom;

/// No id: the end of a hash chain, or an integral not yet seen by a walk.
const NONE: u32 = u32::MAX;

/// Values stored once and numbered in order of first insertion, found by
/// value through chains of equal 64-bit hashes.
struct Interned<T> {
    values: Vec<T>,
    heads: ahash::HashMap<u64, u32>,
    /// The previous id with the same hash, or [`NONE`].
    next: Vec<u32>,
}

impl<T> Default for Interned<T> {
    fn default() -> Self {
        Self {
            values: Vec::new(),
            heads: ahash::HashMap::default(),
            next: Vec::new(),
        }
    }
}

impl<T: std::hash::Hash + Eq + Clone> Interned<T> {
    fn find(&self, hash: u64, value: &T) -> Option<u32> {
        let mut id = *self.heads.get(&hash)?;
        while id != NONE {
            if self.values[id as usize] == *value {
                return Some(id);
            }
            id = self.next[id as usize];
        }
        None
    }

    /// The id of `value`, numbering it if it is new; and whether it is.
    fn intern(&mut self, hasher: &ahash::RandomState, value: &T) -> (u32, bool) {
        let hash = hasher.hash_one(value);
        if let Some(id) = self.find(hash, value) {
            return (id, false);
        }
        let id = u32::try_from(self.values.len())
            .ok()
            .filter(|&id| id != NONE)
            .expect("fewer than 2^32 - 1 interned values");
        self.next.push(self.heads.insert(hash, id).unwrap_or(NONE));
        self.values.push(value.clone());
        (id, true)
    }

    /// Like [`Self::intern`], moving `value` into the table when it is new.
    fn intern_owned(&mut self, hasher: &ahash::RandomState, value: T) -> (u32, bool) {
        let hash = hasher.hash_one(&value);
        if let Some(id) = self.find(hash, &value) {
            return (id, false);
        }
        let id = u32::try_from(self.values.len())
            .ok()
            .filter(|&id| id != NONE)
            .expect("fewer than 2^32 - 1 interned values");
        self.next.push(self.heads.insert(hash, id).unwrap_or(NONE));
        self.values.push(value);
        (id, true)
    }
}

/// See the module documentation.
pub(super) struct RuleIndex {
    hasher: ahash::RandomState,
    integrals: Interned<Integral>,
    /// Each integral's number of lines (positive indices).
    lines: Vec<u16>,
    /// Each integral's rule: its children and their coefficients' ids, in the
    /// rule's order; `None` for an integral without a rule.
    rules: Vec<Option<Box<[(u32, u32)]>>>,
    coefficients: Interned<Atom>,
    /// The number of integrals with a rule.
    rule_count: usize,
}

impl RuleIndex {
    pub(super) fn new(rules: &BTreeMap<Integral, LinearCombination>) -> Self {
        let mut index = Self {
            hasher: ahash::RandomState::new(),
            integrals: Interned::default(),
            lines: Vec::new(),
            rules: Vec::new(),
            coefficients: Interned::default(),
            rule_count: 0,
        };
        for (integral, terms) in rules {
            index.insert(integral, terms);
        }
        index
    }

    /// The index [`Self::new`] makes of `graph`'s rules
    /// ([`RawGraph::to_parts`]), numbered in the same order, without
    /// expanding the graph to ordered maps.
    pub(super) fn from_graph(graph: &RawGraph) -> Self {
        let mut index = Self::new(&BTreeMap::new());
        for id in 0..graph.len() as u32 {
            if !graph.has_rule(id) {
                continue;
            }
            // A graph's children are in integral order, as in an ordered map.
            let terms = graph
                .rule(id)
                .map(|(child, c)| (graph.integral(child), graph.coefficient(c)))
                .collect::<Vec<_>>();
            index.insert_terms(
                &graph.integral(id),
                terms.iter().map(|(child, c)| (child, *c)),
            );
        }
        index
    }

    /// The id of `integral`, numbering it (without a rule) if it is new.
    pub(super) fn node(&mut self, integral: &Integral) -> u32 {
        let (id, new) = self.integrals.intern(&self.hasher, integral);
        if new {
            let lines = integral.0.iter().filter(|&&n| n > 0).count();
            self.lines.push(u16::try_from(lines).expect("fewer than 2^16 lines"));
            self.rules.push(None);
        }
        id
    }

    /// Like [`Self::node`], moving `integral` into the table when it is new.
    pub(super) fn node_owned(&mut self, integral: Integral) -> u32 {
        let lines = integral.0.iter().filter(|&&n| n > 0).count();
        let (id, new) = self.integrals.intern_owned(&self.hasher, integral);
        if new {
            self.lines.push(u16::try_from(lines).expect("fewer than 2^16 lines"));
            self.rules.push(None);
        }
        id
    }

    /// Record `integral`'s rule `terms`, replacing any earlier rule.
    pub(super) fn insert(&mut self, integral: &Integral, terms: &LinearCombination) {
        self.insert_terms(integral, terms.iter());
    }

    /// Record `integral`'s rule `terms` (given in ascending integral order),
    /// moving newly interned integrals and coefficients without cloning.
    pub(super) fn insert_owned(&mut self, integral: Integral, terms: Vec<(Integral, Atom)>) {
        let id = self.node_owned(integral);
        let mut children = Vec::with_capacity(terms.len());
        for (child, coefficient) in terms {
            let child = self.node_owned(child);
            let (coefficient, _) = self.coefficients.intern_owned(&self.hasher, coefficient);
            children.push((child, coefficient));
        }
        let slot = &mut self.rules[id as usize];
        self.rule_count += usize::from(slot.is_none());
        *slot = Some(children.into_boxed_slice());
    }

    /// [`Self::insert`] of terms given in the rule's order.
    fn insert_terms<'a>(
        &mut self,
        integral: &Integral,
        terms: impl ExactSizeIterator<Item = (&'a Integral, &'a Atom)>,
    ) {
        let id = self.node(integral);
        let mut children = Vec::with_capacity(terms.len());
        for (child, coefficient) in terms {
            let child = self.node(child);
            let (coefficient, _) = self.coefficients.intern(&self.hasher, coefficient);
            children.push((child, coefficient));
        }
        let slot = &mut self.rules[id as usize];
        self.rule_count += usize::from(slot.is_none());
        *slot = Some(children.into_boxed_slice());
    }

    /// The id of `integral`, if the index has numbered it.
    pub(super) fn find(&self, integral: &Integral) -> Option<u32> {
        self.integrals
            .find(self.hasher.hash_one(integral), integral)
    }

    /// Whether `integral` has a rule.
    pub(super) fn has_rule(&self, integral: &Integral) -> bool {
        self.find(integral)
            .is_some_and(|id| self.rules[id as usize].is_some())
    }

    /// Whether `integral`'s rule is exactly `terms`, in order; `None` for an
    /// integral without a rule.
    pub(super) fn rule_equals(
        &self,
        integral: &Integral,
        terms: &LinearCombination,
    ) -> Option<bool> {
        let children = self.rule(self.find(integral)?)?;
        Some(
            children.len() == terms.len()
                && children
                    .iter()
                    .zip(terms)
                    .all(|(&(child, coefficient), (c, a))| {
                        self.integral(child) == c && self.coefficient(coefficient) == a
                    }),
        )
    }

    /// Like [`Self::rule_equals`], over an ordered slice of `(child, coefficient)`.
    pub(super) fn rule_equals_slice(
        &self,
        integral: &Integral,
        terms: &[(Integral, Atom)],
    ) -> Option<bool> {
        let children = self.rule(self.find(integral)?)?;
        Some(
            children.len() == terms.len()
                && children
                    .iter()
                    .zip(terms)
                    .all(|(&(child, coefficient), (c, a))| {
                        self.integral(child) == c && self.coefficient(coefficient) == a
                    }),
        )
    }

    /// The number of integrals with a rule.
    pub(super) fn rule_count(&self) -> usize {
        self.rule_count
    }

    /// The rules as ordered maps, as a build that keeps them so holds them.
    pub(super) fn to_rules(&self) -> BTreeMap<Integral, LinearCombination> {
        (0..self.len() as u32)
            .filter_map(|id| {
                let children = self.rule(id)?;
                let terms = children
                    .iter()
                    .map(|&(child, c)| (self.integral(child).clone(), self.coefficient(c).clone()))
                    .collect();
                Some((self.integral(id).clone(), terms))
            })
            .collect()
    }

    /// Move the distinct coefficients out, in id order. The index has no
    /// coefficients afterwards; [`Self::coefficient`] must not be called.
    pub(super) fn take_coefficients(&mut self) -> Vec<Atom> {
        std::mem::take(&mut self.coefficients.values)
    }

    pub(super) fn len(&self) -> usize {
        self.integrals.values.len()
    }

    pub(super) fn integral(&self, id: u32) -> &Integral {
        &self.integrals.values[id as usize]
    }

    pub(super) fn lines(&self, id: u32) -> usize {
        self.lines[id as usize].into()
    }

    /// `id`'s rule as (child, coefficient) ids in the rule's order.
    pub(super) fn rule(&self, id: u32) -> Option<&[(u32, u32)]> {
        self.rules[id as usize].as_deref()
    }

    pub(super) fn coefficient(&self, id: u32) -> &Atom {
        &self.coefficients.values[id as usize]
    }

    pub(super) fn coefficient_count(&self) -> usize {
        self.coefficients.values.len()
    }

    /// [`super::structural_frontier`] over the index: the integrals without
    /// a rule reachable from `targets`, after checking that the reachable
    /// graph has no cycle and that no rule raises its sector. The walk pushes
    /// and pops integrals exactly as that function does, so an invalid graph
    /// fails with the same error first.
    pub(super) fn structural_frontier(
        &mut self,
        targets: &[Vec<i16>],
        cancellation: &CancellationToken,
    ) -> Result<BTreeSet<Integral>> {
        let roots = targets
            .iter()
            .map(|target| self.node(&Integral(target.clone())))
            .collect::<Vec<_>>();
        // 0: not reached, 1: on the search path, 2: finished.
        let mut state = vec![0u8; self.len()];
        let mut leaves = BTreeSet::new();
        let mut stack = roots.into_iter().map(|root| (root, false)).collect::<Vec<_>>();
        while let Some((node, finished)) = stack.pop() {
            cancellation.check()?;
            let slot = &mut state[node as usize];
            if finished {
                *slot = 2;
                continue;
            }
            match *slot {
                2 => continue,
                1 => {
                    return Err(Error::IncompleteReduction("cyclic native reduction".into()));
                }
                _ => {}
            }
            *slot = 1;
            stack.push((node, true));
            if let Some(children) = self.rule(node) {
                let parent_lines = self.lines(node);
                for &(child, _) in children {
                    if self.lines(child) > parent_lines {
                        return Err(Error::Reduction(
                            "native rewrite increases its sector; descending-sector search is invalid"
                                .into(),
                        ));
                    }
                    stack.push((child, false));
                }
            } else {
                leaves.insert(self.integral(node).clone());
            }
        }
        Ok(leaves)
    }

    /// Whether two indexes number the same integrals and coefficients and
    /// hold the same rules under the same ids.
    #[cfg(test)]
    pub(super) fn same(&self, other: &Self) -> bool {
        self.integrals.values == other.integrals.values
            && self.lines == other.lines
            && self.rules == other.rules
            && self.coefficients.values == other.coefficients.values
            && self.rule_count == other.rule_count
    }

    /// Whether the index holds exactly `rules`: every rule with its children
    /// and coefficients in order, and no other rule.
    #[cfg(test)]
    pub(super) fn matches(&self, rules: &BTreeMap<Integral, LinearCombination>) -> bool {
        let with_rules = self.rules.iter().filter(|rule| rule.is_some()).count();
        with_rules == rules.len()
            && self.rule_count == with_rules
            && rules.iter().all(|(integral, terms)| {
                let hash = self.hasher.hash_one(integral);
                let Some(id) = self.integrals.find(hash, integral) else {
                    return false;
                };
                self.rule(id).is_some_and(|children| {
                    children.len() == terms.len()
                        && children.iter().zip(terms).all(|(&(child, coefficient), (c, a))| {
                            self.integral(child) == c && self.coefficient(coefficient) == a
                        })
                })
            })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn atom(text: &str) -> Atom {
        Atom::parse(text, "rule_index", Default::default()).unwrap()
    }

    /// The indexed structural walk returns what the walk over the rule map
    /// returns, leaves or the first error, on random graphs that grow and
    /// whose rules are replaced between walks, with cycles and rules that
    /// raise their sector among them.
    #[test]
    fn indexed_structural_frontier_matches_the_rule_map() {
        let mut state = 0x2545_f491_4f6c_dd1du64;
        let mut next = move |bound: usize| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state % bound as u64) as usize
        };
        let pool = ["1", "-3", "rule_index_x", "1/(rule_index_x - 2)"].map(atom);
        let context = crate::RunContext::default();
        let mut outcomes = (0, 0, 0);
        for round in 0..200 {
            let mut nodes = BTreeSet::new();
            while nodes.len() < 30 {
                nodes.insert(Integral((0..4).map(|_| next(3) as i16 - 1).collect()));
            }
            // Mostly descending in lines, so that most graphs are valid.
            let mut nodes = nodes.into_iter().collect::<Vec<_>>();
            nodes.sort_by_key(|n| std::cmp::Reverse(n.0.iter().filter(|&&v| v > 0).count()));
            let mut reduction = crate::reduction::Reduction::default();
            let mut index = RuleIndex::new(&reduction.rules);
            let targets = (0..3)
                .map(|_| nodes[next(6)].0.clone())
                .collect::<Vec<_>>();
            for _pass in 0..5 {
                for _ in 0..8 {
                    let k = next(nodes.len() - 1);
                    let mut terms = BTreeMap::new();
                    for _ in 0..1 + next(3) {
                        // Usually a later integral; rarely any, which may
                        // close a cycle or raise the sector.
                        let child = if next(round % 5 + 12) == 0 {
                            next(nodes.len())
                        } else {
                            k + 1 + next(nodes.len() - k - 1)
                        };
                        terms.insert(nodes[child].clone(), pool[next(pool.len())].clone());
                    }
                    // Sometimes an empty rule, as zero pruning inserts.
                    if next(10) == 0 {
                        terms.clear();
                    }
                    index.insert(&nodes[k], &terms);
                    reduction.rules.insert(nodes[k].clone(), terms);
                }
                assert!(index.matches(&reduction.rules));
                let expected = super::super::structural_frontier(&reduction, &targets, &context);
                let found = index.structural_frontier(&targets, &context.cancellation);
                match (&expected, &found) {
                    (Ok(a), Ok(b)) => {
                        assert_eq!(a, b);
                        outcomes.0 += 1;
                    }
                    (Err(Error::IncompleteReduction(a)), Err(Error::IncompleteReduction(b))) => {
                        assert_eq!(a, b);
                        outcomes.1 += 1;
                    }
                    (Err(Error::Reduction(a)), Err(Error::Reduction(b))) => {
                        assert_eq!(a, b);
                        outcomes.2 += 1;
                    }
                    _ => panic!("round {round}: {expected:?} against {found:?}"),
                }
            }
        }
        // Valid graphs, cycles and sector raises were all compared.
        assert!(outcomes.0 > 0 && outcomes.1 > 0 && outcomes.2 > 0, "{outcomes:?}");
    }

    #[test]
    fn interned_values_keep_their_first_ids() {
        let mut index = RuleIndex::new(&BTreeMap::new());
        let a = Integral(vec![1, 1]);
        let b = Integral(vec![1, 0]);
        let x = atom("rule_index_y");
        index.insert(&a, &BTreeMap::from([(b.clone(), x.clone())]));
        index.insert(&b, &BTreeMap::from([(a.clone(), x.clone())]));
        assert_eq!((index.node(&a), index.node(&b)), (0, 1));
        assert_eq!(index.coefficient_count(), 1);
        assert_eq!(index.rule(1), Some(&[(0, 0)][..]));
        // A replaced rule keeps its integral's id.
        index.insert(&a, &BTreeMap::new());
        assert_eq!(index.rule(0), Some(&[][..]));
        assert_eq!((index.len(), index.lines(0), index.lines(1)), (2, 2, 1));
    }

    /// The index of a compact graph numbers integrals and coefficients as the
    /// index of the graph's rules expanded to ordered maps does, so an
    /// extension starts from the same ids either way.
    #[test]
    fn an_index_of_a_graph_equals_the_index_of_its_maps() {
        let mut state = 0x5851_f42d_4c95_7f2du64;
        let mut next = move |bound: usize| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state % bound as u64) as usize
        };
        let pool = ["1", "-3", "rule_index_x", "1/(rule_index_x - 2)", "rule_index_x^2"].map(atom);
        for _ in 0..200 {
            let nodes = (0..20)
                .map(|_| Integral((0..3).map(|_| next(4) as i16 - 1).collect()))
                .collect::<Vec<_>>();
            let mut rules = BTreeMap::<Integral, LinearCombination>::new();
            for _ in 0..30 {
                let mut terms = BTreeMap::new();
                for _ in 0..next(4) {
                    terms.insert(nodes[next(nodes.len())].clone(), pool[next(pool.len())].clone());
                }
                rules.insert(nodes[next(nodes.len())].clone(), terms);
            }
            let visited = nodes.iter().filter(|_| next(2) == 0).cloned().collect();
            let graph = RawGraph::new(
                crate::reduction::Reduction {
                    rules,
                    ..Default::default()
                },
                visited,
            )
            .unwrap();
            let from_maps = RuleIndex::new(&graph.to_parts().0.rules);
            let from_graph = RuleIndex::from_graph(&graph);
            assert!(from_graph.same(&from_maps));
            assert_eq!(from_graph.rule_count(), graph.rules());
        }
    }
}
