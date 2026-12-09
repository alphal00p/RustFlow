//! Compact storage of a raw symbolic reduction graph.
//!
//! A raw graph keeps every rule of a symbolic-regulator search unflattened.
//! Stored as ordered maps it repeats an integral allocation for every rule
//! side and edge, and a coefficient expression for every edge. Here all
//! integrals are interned once in sorted order (an integral's identifier is
//! its rank, so lookups are binary searches and rule edges stay in integral
//! order), the rules are flat compressed rows, and every distinct coefficient
//! is stored once and referenced by index. Conversion back to a `Reduction`
//! is lossless.
use crate::reduction::{LinearCombination, Reduction};
use crate::{Error, Integral, Result};
use std::collections::{BTreeMap, BTreeSet};
use symbolica::prelude::*;

const RULE: u8 = 1;
const VISITED: u8 = 2;
const RESIDUAL: u8 = 4;

/// Interned integrals, compressed rule rows and distinct coefficients.
pub(crate) struct RawGraph {
    arity: usize,
    powers: Vec<i16>,
    flags: Vec<u8>,
    offsets: Vec<u32>,
    children: Vec<u32>,
    coefficients: Vec<u32>,
    atoms: Vec<Atom>,
    guards: Vec<Atom>,
    rules: usize,
    searched: usize,
}

fn index(n: usize, what: &str) -> Result<u32> {
    u32::try_from(n).map_err(|_| Error::Limit(format!("raw reduction graph {what} overflow")))
}

impl RawGraph {
    /// Intern a raw reduction and its searched integrals.
    pub(crate) fn new(reduction: Reduction, visited: BTreeSet<Integral>) -> Result<Self> {
        let Reduction {
            rules,
            residuals,
            nonzero_conditions,
        } = reduction;
        let mut integrals = BTreeSet::<&Integral>::new();
        for (lhs, terms) in &rules {
            integrals.insert(lhs);
            integrals.extend(terms.keys());
        }
        integrals.extend(&visited);
        integrals.extend(&residuals);
        let arity = integrals.first().map_or(0, |i| i.0.len());
        if integrals.iter().any(|i| i.0.len() != arity) {
            return Err(Error::Reduction(
                "raw reduction graph integrals have different arities".into(),
            ));
        }
        let count = index(integrals.len(), "integral")?;
        let mut powers = Vec::with_capacity(integrals.len() * arity);
        for integral in &integrals {
            powers.extend_from_slice(&integral.0);
        }
        drop(integrals);
        let mut graph = Self {
            arity,
            powers,
            flags: vec![0; count as usize],
            offsets: Vec::with_capacity(count as usize + 1),
            children: Vec::new(),
            coefficients: Vec::new(),
            atoms: Vec::new(),
            guards: nonzero_conditions,
            rules: rules.len(),
            searched: visited.len(),
        };
        for integral in &visited {
            let id = graph.id(integral).expect("interned visited integral");
            graph.flags[id as usize] |= VISITED;
        }
        for integral in &residuals {
            let id = graph.id(integral).expect("interned residual");
            graph.flags[id as usize] |= RESIDUAL;
        }
        drop(visited);
        drop(residuals);
        let terms = rules.values().map(BTreeMap::len).sum::<usize>();
        index(terms, "edge")?;
        graph.children.reserve_exact(terms);
        graph.coefficients.reserve_exact(terms);
        let mut distinct = ahash::HashMap::<Atom, u32>::default();
        let mut rules = rules.into_iter().peekable();
        graph.offsets.push(0);
        for id in 0..count {
            if let Some((lhs, _)) = rules.peek()
                && graph.powers_of(id) == &lhs.0[..]
            {
                let (_, terms) = rules.next().expect("peeked rule");
                graph.flags[id as usize] |= RULE;
                for (rhs, coefficient) in terms {
                    graph
                        .children
                        .push(graph.id(&rhs).expect("interned rule term"));
                    let next = graph.atoms.len() as u32;
                    let c = *distinct.entry(coefficient).or_insert(next);
                    if c == next {
                        // The map owns the key; keep a copy in table order.
                        graph.atoms.push(Atom::new());
                    }
                    graph.coefficients.push(c);
                }
            }
            graph.offsets.push(graph.children.len() as u32);
        }
        for (atom, c) in distinct {
            graph.atoms[c as usize] = atom;
        }
        graph.atoms.shrink_to_fit();
        Ok(graph)
    }

    /// The identifier of an interned integral.
    pub(crate) fn id(&self, integral: &Integral) -> Option<u32> {
        if integral.0.len() != self.arity {
            return None;
        }
        let (mut low, mut high) = (0usize, self.flags.len());
        while low < high {
            let middle = (low + high) / 2;
            match self.powers_of(middle as u32).cmp(&integral.0[..]) {
                std::cmp::Ordering::Less => low = middle + 1,
                std::cmp::Ordering::Greater => high = middle,
                std::cmp::Ordering::Equal => return Some(middle as u32),
            }
        }
        None
    }

    /// The number of interned integrals; identifiers are below it.
    pub(crate) fn len(&self) -> usize {
        self.flags.len()
    }

    pub(crate) fn powers_of(&self, id: u32) -> &[i16] {
        let start = id as usize * self.arity;
        &self.powers[start..start + self.arity]
    }

    pub(crate) fn integral(&self, id: u32) -> Integral {
        Integral(self.powers_of(id).to_vec())
    }

    pub(crate) fn has_rule(&self, id: u32) -> bool {
        self.flags[id as usize] & RULE != 0
    }

    pub(crate) fn visited(&self, id: u32) -> bool {
        self.flags[id as usize] & VISITED != 0
    }

    pub(crate) fn contains_rule(&self, integral: &Integral) -> bool {
        self.id(integral).is_some_and(|id| self.has_rule(id))
    }

    /// The rule of `id` as (child, coefficient) identifiers, in integral
    /// order; empty for a leaf or a rule to zero.
    pub(crate) fn rule(&self, id: u32) -> impl Iterator<Item = (u32, u32)> + '_ {
        let range = self.offsets[id as usize] as usize..self.offsets[id as usize + 1] as usize;
        self.children[range.clone()]
            .iter()
            .copied()
            .zip(self.coefficients[range].iter().copied())
    }

    pub(crate) fn coefficient(&self, c: u32) -> &Atom {
        &self.atoms[c as usize]
    }

    pub(crate) fn guards(&self) -> &[Atom] {
        &self.guards
    }

    pub(crate) fn rules(&self) -> usize {
        self.rules
    }

    pub(crate) fn terms(&self) -> usize {
        self.children.len()
    }

    pub(crate) fn searched(&self) -> usize {
        self.searched
    }

    pub(crate) fn distinct_coefficients(&self) -> usize {
        self.atoms.len()
    }

    /// The rules of `ids` that have one, cloned into ordered maps.
    pub(crate) fn rules_of(&self, ids: impl IntoIterator<Item = u32>) -> Reduction {
        let mut rules = BTreeMap::new();
        for id in ids {
            if self.has_rule(id) {
                rules.insert(
                    self.integral(id),
                    self.rule(id)
                        .map(|(child, c)| (self.integral(child), self.coefficient(c).clone()))
                        .collect::<LinearCombination>(),
                );
            }
        }
        Reduction {
            rules,
            ..Default::default()
        }
    }

    /// The original raw reduction and searched integrals, e.g. to restart a
    /// search from this graph.
    pub(crate) fn to_parts(&self) -> (Reduction, BTreeSet<Integral>) {
        let ids = 0..self.flags.len() as u32;
        let mut reduction = self.rules_of(ids.clone());
        reduction.residuals = ids
            .clone()
            .filter(|id| self.flags[*id as usize] & RESIDUAL != 0)
            .map(|id| self.integral(id))
            .collect();
        reduction.nonzero_conditions = self.guards.clone();
        let visited = ids
            .filter(|id| self.visited(*id))
            .map(|id| self.integral(id))
            .collect();
        (reduction, visited)
    }

    /// Heap and inline bytes held by the graph.
    pub(crate) fn footprint(&self) -> usize {
        let atom = |a: &Atom| std::mem::size_of::<Atom>() + a.as_view().get_data().len();
        std::mem::size_of::<Self>()
            + self.powers.capacity() * std::mem::size_of::<i16>()
            + self.flags.capacity()
            + (self.offsets.capacity() + self.children.capacity() + self.coefficients.capacity())
                * std::mem::size_of::<u32>()
            + self.atoms.iter().map(atom).sum::<usize>()
            + self.guards.iter().map(atom).sum::<usize>()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn i(p: &[i16]) -> Integral {
        Integral(p.to_vec())
    }

    #[test]
    fn interns_rules_losslessly_with_shared_coefficients() {
        let a = parse!("raw_graph_tests::x/(raw_graph_tests::x-1)");
        let b = parse!("-3/2*raw_graph_tests::eps");
        let reduction = Reduction {
            rules: BTreeMap::from([
                (
                    i(&[1, 1, 0]),
                    LinearCombination::from([
                        (i(&[1, 0, 0]), a.clone()),
                        (i(&[0, 1, 0]), b.clone()),
                    ]),
                ),
                (
                    i(&[1, 0, 0]),
                    LinearCombination::from([(i(&[0, 1, 0]), a.clone())]),
                ),
                // A rule to zero is a rule, not a leaf.
                (i(&[2, 1, 0]), LinearCombination::new()),
            ]),
            residuals: vec![i(&[0, 1, 0])],
            nonzero_conditions: vec![parse!("raw_graph_tests::x-1")],
        };
        let visited = BTreeSet::from([i(&[1, 1, 0]), i(&[1, 0, 0]), i(&[0, 1, 0]), i(&[0, 0, 1])]);
        let graph = RawGraph::new(reduction.clone(), visited.clone()).unwrap();
        assert_eq!(graph.rules(), 3);
        assert_eq!(graph.terms(), 3);
        assert_eq!(graph.distinct_coefficients(), 2);
        assert_eq!(graph.searched(), 4);
        let (back, searched) = graph.to_parts();
        assert_eq!(back.rules, reduction.rules);
        assert_eq!(back.residuals, reduction.residuals);
        assert_eq!(back.nonzero_conditions, reduction.nonzero_conditions);
        assert_eq!(searched, visited);
        let zero = graph.id(&i(&[2, 1, 0])).unwrap();
        assert!(graph.has_rule(zero) && graph.rule(zero).next().is_none());
        let leaf = graph.id(&i(&[0, 0, 1])).unwrap();
        assert!(!graph.has_rule(leaf) && graph.visited(leaf));
        assert!(graph.id(&i(&[3, 0, 0])).is_none());
        assert!(graph.id(&i(&[1, 0])).is_none());
        // Ids are integral ranks, so rule edges keep integral order.
        let top = graph.id(&i(&[1, 1, 0])).unwrap();
        let children = graph
            .rule(top)
            .map(|(c, _)| graph.integral(c))
            .collect::<Vec<_>>();
        assert_eq!(children, vec![i(&[0, 1, 0]), i(&[1, 0, 0])]);
        // The footprint counts every array and each distinct atom once.
        let atoms = [&a, &b]
            .iter()
            .map(|a| std::mem::size_of::<Atom>() + a.as_view().get_data().len())
            .sum::<usize>();
        assert!(graph.footprint() >= atoms + 5 * 3 * 2 + 3 * 4 * 2);
        assert!(graph.footprint() < atoms + 1024);
    }
}
