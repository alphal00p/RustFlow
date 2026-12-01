use super::Terms;
use crate::reduction::LinearCombination;
use crate::{CancellationToken, Integral, Result};
use std::collections::{BTreeMap, BTreeSet, hash_map::Entry};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum ExactSubstitution {
    TerminalLimit(usize),
    Adaptive,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Direction {
    Backward,
    Forward(ForwardReason),
}

impl Direction {
    pub fn is_backward(self) -> bool {
        matches!(self, Self::Backward)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum ForwardReason {
    TerminalLimit,
    NodeLimit,
    EdgeLimit,
    WordLimit,
    BitsetLimit,
    LiveEntries(WorkEstimate),
    AbsoluteProducts(WorkEstimate),
    RelativeProducts(WorkEstimate),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct WorkEstimate {
    pub peak_live_entries: usize,
    pub backward_products: usize,
    pub forward_products_bound: usize,
}

// Entry counts are structural upper bounds, since exact coefficients can
// cancel. The sizes of individual coefficient objects depend on arithmetic.
const MAX_LIVE_ENTRIES: usize = 65_536;
const MAX_PRODUCTS: usize = 4_000_000;

// Bound planner work and scratch space per concurrent native reduction. The
// index holds at most one small record per node; only live rows own bitsets.
const MAX_NODES: usize = 65_536;
const MAX_EDGES: usize = 1_000_000;
const MAX_WORD_OPERATIONS: usize = 16_000_000;
const MAX_LIVE_WORDS: usize = 1_048_576;

pub(super) struct AdaptivePlan<'a> {
    pub rules: &'a BTreeMap<Integral, LinearCombination>,
    pub roots: &'a [Integral],
    pub order: &'a [Integral],
    pub retained: &'a BTreeSet<Integral>,
    pub terminals: usize,
    pub weighted: Option<&'a BTreeMap<Integral, Terms>>,
    pub cancellation: &'a CancellationToken,
}

#[derive(Default)]
struct Row {
    remaining_uses: usize,
    width: usize,
    terminals: Box<[u64]>,
}

impl AdaptivePlan<'_> {
    pub fn direction(&self) -> Result<Direction> {
        self.cancellation.check()?;
        let output_count = self.weighted.map_or(0, BTreeMap::len);
        // Tiny plans fit even if every row and weighted output reaches every
        // terminal and all rows stay live. Skip allocating the planner index.
        if self.order.len().saturating_add(output_count) <= 64 && self.roots.len() <= 64 {
            return Ok(Direction::Backward);
        }
        if self.order.len() > MAX_NODES || self.roots.len() > MAX_NODES || output_count > MAX_NODES
        {
            return Ok(Direction::Forward(ForwardReason::NodeLimit));
        }
        if self.terminals == 0 {
            return Ok(Direction::Backward);
        }

        let words = self.terminals.div_ceil(u64::BITS as usize);
        let weighted_edges = self.weighted.map_or(0, |outputs| {
            outputs
                .values()
                .fold(0usize, |total, seeds| total.saturating_add(seeds.len()))
        });
        let mut edges = weighted_edges;
        let rows_to_scan = 2 * self.retained.len().saturating_add(output_count);
        let Some(word_edge_limit) = (MAX_WORD_OPERATIONS / words).checked_sub(rows_to_scan) else {
            return Ok(Direction::Forward(ForwardReason::WordLimit));
        };
        let edge_limit = |edges| {
            if edges > MAX_EDGES {
                Some(ForwardReason::EdgeLimit)
            } else if edges > word_edge_limit {
                Some(ForwardReason::WordLimit)
            } else {
                None
            }
        };
        if let Some(reason) = edge_limit(edges) {
            return Ok(Direction::Forward(reason));
        }

        // The ordinary traversal uses exactly these edge counts. An extra use
        // keeps a requested row available when it is also another row's child.
        let mut rows = ahash::HashMap::<&Integral, Row>::default();
        let mut retained_edges = 0usize;
        for (index, root) in self.roots.iter().enumerate() {
            self.check_edge(index)?;
            if self.retained.contains(root) {
                rows.entry(root).or_default().remaining_uses += 1;
            }
        }
        for node in self.order.iter().filter(|n| self.retained.contains(*n)) {
            self.cancellation.check()?;
            if let Some(terms) = self.rules.get(node) {
                edges = edges.saturating_add(terms.len());
                if let Some(reason) = edge_limit(edges) {
                    return Ok(Direction::Forward(reason));
                }
                for (index, child) in terms.keys().enumerate() {
                    self.check_edge(index)?;
                    if self.retained.contains(child) {
                        rows.entry(child).or_default().remaining_uses += 1;
                        retained_edges += 1;
                    }
                }
            }
        }

        // A forward traversal visits at most one copy of each retained edge
        // per output. Avoid backward expansion when it would multiply far
        // more coefficients by replicating broad rows along shared paths.
        let requested_outputs = self.weighted.map_or(self.roots.len(), BTreeMap::len);
        let forward_products_bound = retained_edges.saturating_mul(requested_outputs);

        let max_live_rows = MAX_LIVE_WORDS / words;
        let mut live_rows = 0usize;
        let mut live_entries = 0usize;
        let mut estimate = WorkEstimate {
            peak_live_entries: 0,
            backward_products: 0,
            forward_products_bound,
        };
        let mut terminal = 0usize;
        for node in self.order.iter().filter(|n| self.retained.contains(*n)) {
            self.cancellation.check()?;
            if live_rows >= max_live_rows {
                return Ok(Direction::Forward(ForwardReason::BitsetLimit));
            }
            let live_before_row = live_entries;
            let mut reach = vec![0; words].into_boxed_slice();
            let mut products = 0usize;
            let mut children = 0usize;
            if let Some(terms) = self.rules.get(node) {
                for (index, child) in terms.keys().enumerate() {
                    self.check_edge(index)?;
                    if let Entry::Occupied(mut entry) = rows.entry(child) {
                        let row = entry.get_mut();
                        union(&mut reach, &row.terminals);
                        products = products.saturating_add(row.width);
                        children += 1;
                        row.remaining_uses -= 1;
                        if row.remaining_uses == 0 {
                            live_entries -= entry.remove().width;
                            live_rows -= 1;
                        }
                    }
                }
            } else {
                reach[terminal / u64::BITS as usize] = 1 << (terminal % u64::BITS as usize);
                terminal += 1;
            }
            let width = popcount(&reach);
            if let Some(reason) = estimate.account_row(live_before_row, width, products, children) {
                return Ok(Direction::Forward(reason));
            }
            let row = rows
                .get_mut(node)
                .expect("retained row has a parent or is a root");
            row.width = width;
            row.terminals = reach;
            live_entries += width;
            live_rows += 1;
        }

        // The weighted route keeps all seed expansions through result assembly.
        // Count each completed target separately and include its current sums.
        if let Some(outputs) = self.weighted {
            if live_rows >= max_live_rows {
                return Ok(Direction::Forward(ForwardReason::BitsetLimit));
            }
            let mut reach = vec![0; words];
            for seeds in outputs.values() {
                self.cancellation.check()?;
                reach.fill(0);
                let mut products = 0usize;
                for (index, seed) in seeds.keys().enumerate() {
                    self.check_edge(index)?;
                    if let Some(row) = rows.get(seed) {
                        union(&mut reach, &row.terminals);
                        products = products.saturating_add(row.width);
                    }
                }
                let width = popcount(&reach);
                if let Some(reason) =
                    estimate.account_row(live_entries, width, products, seeds.len())
                {
                    return Ok(Direction::Forward(reason));
                }
                live_entries += width;
            }
        }
        // Refine the forward bound only when it can change the result.
        // Each retained edge is reachable from at least one output.
        // Keep the earlier refusal reasons, including the live-entry
        // refusal used by the optional exact support proof.
        let minimum_forward_products = estimate.backward_products.div_ceil(2);
        if minimum_forward_products > retained_edges {
            let planning_work = edges.saturating_add(rows_to_scan).saturating_mul(words);
            if let Some(bound) = self.cheaper_forward_bound(
                edges,
                MAX_WORD_OPERATIONS - planning_work,
                minimum_forward_products,
            )? {
                estimate.forward_products_bound = bound;
                return Ok(Direction::Forward(ForwardReason::RelativeProducts(
                    estimate,
                )));
            }
        }
        Ok(Direction::Backward)
    }

    fn cheaper_forward_bound(
        &self,
        edges: usize,
        remaining_work: usize,
        minimum_products: usize,
    ) -> Result<Option<usize>> {
        let output_count = self.weighted.map_or(self.roots.len(), BTreeMap::len);
        let lanes = u64::BITS as usize;
        let batches = output_count.div_ceil(lanes);
        let scan = self.order.len().saturating_add(edges);
        let work = scan
            .saturating_mul(batches)
            .saturating_add(self.order.len());
        if work > remaining_work {
            // The original bound and decision still apply.
            return Ok(None);
        }

        // A bit represents an output row. All starts of a weighted row use
        // the same bit, including starts that are also reached from above.
        // Reuse one word per node for each batch to bound scratch space.
        let mut indices = ahash::HashMap::default();
        for (index, node) in self.order.iter().enumerate() {
            self.check_edge(index)?;
            if self.retained.contains(node) {
                indices.insert(node, index);
            }
        }
        let mut reach = vec![0u64; self.order.len()];
        let mut weighted = self.weighted.into_iter().flat_map(BTreeMap::values);
        let mut roots = self.roots.chunks(lanes);
        let mut products = 0usize;
        for _ in 0..batches {
            self.cancellation.check()?;
            reach.fill(0);
            if self.weighted.is_some() {
                for (bit, seeds) in weighted.by_ref().take(lanes).enumerate() {
                    for (seed_index, seed) in seeds.keys().enumerate() {
                        self.check_edge(seed_index)?;
                        if let Some(&index) = indices.get(seed) {
                            reach[index] |= 1 << bit;
                        }
                    }
                }
            } else {
                for (bit, root) in roots.next().expect("one root batch").iter().enumerate() {
                    if let Some(&index) = indices.get(root) {
                        reach[index] |= 1 << bit;
                    }
                }
            }
            for (index, node) in self.order.iter().enumerate().rev() {
                self.check_edge(index)?;
                let mask = reach[index];
                if mask == 0 {
                    continue;
                }
                if let Some(terms) = self.rules.get(node) {
                    let copies = mask.count_ones() as usize;
                    for (edge, child) in terms.keys().enumerate() {
                        self.check_edge(edge)?;
                        if let Some(&child_index) = indices.get(child) {
                            reach[child_index] |= mask;
                            products += copies;
                        }
                    }
                    if products >= minimum_products {
                        return Ok(None);
                    }
                }
            }
        }
        Ok(Some(products))
    }

    fn check_edge(&self, index: usize) -> Result<()> {
        if index & 255 == 255 {
            self.cancellation.check()?;
        }
        Ok(())
    }
}

fn union(reach: &mut [u64], child: &[u64]) {
    for (word, child_word) in reach.iter_mut().zip(child) {
        *word |= child_word;
    }
}

fn popcount(reach: &[u64]) -> usize {
    reach.iter().map(|word| word.count_ones() as usize).sum()
}

impl WorkEstimate {
    fn account_row(
        &mut self,
        live: usize,
        width: usize,
        products: usize,
        inputs: usize,
    ) -> Option<ForwardReason> {
        // Each coefficient sum keeps at most one partial value per binary bin.
        // Count both partial sums and converted output during row assembly.
        let bins = (usize::BITS - inputs.leading_zeros()) as usize;
        let sums = products.min(width.saturating_mul(bins));
        let entries = live.saturating_add(width).saturating_add(sums);
        self.peak_live_entries = self.peak_live_entries.max(entries);
        self.backward_products = self.backward_products.saturating_add(products);
        if entries > MAX_LIVE_ENTRIES {
            Some(ForwardReason::LiveEntries(*self))
        } else if self.backward_products > MAX_PRODUCTS {
            Some(ForwardReason::AbsoluteProducts(*self))
        } else if self.backward_products > self.forward_products_bound.saturating_mul(2) {
            Some(ForwardReason::RelativeProducts(*self))
        } else {
            None
        }
    }
}
