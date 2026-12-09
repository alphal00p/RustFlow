use super::Terms;
use crate::reduction::LinearCombination;
use crate::{CancellationToken, Integral, Result};
use std::collections::{BTreeMap, BTreeSet, hash_map::Entry};
use std::ops::{Deref, DerefMut};
use symbolica::prelude::AtomView;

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
pub(super) const MAX_WORD_OPERATIONS: usize = 16_000_000;
pub(super) const MAX_LIVE_WORDS: usize = 1_048_576;

// A forward edge visit that carries a non-constant seed weight multiplies a
// rational function with that weight's poles and degree, while backward
// substitution meets the weight only once per expanded terminal in its final
// assembly. Price such visits as this many ordinary products when refining
// the forward bound. Every measured D186/D187 weighted plan that took over
// 0.1 s forward was faster backward and returns to backward from a factor
// of 3; the weighted D187 20-root and sparse cancellation witnesses stay
// forward below 11.6 and 14.3. Six leaves a factor of two on either side.
pub(super) const HEAVY_WEIGHT_PRODUCTS: usize = 6;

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
    terminals: Bits,
}

/// A bitset counted toward the planner's live-word limit. Creating one
/// writes each of its words once.
#[derive(Default)]
struct Bits(Box<[u64]>);

impl Bits {
    fn new(words: usize) -> Self {
        touch(words);
        #[cfg(test)]
        meter::allocate(words);
        Self(vec![0; words].into_boxed_slice())
    }

    fn clear(&mut self) {
        touch(self.0.len());
        self.0.fill(0);
    }
}

impl Drop for Bits {
    fn drop(&mut self) {
        #[cfg(test)]
        meter::release(self.0.len());
    }
}

impl Deref for Bits {
    type Target = [u64];
    fn deref(&self) -> &[u64] {
        &self.0
    }
}

impl DerefMut for Bits {
    fn deref_mut(&mut self) -> &mut [u64] {
        &mut self.0
    }
}

/// Record planner word operations (reads, writes and index visits of bitset
/// words) for the test-only meter.
#[inline(always)]
fn touch(_words: usize) {
    #[cfg(test)]
    meter::touch(_words);
}

/// Test-only accounting of planner word operations and simultaneously live
/// bitset words, checked against the published limits.
#[cfg(test)]
pub(super) mod meter {
    use crate::CancellationToken;
    use std::cell::{Cell, RefCell};

    thread_local! {
        static WORDS: Cell<usize> = const { Cell::new(0) };
        static LIVE: Cell<usize> = const { Cell::new(0) };
        static PEAK: Cell<usize> = const { Cell::new(0) };
        static REFINEMENT: Cell<Option<(usize, usize)>> = const { Cell::new(None) };
        static CANCEL_AT: RefCell<Option<(usize, CancellationToken)>> = const { RefCell::new(None) };
        static CLASSIFIED: Cell<usize> = const { Cell::new(0) };
    }

    #[derive(Clone, Copy, Debug)]
    pub(crate) struct Reading {
        /// All word operations of the last planner call.
        pub words: usize,
        /// Peak simultaneously live bitset words.
        pub peak_live_words: usize,
        /// Word operations before the refinement and its allowance.
        pub refinement: Option<(usize, usize)>,
        /// Weight classifications completed by the pricing pre-pass.
        pub classified: usize,
    }

    pub(crate) fn reset() {
        WORDS.set(0);
        PEAK.set(LIVE.get());
        REFINEMENT.set(None);
        CANCEL_AT.set(None);
        CLASSIFIED.set(0);
    }

    /// Cancel `token` as soon as this many word operations have been counted.
    pub(crate) fn cancel_at(words: usize, token: CancellationToken) {
        CANCEL_AT.set(Some((words, token)));
    }

    pub(crate) fn read() -> Reading {
        Reading {
            words: WORDS.get(),
            peak_live_words: PEAK.get(),
            refinement: REFINEMENT.get(),
            classified: CLASSIFIED.get(),
        }
    }

    pub(super) fn classified() {
        CLASSIFIED.set(CLASSIFIED.get() + 1);
    }

    pub(super) fn touch(words: usize) {
        WORDS.set(WORDS.get() + words);
        CANCEL_AT.with(|hook| {
            let mut hook = hook.borrow_mut();
            if hook.as_ref().is_some_and(|(at, _)| WORDS.get() >= *at) {
                hook.take().expect("cancellation hook").1.cancel();
            }
        });
    }

    pub(super) fn allocate(words: usize) {
        LIVE.set(LIVE.get() + words);
        PEAK.set(PEAK.get().max(LIVE.get()));
    }

    pub(super) fn release(words: usize) {
        LIVE.set(LIVE.get() - words);
    }

    pub(super) fn enter_refinement(allowance: usize) {
        REFINEMENT.set(Some((WORDS.get(), allowance)));
    }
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
        let mut variable_edges = false;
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
                for (index, (child, coefficient)) in terms.iter().enumerate() {
                    self.check_edge(index)?;
                    if self.retained.contains(child) {
                        rows.entry(child).or_default().remaining_uses += 1;
                        retained_edges += 1;
                        variable_edges |= !matches!(coefficient.as_view(), AtomView::Num(_));
                    }
                }
            }
        }

        // A forward traversal visits at most one copy of each retained edge
        // per output. Avoid backward expansion when it would multiply far
        // more coefficients by replicating broad rows along shared paths.
        // An unweighted visit below a non-constant edge is priced as a
        // heavy one ([`Self::cheaper_forward_bound`]), so with such edges
        // the upper bound prices every visit so.
        let requested_outputs = self.weighted.map_or(self.roots.len(), BTreeMap::len);
        let visit_price = if self.weighted.is_none() && variable_edges {
            HEAVY_WEIGHT_PRODUCTS
        } else {
            1
        };
        let forward_products_bound = retained_edges
            .saturating_mul(requested_outputs)
            .saturating_mul(visit_price);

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
            let mut reach = Bits::new(words);
            let mut products = 0usize;
            let mut children = 0usize;
            let width = if let Some(terms) = self.rules.get(node) {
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
                popcount(&reach)
            } else {
                // A terminal row's single bit is its whole width.
                touch(1);
                reach[terminal / u64::BITS as usize] = 1 << (terminal % u64::BITS as usize);
                terminal += 1;
                1
            };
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
            // Creating the scratch row clears it for the first output.
            let mut reach = Bits::new(words);
            for (output, seeds) in outputs.values().enumerate() {
                self.cancellation.check()?;
                if output > 0 {
                    reach.clear();
                }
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
        // Release every terminal bitset before the refinement allocates its
        // masks, so the two phases never hold live words at the same time.
        drop(rows);
        // Refine the forward bound only when it can change the result.
        // Each retained edge is reachable from at least one output.
        // Keep the earlier refusal reasons, including the live-entry
        // refusal used by the optional exact support proof.
        let minimum_forward_products = estimate.backward_products.div_ceil(2);
        if minimum_forward_products > retained_edges {
            // The bitset pass above touches at most this many words: each
            // row and weighted output is created or cleared once and counted
            // once, and each retained child or seed is united once.
            let planning_work = edges.saturating_add(rows_to_scan).saturating_mul(words);
            if let Some(bound) = self.cheaper_forward_bound(
                edges,
                weighted_edges,
                MAX_WORD_OPERATIONS.saturating_sub(planning_work),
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

    /// Count, per output, the retained edges forward substitution visits,
    /// pricing visits that carry a non-constant start weight as
    /// `HEAVY_WEIGHT_PRODUCTS` products. An unweighted row starts from the
    /// constant one, but below a non-constant edge its values carry that
    /// coefficient's poles and degree, so those visits are priced alike.
    /// Returns the bound only if it is below `minimum_products`, within
    /// `remaining_work` word operations.
    fn cheaper_forward_bound(
        &self,
        edges: usize,
        weighted_edges: usize,
        remaining_work: usize,
        minimum_products: usize,
    ) -> Result<Option<usize>> {
        #[cfg(test)]
        meter::enter_refinement(remaining_work);
        let output_count = self.weighted.map_or(self.roots.len(), BTreeMap::len);
        let lanes = u64::BITS as usize;
        let batches = output_count.div_ceil(lanes);
        let retained_count = self.retained.len();
        // Retained nodes own two mask words each at most.
        if retained_count.saturating_mul(2) > MAX_LIVE_WORDS {
            return Ok(None);
        }
        // Unpriced reach: one index visit per ordered node, then per batch a
        // clear and a reverse read of each retained mask and at most one
        // visit of each raw edge of a retained node, plus one write per start.
        let raw_edges = edges.saturating_sub(weighted_edges);
        let starts = self.weighted.map_or(self.roots.len(), |_| weighted_edges);
        let unpriced_work = self
            .order
            .len()
            .saturating_add(retained_count)
            .saturating_add(
                batches.saturating_mul(retained_count.saturating_mul(2).saturating_add(raw_edges)),
            )
            .saturating_add(starts);
        if unpriced_work > remaining_work {
            // The original bound and decision still apply.
            return Ok(None);
        }

        // A bit represents an output row. All starts of a weighted row use
        // the same bit, including starts that are also reached from above.
        // Reuse one word per retained node for each batch.
        let mut indices = ahash::HashMap::default();
        let mut retained_order = Vec::with_capacity(retained_count);
        for (index, node) in self.order.iter().enumerate() {
            self.check_edge(index)?;
            touch(1);
            if self.retained.contains(node) {
                indices.insert(node, retained_order.len());
                retained_order.push((node, self.rules.get(node)));
            }
        }
        let retained_count = retained_order.len();

        // Pricing visits a second mask word only in batches with a retained
        // non-constant start. Plan its work first; if it does not fit next to
        // the unpriced reach, keep the unpriced decision instead.
        let mut allowance = remaining_work - unpriced_work;
        let mut charge = |work: usize| match allowance.checked_sub(work) {
            Some(left) => {
                allowance = left;
                true
            }
            None => false,
        };
        // Per batch: retained non-constant starts and the classification
        // work of all its retained starts.
        let mut heavy_batches = Vec::new();
        // One heavy flag per batch is written after classifying the batch and
        // read during propagation; reserve both. The per-batch counts are
        // local scalars, so classification writes no table word.
        if let Some(outputs) = self.weighted
            && charge(batches.saturating_mul(2))
        {
            let mut batch_is_heavy = Vec::with_capacity(batches);
            let mut affordable = true;
            let mut any_heavy = false;
            // Allocate the heavy masks; per heavy batch clear and read each
            // one, write at most one heavy word per raw edge and per heavy
            // start, and classify the batch's retained starts again.
            let mut heavy_work = retained_count;
            let mut rows = outputs.values();
            'plan: for _ in 0..batches {
                let mut batch_heavy = 0usize;
                let mut batch_classification = 0usize;
                for seeds in rows.by_ref().take(lanes) {
                    self.cancellation.check()?;
                    for (seed_index, (seed, weight)) in seeds.iter().enumerate() {
                        self.check_edge(seed_index)?;
                        if !charge(1) {
                            affordable = false;
                            break 'plan;
                        }
                        touch(1);
                        if indices.contains_key(seed) {
                            let work = weight.constant_check_work();
                            if !charge(work) {
                                affordable = false;
                                break 'plan;
                            }
                            touch(work);
                            #[cfg(test)]
                            meter::classified();
                            batch_classification = batch_classification.saturating_add(work);
                            if !weight.is_constant() {
                                batch_heavy += 1;
                            }
                        }
                    }
                }
                touch(1);
                let is_heavy = batch_heavy > 0;
                batch_is_heavy.push(is_heavy);
                if is_heavy {
                    any_heavy = true;
                    heavy_work = heavy_work
                        .saturating_add(retained_count.saturating_mul(2))
                        .saturating_add(raw_edges)
                        .saturating_add(batch_heavy)
                        .saturating_add(batch_classification);
                }
            }
            if affordable && any_heavy && charge(heavy_work) {
                heavy_batches = batch_is_heavy;
            }
        }
        // Unweighted rows: allocate the heavy masks; per batch clear and read
        // each one, and per raw edge classify its coefficient and write at
        // most one heavy word. Every measured unweighted D186/D187 replay
        // plan that went forward on the unpriced bound (by a factor of up to
        // 5.3) ran 1.2 to 35 times faster backward.
        let unweighted = self.weighted.is_none();
        if unweighted
            && charge(
                retained_count.saturating_add(
                    batches.saturating_mul(
                        retained_count
                            .saturating_mul(2)
                            .saturating_add(raw_edges.saturating_mul(2)),
                    ),
                ),
            )
        {
            heavy_batches = vec![true; batches];
        }
        let pricing = !heavy_batches.is_empty();

        let mut reach = Bits::new(retained_count);
        // A weighted output's bit is also set here at every node reached
        // from one of its starts with a non-constant weight; all values of
        // that output below such a node carry the weight.
        let mut heavy = if pricing {
            Bits::new(retained_count)
        } else {
            Bits::default()
        };
        let mut heavy_dirty = false;
        let mut weighted = self.weighted.into_iter().flat_map(BTreeMap::values);
        let mut roots = self.roots.chunks(lanes);
        let mut unpriced = 0usize;
        let mut priced = 0usize;
        for batch in 0..batches {
            self.cancellation.check()?;
            if batch > 0 {
                reach.clear();
            }
            let heavy_batch = if pricing {
                touch(1);
                heavy_batches[batch]
            } else {
                false
            };
            if heavy_batch && heavy_dirty {
                heavy.clear();
            }
            heavy_dirty |= heavy_batch;
            if self.weighted.is_some() {
                for (bit, seeds) in weighted.by_ref().take(lanes).enumerate() {
                    for (seed_index, (seed, weight)) in seeds.iter().enumerate() {
                        self.check_edge(seed_index)?;
                        touch(1);
                        if let Some(&index) = indices.get(seed) {
                            reach[index] |= 1 << bit;
                            if heavy_batch {
                                touch(weight.constant_check_work());
                                if !weight.is_constant() {
                                    touch(1);
                                    heavy[index] |= 1 << bit;
                                }
                            }
                        }
                    }
                }
            } else {
                for (bit, root) in roots.next().expect("one root batch").iter().enumerate() {
                    touch(1);
                    if let Some(&index) = indices.get(root) {
                        reach[index] |= 1 << bit;
                    }
                }
            }
            for (index, (_, terms)) in retained_order.iter().enumerate().rev() {
                self.check_edge(index)?;
                touch(1);
                let mask = reach[index];
                let heavy_mask = if heavy_batch {
                    touch(1);
                    heavy[index]
                } else {
                    0
                };
                if mask == 0 {
                    continue;
                }
                if let Some(terms) = terms {
                    let copies = mask.count_ones() as usize;
                    let priced_copies = copies.saturating_add(
                        (HEAVY_WEIGHT_PRODUCTS - 1)
                            .saturating_mul(heavy_mask.count_ones() as usize),
                    );
                    for (edge, (child, coefficient)) in terms.iter().enumerate() {
                        self.check_edge(edge)?;
                        touch(1);
                        if let Some(&child_index) = indices.get(child) {
                            reach[child_index] |= mask;
                            // Below a non-constant edge every unweighted
                            // value of these outputs is non-constant.
                            let carried = if heavy_batch && unweighted {
                                touch(1);
                                if matches!(coefficient.as_view(), AtomView::Num(_)) {
                                    heavy_mask
                                } else {
                                    mask
                                }
                            } else {
                                heavy_mask
                            };
                            if carried != 0 {
                                touch(1);
                                heavy[child_index] |= carried;
                            }
                            unpriced = unpriced.saturating_add(copies);
                            priced = priced.saturating_add(priced_copies);
                        }
                    }
                    // Priced visits never cost less than unpriced ones.
                    if (if pricing { priced } else { unpriced }) >= minimum_products {
                        return Ok(None);
                    }
                }
            }
        }
        Ok(Some(if pricing { priced } else { unpriced }))
    }

    fn check_edge(&self, index: usize) -> Result<()> {
        if index & 255 == 255 {
            self.cancellation.check()?;
        }
        Ok(())
    }
}

fn union(reach: &mut [u64], child: &[u64]) {
    touch(reach.len());
    for (word, child_word) in reach.iter_mut().zip(child) {
        *word |= child_word;
    }
}

fn popcount(reach: &[u64]) -> usize {
    touch(reach.len());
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
