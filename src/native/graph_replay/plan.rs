//! The substitution direction of a compact exact replay.
//!
//! The estimates are those of the expander's adaptive plan
//! (`substitution::AdaptivePlan`): per retained rank, the terminals its
//! expansion can reach and the products backward substitution multiplies,
//! the entries simultaneously live, and per requested row the retained edges
//! forward substitution visits, a visit below a non-constant edge priced as
//! [`HEAVY_WEIGHT_PRODUCTS`] products. Backward is chosen unless it needs
//! more than twice the forward products, or exceeds the live-entry or
//! product limit.
//!
//! The adaptive plan bounds its own index and bitset work for the repeated
//! frontier checks of a native search, and falls back to forward
//! substitution beyond 65,536 nodes. A compact replay runs once per fiber
//! on dense ranks, and the planning work here is linear in the retained
//! edges times the terminal words. Within the adaptive plan's limits both
//! choose the same direction; beyond them this plan still compares the two
//! directions, up to the live-entry and product limits below.
use super::compact::Shape;
use crate::native::raw_graph::RawGraph;
use crate::native::substitution::{Direction, ForwardReason, HEAVY_WEIGHT_PRODUCTS, WorkEstimate};
use crate::{Result, RunContext};
use symbolica::prelude::AtomView;

/// Limits of the expander's adaptive plan, which a smaller replay keeps.
const ADAPTIVE_MAX_NODES: usize = 65_536;
const ADAPTIVE_MAX_LIVE_ENTRIES: usize = 65_536;
const ADAPTIVE_MAX_PRODUCTS: usize = 4_000_000;

/// Simultaneously live backward entries a large compact replay may keep.
pub(super) const MAX_LIVE_ENTRIES: usize = 262_144;
/// Backward products a large compact replay may multiply.
pub(super) const MAX_PRODUCTS: usize = 32_000_000;
/// Bitset words the planner may read or write.
const MAX_PLAN_WORDS: usize = 1 << 30;
/// Simultaneously live bitset words of the planner.
const MAX_LIVE_WORDS: usize = 1 << 26;

/// The planner's estimates, for reports and tests.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct Estimate {
    pub(crate) peak_live_entries: usize,
    pub(crate) backward_products: usize,
    pub(crate) forward_products: usize,
}

struct Limits {
    live_entries: usize,
    products: usize,
}

impl Limits {
    /// The adaptive plan's limits within its node limit, the compact
    /// replay's beyond it.
    fn of(reachable: usize) -> Self {
        if reachable <= ADAPTIVE_MAX_NODES {
            Self {
                live_entries: ADAPTIVE_MAX_LIVE_ENTRIES,
                products: ADAPTIVE_MAX_PRODUCTS,
            }
        } else {
            Self {
                live_entries: MAX_LIVE_ENTRIES,
                products: MAX_PRODUCTS,
            }
        }
    }
}

fn account(
    estimate: &mut WorkEstimate,
    limits: &Limits,
    live: usize,
    width: usize,
    products: usize,
    inputs: usize,
) -> Option<ForwardReason> {
    // As `WorkEstimate::account_row`: each coefficient sum keeps at most one
    // partial value per binary bin, next to the converted output.
    let bins = (usize::BITS - inputs.leading_zeros()) as usize;
    let sums = products.min(width.saturating_mul(bins));
    let entries = live.saturating_add(width).saturating_add(sums);
    estimate.peak_live_entries = estimate.peak_live_entries.max(entries);
    estimate.backward_products = estimate.backward_products.saturating_add(products);
    if entries > limits.live_entries {
        Some(ForwardReason::LiveEntries(*estimate))
    } else if estimate.backward_products > limits.products {
        Some(ForwardReason::AbsoluteProducts(*estimate))
    } else if estimate.backward_products > estimate.forward_products_bound.saturating_mul(2) {
        Some(ForwardReason::RelativeProducts(*estimate))
    } else {
        None
    }
}

/// The direction of an exact replay of `shape` for `roots` requested
/// targets (non-interned targets included, as the expander counts them).
pub(super) fn direction(
    graph: &RawGraph,
    shape: &Shape,
    roots: usize,
    context: &RunContext,
) -> Result<Direction> {
    Ok(plan(graph, shape, roots, context)?.0)
}

/// The direction and the estimates it was chosen by.
pub(super) fn plan(
    graph: &RawGraph,
    shape: &Shape,
    roots: usize,
    context: &RunContext,
) -> Result<(Direction, Estimate)> {
    context.cancellation.check()?;
    let retained = shape.nodes.len();
    let terminals = shape.terminals.len();
    let none = Estimate::default();
    if shape.reachable <= 64 && roots <= 64 {
        return Ok((Direction::Backward, none));
    }
    if terminals == 0 {
        return Ok((Direction::Backward, none));
    }
    let limits = Limits::of(shape.reachable);
    let words = terminals.div_ceil(u64::BITS as usize);
    let edges = shape.children.len();
    let planning = edges.saturating_add(2 * retained).saturating_mul(words);
    if planning > MAX_PLAN_WORDS {
        return Ok((Direction::Forward(ForwardReason::WordLimit), none));
    }

    let mut uses = vec![0u32; retained];
    for root in shape.roots.iter().filter_map(|r| shape.root_rank(*r)) {
        uses[root as usize] += 1;
    }
    for &child in &shape.children {
        uses[child as usize] += 1;
    }
    let constant = |e: usize| {
        let c = shape.used[shape.coefficient[e] as usize];
        matches!(graph.coefficient(c).as_view(), AtomView::Num(_))
    };
    let variable_edges = (0..edges).any(|e| !constant(e));
    let price = if variable_edges {
        HEAVY_WEIGHT_PRODUCTS
    } else {
        1
    };
    let mut estimate = WorkEstimate {
        peak_live_entries: 0,
        backward_products: 0,
        forward_products_bound: edges.saturating_mul(roots).saturating_mul(price),
    };
    let report = |estimate: &WorkEstimate, forward: usize| Estimate {
        peak_live_entries: estimate.peak_live_entries,
        backward_products: estimate.backward_products,
        forward_products: forward,
    };

    // Terminal reach of each live rank, released after its last use.
    let max_live_rows = MAX_LIVE_WORDS / words;
    let mut reach: Vec<Option<(usize, Box<[u64]>)>> = Vec::with_capacity(retained);
    reach.resize_with(retained, || None);
    let mut live_rows = 0usize;
    let mut live_entries = 0usize;
    for r in 0..retained as u32 {
        if r & 1023 == 1023 {
            context.cancellation.check()?;
        }
        if live_rows >= max_live_rows {
            let estimate = report(&estimate, estimate.forward_products_bound);
            return Ok((Direction::Forward(ForwardReason::BitsetLimit), estimate));
        }
        let live_before = live_entries;
        let mut bits = vec![0u64; words].into_boxed_slice();
        let mut products = 0usize;
        let terminal = shape.terminal[r as usize];
        let width = if terminal != super::compact::NONE {
            bits[terminal as usize / 64] = 1 << (terminal % 64);
            1
        } else {
            let range = shape.edges(r);
            for e in range.clone() {
                let child = shape.children[e] as usize;
                let (width, child_bits) = reach[child].as_ref().expect("child planned first");
                for (word, child_word) in bits.iter_mut().zip(child_bits.iter()) {
                    *word |= child_word;
                }
                products = products.saturating_add(*width);
                uses[child] -= 1;
                if uses[child] == 0 {
                    live_entries -= reach[child].take().expect("live child").0;
                    live_rows -= 1;
                }
            }
            bits.iter().map(|w| w.count_ones() as usize).sum()
        };
        let inputs = shape.edges(r).len();
        if let Some(reason) = account(&mut estimate, &limits, live_before, width, products, inputs)
        {
            let forward = estimate.forward_products_bound;
            return Ok((Direction::Forward(reason), report(&estimate, forward)));
        }
        reach[r as usize] = Some((width, bits));
        live_entries += width;
        live_rows += 1;
    }
    drop(reach);

    // Refine the forward bound only when it can change the result.
    let minimum = estimate.backward_products.div_ceil(2);
    if minimum > edges {
        let forward = forward_products(shape, &constant, variable_edges, minimum, context)?;
        if let Some(forward) = forward {
            estimate.forward_products_bound = forward;
            return Ok((
                Direction::Forward(ForwardReason::RelativeProducts(estimate)),
                report(&estimate, forward),
            ));
        }
    }
    let forward = estimate.forward_products_bound;
    Ok((Direction::Backward, report(&estimate, forward)))
}

/// The retained edges forward substitution visits over all requested rows,
/// a visit below a non-constant edge priced as [`HEAVY_WEIGHT_PRODUCTS`]
/// (`AdaptivePlan::cheaper_forward_bound` without its word budget). Only if
/// below `minimum`.
fn forward_products(
    shape: &Shape,
    constant: &dyn Fn(usize) -> bool,
    pricing: bool,
    minimum: usize,
    context: &RunContext,
) -> Result<Option<usize>> {
    let retained = shape.nodes.len();
    let roots = shape
        .roots
        .iter()
        .map(|r| shape.root_rank(*r))
        .collect::<Vec<_>>();
    let mut reach = vec![0u64; retained];
    let mut heavy = vec![0u64; retained];
    let mut unpriced = 0usize;
    let mut priced = 0usize;
    for batch in roots.chunks(64) {
        context.cancellation.check()?;
        reach.fill(0);
        heavy.fill(0);
        for (bit, root) in batch.iter().enumerate() {
            if let Some(r) = root {
                reach[*r as usize] |= 1 << bit;
            }
        }
        for r in (0..retained as u32).rev() {
            if r & 1023 == 1023 {
                context.cancellation.check()?;
            }
            let mask = reach[r as usize];
            if mask == 0 || shape.terminal[r as usize] != super::compact::NONE {
                continue;
            }
            let heavy_mask = heavy[r as usize];
            let copies = mask.count_ones() as usize;
            let priced_copies = copies.saturating_add(
                (HEAVY_WEIGHT_PRODUCTS - 1).saturating_mul(heavy_mask.count_ones() as usize),
            );
            for e in shape.edges(r) {
                let child = shape.children[e] as usize;
                reach[child] |= mask;
                let carried = if pricing && !constant(e) {
                    mask
                } else {
                    heavy_mask
                };
                heavy[child] |= carried;
                unpriced = unpriced.saturating_add(copies);
                priced = priced.saturating_add(priced_copies);
            }
            if (if pricing { priced } else { unpriced }) >= minimum {
                return Ok(None);
            }
        }
    }
    Ok(Some(if pricing { priced } else { unpriced }))
}
