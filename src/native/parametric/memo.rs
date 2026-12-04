//! Successful fixed rays from one exact native source in a reduction session.

use rustred::algebra::CoefficientPolynomial;
use rustred::solver::{IntegralOrder, SectorRule, SectorSolver, SourceSystem};
use std::any::Any;
use std::sync::{Arc, Mutex, OnceLock};
use std::time::Duration;
use symbolica::poly::PolyVariable;
use symbolica::prelude::{Integer, Rational};

const MAX_ENTRIES: usize = 64;
const MAX_SOURCE_BYTES: usize = 1024 * 1024;
const MAX_RAY_BYTES: usize = 4 * 1024 * 1024;
const MAX_SESSION_BYTES: usize = 16 * 1024 * 1024;

// The session may meet different families, epsilon samples, or target-dependent
// zero censuses. Only its first admitted native source owns the shared table.
// Solve-local banks remain available to every other source.
#[derive(Default)]
pub(crate) struct Memo(OnceLock<Box<dyn Any + Send + Sync>>);

// The identity is installed atomically, and all mutable table access checks
// for mutex poisoning. Preserve the cancellation token's unwind-safety traits.
impl std::panic::RefUnwindSafe for Memo {}

#[derive(Clone, Copy)]
pub(in crate::native) struct BoundSource<'a, const N: usize> {
    cache: &'a SourceCache<N>,
    sources: &'a SourceSystem<N>,
}

struct SourceCache<const N: usize> {
    family: String,
    epsilon: Option<Rational>,
    sources: Arc<SourceSystem<N>>,
    zero: Arc<[[bool; N]]>,
    depth: u32,
    entries: Mutex<Entries<N>>,
}

struct Entries<const N: usize> {
    items: Vec<Entry<N>>,
    bytes: usize,
    limit: usize,
}

struct Entry<const N: usize> {
    order: IntegralOrder<N>,
    ray: [Option<i16>; N],
    bytes: usize,
    effort_per_kib: u128,
    rules: Arc<Vec<SectorRule<N>>>,
    borrowed: bool,
}

pub(super) enum Rules<const N: usize> {
    Local(Vec<SectorRule<N>>),
    Shared(Arc<Vec<SectorRule<N>>>),
}

impl<const N: usize> Rules<N> {
    pub(super) fn as_slice(&self) -> &[SectorRule<N>] {
        match self {
            Self::Local(rules) => rules,
            Self::Shared(rules) => rules,
        }
    }
}

/// The pinned Symbolica exposes capture and enforcement but no public query
/// for an empty capture. Recognize only its explicit empty representation.
/// An unknown representation keeps the ordinary budget-checked RustRed search.
fn no_cooperative_limits() -> bool {
    let current = symbolica::utils::resources::ResourceBudget::capture_current();
    format!("{current:?}") == "CapturedResourceBudgets([])"
}

impl Memo {
    pub(in crate::native) fn bind<'a, const N: usize>(
        &'a self,
        family: &str,
        epsilon: Option<&Rational>,
        sources: &'a Arc<SourceSystem<N>>,
        zero: &Arc<[[bool; N]]>,
        depth: u32,
    ) -> Option<BoundSource<'a, N>> {
        if !no_cooperative_limits() {
            return None;
        }
        if self.0.get().is_none() {
            if family.len() > MAX_SOURCE_BYTES {
                return None;
            }
            let epsilon = epsilon.cloned();
            let bytes = source_bytes(family, epsilon.as_ref(), sources, zero);
            if bytes > MAX_SOURCE_BYTES {
                return None;
            }
            let items = Vec::with_capacity(MAX_ENTRIES);
            let limit = MAX_SESSION_BYTES.checked_sub(bytes + vec_bytes(&items))?;
            let cache = SourceCache {
                family: family.to_owned(),
                epsilon,
                sources: Arc::clone(sources),
                zero: Arc::clone(zero),
                depth,
                entries: Mutex::new(Entries {
                    items,
                    bytes: 0,
                    limit,
                }),
            };
            // Concurrent calls may both construct a candidate. Only the winning
            // source is installed and its full identity is still checked below.
            let _ = self.0.set(Box::new(cache));
        }
        let cache = self.0.get()?.downcast_ref::<SourceCache<N>>()?;
        if cache.family != family
            || cache.epsilon.as_ref() != epsilon
            || &*cache.zero != &**zero
            || cache.depth != depth
            || !same_sources(&cache.sources, sources)
        {
            return None;
        }
        Some(BoundSource { cache, sources })
    }
}

fn same_sources<const N: usize>(a: &SourceSystem<N>, b: &SourceSystem<N>) -> bool {
    a.active_arity() == b.active_arity()
        && a.fixed() == b.fixed()
        && a.two_sided_axes() == b.two_sided_axes()
        && a.index_variables() == b.index_variables()
        && a.coefficient_variables() == b.coefficient_variables()
        && a.conditions() == b.conditions()
        && a.rows() == b.rows()
}

impl<const N: usize> BoundSource<'_, N> {
    pub(super) fn accepts(
        &self,
        sources: &SourceSystem<N>,
        solver: &SectorSolver<'_, N>,
        depth: u32,
    ) -> bool {
        // Bind the bank to the source borrowed for this solve. Across solves,
        // bind() verifies the typed family fingerprint and the algebraic rows.
        std::ptr::eq(self.sources, sources)
            && self.cache.depth == depth
            && solver.source_visit_order().is_none()
            && solver.ordering().program().is_none()
            && no_cooperative_limits()
    }

    pub(super) fn find(
        &self,
        order: &IntegralOrder<N>,
        ray: &[Option<i16>; N],
    ) -> Option<Arc<Vec<SectorRule<N>>>> {
        let mut entries = self.cache.entries.lock().ok()?;
        let entry = entries
            .items
            .iter_mut()
            .find(|entry| &entry.order == order && &entry.ray == ray)?;
        entry.borrowed = true;
        Some(Arc::clone(&entry.rules))
    }

    pub(super) fn admit(
        &self,
        order: &IntegralOrder<N>,
        ray: [Option<i16>; N],
        rules: Vec<SectorRule<N>>,
        elapsed: Duration,
    ) -> Rules<N> {
        if rules.is_empty() {
            return Rules::Local(rules);
        }
        let bytes = rule_bytes(&rules);
        if bytes > MAX_RAY_BYTES {
            return Rules::Local(rules);
        }
        let effort_per_kib = elapsed.as_nanos() * 1024 / bytes as u128;
        let Ok(mut entries) = self.cache.entries.lock() else {
            return Rules::Local(rules);
        };
        if entries
            .items
            .iter()
            .any(|entry| &entry.order == order && entry.ray == ray)
        {
            return Rules::Local(rules);
        }
        if entries.bytes + bytes > entries.limit || entries.items.len() == MAX_ENTRIES {
            // A borrow keeps the payload charged until its last external Arc
            // is released. The generating bank would already own its payload.
            let mut victims: Vec<_> = entries
                .items
                .iter()
                .enumerate()
                .filter(|(_, entry)| {
                    entry.effort_per_kib < effort_per_kib
                        && (!entry.borrowed || Arc::strong_count(&entry.rules) == 1)
                })
                .map(|(index, entry)| (entry.effort_per_kib, index))
                .collect();
            victims.sort_unstable();
            let mut remaining = entries.bytes;
            let Some(last) = victims.iter().position(|&(_, index)| {
                remaining -= entries.items[index].bytes;
                remaining + bytes <= entries.limit
            }) else {
                return Rules::Local(rules);
            };
            // Commit only a complete eviction plan. Descending indices keep
            // every pending victim's index valid across swap_remove.
            let selected = &mut victims[..=last];
            selected.sort_unstable_by_key(|&(_, index)| std::cmp::Reverse(index));
            for &mut (_, index) in selected {
                entries.items.swap_remove(index);
            }
            entries.bytes = remaining;
        }
        let rules = Arc::new(rules);
        entries.bytes += bytes;
        entries.items.push(Entry {
            order: order.clone(),
            ray,
            bytes,
            effort_per_kib,
            rules: Arc::clone(&rules),
            borrowed: false,
        });
        Rules::Shared(rules)
    }
}

fn vec_bytes<T>(values: &Vec<T>) -> usize {
    32usize.saturating_add(values.capacity().saturating_mul(size_of::<T>()))
}

fn integer_bytes(value: &Integer) -> usize {
    match value {
        #[cfg(feature = "native")]
        Integer::Large(value) => 32 + (value.as_raw().capacity() as usize).div_ceil(8),
        // The portable backend does not expose spare limb capacity.
        #[cfg(not(feature = "native"))]
        Integer::Large(_) => usize::MAX,
        _ => 0,
    }
}

fn polynomial_bytes(poly: &CoefficientPolynomial) -> usize {
    let variables = poly.variables();
    if variables
        .iter()
        .any(|v| !matches!(v, PolyVariable::Symbol(_) | PolyVariable::Temporary(_)))
    {
        return usize::MAX;
    }
    // Charge both buffers and the nested integer allocations. Charge a full
    // polynomial context and variable array per polynomial even when shared.
    poly.coefficients.iter().fold(
        256usize
            .saturating_add(vec_bytes(variables))
            .saturating_add(vec_bytes(&poly.coefficients))
            .saturating_add(vec_bytes(&poly.exponents)),
        |bytes, integer| bytes.saturating_add(integer_bytes(integer)),
    )
}

fn source_bytes<const N: usize>(
    family: &str,
    epsilon: Option<&Rational>,
    sources: &SourceSystem<N>,
    zero: &[[bool; N]],
) -> usize {
    let mut bytes = size_of::<SourceCache<N>>()
        .saturating_add(size_of::<SourceSystem<N>>())
        .saturating_add(512)
        .saturating_add(family.len())
        .saturating_add(size_of_val(zero))
        .saturating_add(
            sources
                .coefficient_variables()
                .len()
                .saturating_mul(size_of::<usize>()),
        )
        .saturating_add(size_of_val(sources.rows()));
    if let Some(epsilon) = epsilon {
        bytes = bytes
            .saturating_add(integer_bytes(epsilon.numerator_ref()))
            .saturating_add(integer_bytes(epsilon.denominator_ref()));
    }
    for row in sources.rows() {
        bytes = bytes.saturating_add(vec_bytes(row));
        for term in row {
            bytes = bytes.saturating_add(polynomial_bytes(&term.coefficient));
        }
    }
    // SourceSystem fills this Vec by pushing conditions. Charge growth slack
    // as well as every polynomial's separately allocated buffers.
    bytes = bytes.saturating_add(2 * size_of_val(sources.conditions()));
    for condition in sources.conditions() {
        bytes = bytes.saturating_add(polynomial_bytes(condition));
    }
    bytes
}

fn rule_bytes<const N: usize>(rules: &Vec<SectorRule<N>>) -> usize {
    let mut bytes = 64usize.saturating_add(vec_bytes(rules));
    for rule in rules {
        let candidate = &rule.candidate;
        if candidate.case.affine().is_some() {
            // RustRed's affine cases own a chart with private allocations.
            return usize::MAX;
        }
        bytes = bytes
            .saturating_add(vec_bytes(&candidate.sources))
            .saturating_add(vec_bytes(&candidate.rhs))
            .saturating_add(vec_bytes(&rule.exceptions.branches));
        for term in &candidate.rhs {
            bytes = bytes
                .saturating_add(polynomial_bytes(&term.coefficient.numerator))
                .saturating_add(polynomial_bytes(&term.coefficient.denominator));
        }
        for branch in &rule.exceptions.branches {
            bytes = bytes.saturating_add(vec_bytes(branch));
            for equation in branch {
                bytes = bytes.saturating_add(polynomial_bytes(equation));
            }
        }
        if bytes > MAX_RAY_BYTES {
            break;
        }
    }
    bytes
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::native::parametric::tests::{rule, sector, setup};

    #[test]
    fn eviction_respects_live_owners_and_charges_nested_polynomial_capacity() {
        let small_effort = Duration::from_millis(1);
        let big_effort = Duration::from_millis(10);
        let sources = Arc::new(setup());
        let memo = Memo::default();
        let zero = Arc::from([]);
        let bound = memo.bind("fixture", None, &sources, &zero, 3).unwrap();
        let order = IntegralOrder::new(sector(), [false; 9]);
        let mut oversized = rule(&sources, -1);
        oversized.candidate.rhs[0]
            .coefficient
            .numerator
            .exponents
            .reserve(MAX_RAY_BYTES);
        let first_ray = *oversized.candidate.case.fixed();
        assert!(matches!(
            bound.admit(&order, first_ray, vec![oversized], small_effort),
            Rules::Local(_)
        ));
        assert!(matches!(
            bound.admit(&order, first_ray, vec![], small_effort),
            Rules::Local(_)
        ));
        assert!(bound.find(&order, &first_ray).is_none());
        assert_eq!(bound.cache.entries.lock().unwrap().bytes, 0);

        let ordering_more = || vec![rule(&sources, -1), rule(&sources, -2)];
        let limit = rule_bytes(&ordering_more());
        bound.cache.entries.lock().unwrap().limit = limit;
        let first = bound.admit(&order, first_ray, vec![rule(&sources, -1)], small_effort);
        let Rules::Shared(first) = first else {
            panic!("a small successful ray must fit");
        };
        let hit = bound.find(&order, &first_ray).unwrap();
        let concurrent_hit = bound.find(&order, &first_ray).unwrap();
        assert!(Arc::ptr_eq(&first, &hit));
        assert!(Arc::ptr_eq(&hit, &concurrent_hit));
        let mut second_ray = first_ray;
        second_ray[0] = Some(-1);
        assert!(matches!(
            bound.admit(&order, second_ray, ordering_more(), big_effort),
            Rules::Local(_)
        ));
        drop(first);
        drop(hit);
        assert!(matches!(
            bound.admit(&order, second_ray, ordering_more(), big_effort),
            Rules::Local(_)
        ));
        drop(concurrent_hit);
        assert!(matches!(
            bound.admit(&order, second_ray, ordering_more(), big_effort),
            Rules::Shared(_)
        ));
        assert!(bound.find(&order, &first_ray).is_none());
        assert!(bound.find(&order, &second_ray).is_some());
        assert_eq!(bound.cache.entries.lock().unwrap().bytes, limit);
    }

    #[test]
    fn failed_admission_preserves_lower_ranked_entries() {
        let sources = Arc::new(setup());
        let memo = Memo::default();
        let zero = Arc::from([]);
        let bound = memo.bind("fixture", None, &sources, &zero, 3).unwrap();
        let order = IntegralOrder::new(sector(), [false; 9]);
        let ray = |a| {
            let mut ray = *rule(&sources, -1).candidate.case.fixed();
            ray[0] = Some(a);
            ray
        };
        let single = || vec![rule(&sources, -1)];
        let limit = 2 * rule_bytes(&single());
        bound.cache.entries.lock().unwrap().limit = limit;
        for (axis, cost) in [(0, 1), (-1, 100)] {
            assert!(matches!(
                bound.admit(&order, ray(axis), single(), Duration::from_millis(cost)),
                Rules::Shared(_)
            ));
        }
        // The lower-ranked bundle is evictable, but removing it would not
        // make enough room, and the other bundle outranks the new candidate.
        let larger = vec![rule(&sources, -1), rule(&sources, -2)];
        assert!(rule_bytes(&larger) > limit / 2 && rule_bytes(&larger) <= limit);
        assert!(matches!(
            bound.admit(&order, ray(-2), larger, Duration::from_millis(10)),
            Rules::Local(_)
        ));
        assert!(bound.find(&order, &ray(0)).is_some());
        assert!(bound.find(&order, &ray(-1)).is_some());
        assert!(bound.find(&order, &ray(-2)).is_none());
        assert_eq!(bound.cache.entries.lock().unwrap().bytes, limit);
    }

    #[test]
    fn originating_banks_can_keep_evicted_rules_while_many_rays_are_admitted() {
        let sources = Arc::new(setup());
        let memo = Memo::default();
        let zero = Arc::from([]);
        let bound = memo.bind("fixture", None, &sources, &zero, 3).unwrap();
        let order = IntegralOrder::new(sector(), [false; 9]);
        let rules = |count| (0..count).map(|_| rule(&sources, -1)).collect();
        let limit = rule_bytes(&rules(4));
        bound.cache.entries.lock().unwrap().limit = limit;
        let mut origin = Vec::new();
        for rank in 1..=32 {
            let mut ray = *rule(&sources, -1).candidate.case.fixed();
            ray[0] = Some(-rank);
            let (count, millis) = if rank > 16 { (4, 20) } else { (1, 1) };
            origin.push(bound.admit(&order, ray, rules(count), Duration::from_millis(millis)));
            assert!(bound.cache.entries.lock().unwrap().bytes <= limit);
        }
        let mut first = *rule(&sources, -1).candidate.case.fixed();
        first[0] = Some(-1);
        assert!(bound.find(&order, &first).is_none());
        assert_eq!(origin[0].as_slice().len(), 1);
        let entries = bound.cache.entries.lock().unwrap();
        assert_eq!(entries.items.len(), 1);
        assert_eq!(entries.items[0].rules.len(), 4);
    }

    #[test]
    fn cloned_context_keeps_cancellation_but_cannot_extend_native_memo_lifetime() {
        fn unwind_safe<T: std::panic::UnwindSafe + std::panic::RefUnwindSafe>() {}
        unwind_safe::<crate::CancellationToken>();
        let memo = Arc::new(Memo::default());
        let original = crate::RunContext::default();
        let attached = original.with_native_ray_memo(&memo).clone();
        assert!(original.native_ray_memo().is_none());
        assert!(Arc::ptr_eq(&attached.native_ray_memo().unwrap(), &memo));
        original.cancellation.cancel();
        assert!(attached.cancellation.is_cancelled());
        drop(memo);
        assert!(attached.native_ray_memo().is_none());
    }
}
