//! Bounded, shared cache of the exact boundary-region algebra.
//!
//! Matching an AMF solution at auxiliary-mass infinity needs, for every master
//! and every asymptotic loop region, the region's leading eta power and, up to
//! the half order selected by the numerical Frobenius basis, the exact
//! expansion coefficients factored into products of simpler boundary
//! integrals. All of these are exact functions of the family, its deformation
//! mask, the master, the region and the half order. They never depend on the
//! epsilon sample or on the working precision, so every coordinate of an
//! epsilon fit and every refinement attempt shares them.
//!
//! Only exact symbolic data are stored: region inventories, transformed
//! families, leading powers and exponents, Jacobian determinants as exact
//! atoms, factored boundary products, the recursive requests they imply, and
//! scaleless decisions. Region orders, numerical Jacobians and constants, the
//! recursive numerical values and the boundary match are recomputed for every
//! sample and precision by the caller.
//!
//! Keys are typed and complete: a family key destructures every field of the
//! family, so a new family field cannot be silently omitted. The cache is
//! bounded by an estimate of its heap bytes and evicts the least recently used
//! entries. A miss is computed without holding the lock and published under a
//! brief lock; concurrent misses on one key may compute it twice, but no Rayon
//! worker ever waits for another worker's recursive computation.
use super::{BoundaryProduct, boundary_family_key, scaleless};
use crate::regions::LoopRegion;
use crate::*;
use std::{
    collections::{BTreeMap, BTreeSet, HashMap},
    mem::size_of,
    sync::{Arc, Mutex},
};
use symbolica::prelude::*;

/// Default byte budget. The complete region algebra of the largest production
/// boundary trees needs a few tens of megabytes (22 MB for the 70-master D186
/// tree, 14 MB for D187); the bound only has to stop unrelated families from
/// accumulating over a long session.
pub(crate) const DEFAULT_REGION_CACHE_BYTES: usize = 64 << 20;

/// Fixed charge per entry for the map slot, the recency index and the key.
const ENTRY_OVERHEAD: usize = 160;

/// Every field of an [`IntegralFamily`].
#[derive(Clone, PartialEq, Eq, Hash)]
struct FamilyKey {
    name: String,
    loops: Vec<String>,
    external: Vec<String>,
    external_gram: Vec<Vec<Atom>>,
    propagators: Vec<(Atom, Vec<Atom>)>,
    physical_propagators: usize,
    epsilon: Symbol,
    dimension: i64,
}

impl FamilyKey {
    fn new(family: &IntegralFamily) -> Self {
        // Destructure, so that a new family field fails to compile here
        // instead of being silently left out of the key.
        let IntegralFamily {
            name,
            loops,
            external,
            external_gram,
            propagators,
            physical_propagators,
            epsilon,
            dimension,
        } = family;
        Self {
            name: name.clone(),
            loops: loops.clone(),
            external: external.clone(),
            external_gram: external_gram.clone(),
            propagators: propagators
                .iter()
                .map(
                    |Propagator {
                         constant,
                         scalar_products,
                     }| (constant.clone(), scalar_products.clone()),
                )
                .collect(),
            physical_propagators: *physical_propagators,
            epsilon: *epsilon,
            dimension: *dimension,
        }
    }
}

#[derive(Clone, PartialEq, Eq, Hash)]
enum Key {
    /// Regions of a family under one deformation mask.
    Plan {
        family: Arc<FamilyKey>,
        shifted: Vec<bool>,
    },
    /// Leading powers of one master in every region of a plan.
    Powers { plan: u64, integral: Integral },
    /// The factored expansion of one master in one region to one half order.
    Terms {
        plan: u64,
        integral: Integral,
        region: usize,
        half_order: usize,
    },
    /// Whether the sector of `mask` vanishes in dimensional regularization.
    Scaleless {
        family: Arc<FamilyKey>,
        mask: Vec<bool>,
    },
}

#[derive(Clone)]
enum Value {
    Plan(Arc<RegionPlan>),
    Powers(Arc<RegionPowers>),
    Terms(Arc<RegionTerms>),
    Scaleless(bool),
}

/// The regions of one family and deformation mask.
pub(crate) struct RegionPlan {
    /// Unique within its cache. Dependent entries are keyed by it, so a
    /// recomputed plan never pairs with another plan's region indices.
    id: u64,
    pub(crate) regions: Vec<LoopRegion>,
    /// `family.transform_loops(&regions[r].transformation)`, shared by every
    /// master's expansion in region `r`.
    transformed: Vec<IntegralFamily>,
}

/// One master's leading eta power in every region of a plan, and the exact
/// exponents of the even and odd half-order series.
pub(crate) struct RegionPowers {
    pub(crate) powers: Vec<Atom>,
    pub(crate) exponents: Vec<[Atom; 2]>,
}

/// One master's factored region expansion through one half order.
pub(crate) struct RegionTerms {
    /// The exact transformation determinant of the region measure.
    pub(crate) jacobian_determinant: Atom,
    /// Non-vanishing boundary products for each power of t = eta^(-1/2).
    pub(crate) coefficients: Vec<Vec<BoundaryProduct>>,
    /// Recursive boundary integrals the products need, grouped by family.
    pub(crate) requests: Vec<BoundaryRequest>,
}

/// Boundary integrals of one family, with their canonical value keys.
pub(crate) struct BoundaryRequest {
    pub(crate) family_key: String,
    pub(crate) family: Arc<IntegralFamily>,
    pub(crate) targets: Vec<(Integral, String)>,
}

/// Cumulative counters and current size.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct RegionCacheStats {
    pub(crate) hits: u64,
    pub(crate) misses: u64,
    pub(crate) evictions: u64,
    /// Values computed but not retained because they exceed the budget alone.
    pub(crate) oversized: u64,
    pub(crate) entries: usize,
    pub(crate) bytes: usize,
    pub(crate) peak_bytes: usize,
}

struct Entry {
    value: Value,
    bytes: usize,
    used: u64,
}

#[derive(Default)]
struct Inner {
    entries: HashMap<Key, Entry>,
    /// Recency index: last use tick to key. Ticks are unique.
    recency: BTreeMap<u64, Key>,
    clock: u64,
    next_plan: u64,
    stats: RegionCacheStats,
}

impl Inner {
    fn tick(&mut self) -> u64 {
        self.clock += 1;
        self.clock
    }

    fn get(&mut self, key: &Key) -> Option<Value> {
        let tick = self.tick();
        let Some(entry) = self.entries.get_mut(key) else {
            self.stats.misses += 1;
            return None;
        };
        let previous = std::mem::replace(&mut entry.used, tick);
        let value = entry.value.clone();
        if let Some(key) = self.recency.remove(&previous) {
            self.recency.insert(tick, key);
        }
        self.stats.hits += 1;
        Some(value)
    }

    /// Publish a computed value. An entry published concurrently by another
    /// worker wins, so every caller observes one value per key.
    fn insert(&mut self, budget: usize, key: Key, value: Value, bytes: usize) -> Value {
        if let Some(existing) = self.entries.get(&key) {
            return existing.value.clone();
        }
        if bytes > budget {
            self.stats.oversized += 1;
            return value;
        }
        while self.stats.bytes + bytes > budget {
            let Some((_, oldest)) = self.recency.pop_first() else {
                break;
            };
            if let Some(entry) = self.entries.remove(&oldest) {
                self.stats.bytes -= entry.bytes;
                self.stats.evictions += 1;
            }
        }
        let tick = self.tick();
        self.recency.insert(tick, key.clone());
        self.entries.insert(
            key,
            Entry {
                value: value.clone(),
                bytes,
                used: tick,
            },
        );
        self.stats.bytes += bytes;
        self.stats.entries = self.entries.len();
        self.stats.peak_bytes = self.stats.peak_bytes.max(self.stats.bytes);
        value
    }
}

/// Byte-bounded least-recently-used cache of exact region algebra.
pub(crate) struct RegionCache {
    budget: usize,
    inner: Mutex<Inner>,
}

impl Default for RegionCache {
    fn default() -> Self {
        Self::with_budget(DEFAULT_REGION_CACHE_BYTES)
    }
}

impl RegionCache {
    pub(crate) fn with_budget(budget: usize) -> Self {
        Self {
            budget,
            inner: Mutex::default(),
        }
    }

    #[cfg(test)]
    pub(crate) fn stats(&self) -> RegionCacheStats {
        self.inner
            .lock()
            .map(|inner| {
                let mut stats = inner.stats;
                stats.entries = inner.entries.len();
                stats
            })
            .unwrap_or_default()
    }

    /// A poisoned lock only disables caching; values are then recomputed.
    fn lookup(&self, key: &Key) -> Option<Value> {
        self.inner.lock().ok()?.get(key)
    }

    fn publish(&self, key: Key, value: Value, bytes: usize) -> Value {
        match self.inner.lock() {
            Ok(mut inner) => inner.insert(self.budget, key, value, bytes + ENTRY_OVERHEAD),
            Err(_) => value,
        }
    }

    fn next_plan_id(&self) -> u64 {
        // Plan ids only need to be unique; a poisoned lock disables reuse of
        // dependent entries by drawing ids from an independent counter.
        static FALLBACK: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(1 << 63);
        match self.inner.lock() {
            Ok(mut inner) => {
                inner.next_plan += 1;
                inner.next_plan
            }
            Err(_) => FALLBACK.fetch_add(1, std::sync::atomic::Ordering::Relaxed),
        }
    }

    /// The loop regions of `family` and their transformed families.
    pub(crate) fn plan(
        &self,
        family: &IntegralFamily,
        shifted: &[bool],
    ) -> Result<Arc<RegionPlan>> {
        let key = Key::Plan {
            family: Arc::new(FamilyKey::new(family)),
            shifted: shifted.to_vec(),
        };
        if let Some(Value::Plan(plan)) = self.lookup(&key) {
            return Ok(plan);
        }
        let regions = crate::regions::enumerate_regions(family, crate::regions::MAX_REGION_CANDIDATES)?;
        let transformed = regions
            .iter()
            .map(|region| family.transform_loops(&region.transformation))
            .collect::<Result<Vec<_>>>()?;
        let bytes = regions.iter().map(region_bytes).sum::<usize>()
            + transformed.iter().map(family_bytes).sum::<usize>();
        let plan = Arc::new(RegionPlan {
            id: self.next_plan_id(),
            regions,
            transformed,
        });
        match self.publish(key, Value::Plan(plan.clone()), bytes) {
            Value::Plan(plan) => Ok(plan),
            _ => Ok(plan),
        }
    }

    /// Leading powers of `integral` in every region of `plan`.
    pub(crate) fn powers(
        &self,
        plan: &RegionPlan,
        family: &IntegralFamily,
        integral: &Integral,
        shifted: &[bool],
    ) -> Result<Arc<RegionPowers>> {
        let key = Key::Powers {
            plan: plan.id,
            integral: integral.clone(),
        };
        if let Some(Value::Powers(powers)) = self.lookup(&key) {
            return Ok(powers);
        }
        let powers = plan
            .regions
            .iter()
            .zip(&plan.transformed)
            .map(|(region, transformed)| {
                crate::regions::transformed_region_power(
                    family,
                    transformed,
                    integral,
                    shifted,
                    region,
                )
                .map(|eta_power| -eta_power)
            })
            .collect::<Result<Vec<_>>>()?;
        let exponents = powers
            .iter()
            .map(|power| {
                [0, 1].map(|parity| (power + Atom::num((parity as i64, 2))).together().cancel())
            })
            .collect::<Vec<_>>();
        let bytes = powers.iter().map(atom_bytes).sum::<usize>()
            + exponents.iter().flatten().map(atom_bytes).sum::<usize>();
        let powers = Arc::new(RegionPowers { powers, exponents });
        match self.publish(key, Value::Powers(powers.clone()), bytes) {
            Value::Powers(powers) => Ok(powers),
            _ => Ok(powers),
        }
    }

    /// The factored expansion of `integral` in region `region` of `plan`
    /// through `half_order`, with scaleless products removed.
    pub(crate) fn terms(
        &self,
        plan: &RegionPlan,
        family: &IntegralFamily,
        integral: &Integral,
        shifted: &[bool],
        region: usize,
        half_order: usize,
    ) -> Result<Arc<RegionTerms>> {
        let key = Key::Terms {
            plan: plan.id,
            integral: integral.clone(),
            region,
            half_order,
        };
        if let Some(Value::Terms(terms)) = self.lookup(&key) {
            return Ok(terms);
        }
        let (loop_region, transformed) = plan
            .regions
            .get(region)
            .zip(plan.transformed.get(region))
            .ok_or_else(|| Error::InvalidInput("boundary region index".into()))?;
        let expansion = crate::regions::expand_transformed_region(
            family,
            transformed,
            integral,
            shifted,
            loop_region,
            half_order,
        )?;
        let mut coefficients = Vec::with_capacity(expansion.coefficients.len());
        let mut requests = BTreeMap::<String, (Arc<IntegralFamily>, BTreeSet<Integral>)>::new();
        let mut value_keys = BTreeMap::<(String, Integral), String>::new();
        for expression in &expansion.coefficients {
            let factors = crate::integrand::factor_region(
                expression,
                &expansion.coordinates,
                family,
                &loop_region.hard,
                10000,
            )?;
            let mut products = Vec::new();
            for term in factors {
                let mut keys = Vec::new();
                let mut vanishes = false;
                for factor in &term.factors {
                    let key = factor.family.integral_key(&factor.integral)?;
                    if self.scaleless(&factor.family, &factor.integral)? {
                        vanishes = true;
                        break;
                    }
                    keys.push(key);
                }
                // Check every factor before requesting any recursive
                // values: one scaleless factor annihilates the product.
                if vanishes {
                    continue;
                }
                for (factor, value_key) in term.factors.into_iter().zip(&keys) {
                    let family_key = boundary_family_key(&factor.family)?;
                    value_keys.insert(
                        (family_key.clone(), factor.integral.clone()),
                        value_key.clone(),
                    );
                    requests
                        .entry(family_key)
                        .or_insert_with(|| (Arc::new(factor.family), BTreeSet::new()))
                        .1
                        .insert(factor.integral);
                }
                products.push(BoundaryProduct {
                    coefficient: term.coefficient,
                    factors: keys,
                });
            }
            coefficients.push(products);
        }
        let requests = requests
            .into_iter()
            .map(|(family_key, (family, targets))| {
                let targets = targets
                    .into_iter()
                    .map(|integral| {
                        let key = value_keys
                            .remove(&(family_key.clone(), integral.clone()))
                            .ok_or_else(|| {
                                Error::Numerical("missing boundary request value key".into())
                            })?;
                        Ok((integral, key))
                    })
                    .collect::<Result<Vec<_>>>()?;
                Ok(BoundaryRequest {
                    family_key,
                    family,
                    targets,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let bytes = atom_bytes(&expansion.jacobian_determinant)
            + coefficients
                .iter()
                .map(|products| {
                    size_of::<Vec<BoundaryProduct>>()
                        + products
                            .iter()
                            .map(|product| {
                                size_of::<BoundaryProduct>()
                                    + atom_bytes(&product.coefficient)
                                    + product.factors.iter().map(string_bytes).sum::<usize>()
                            })
                            .sum::<usize>()
                })
                .sum::<usize>()
            + requests
                .iter()
                .map(|request| {
                    size_of::<BoundaryRequest>()
                        + string_bytes(&request.family_key)
                        + family_bytes(&request.family)
                        + request
                            .targets
                            .iter()
                            .map(|(integral, key)| integral_bytes(integral) + string_bytes(key))
                            .sum::<usize>()
                })
                .sum::<usize>();
        let terms = Arc::new(RegionTerms {
            jacobian_determinant: expansion.jacobian_determinant,
            coefficients,
            requests,
        });
        match self.publish(key, Value::Terms(terms.clone()), bytes) {
            Value::Terms(terms) => Ok(terms),
            _ => Ok(terms),
        }
    }

    /// [`scaleless`], memoized by the family and the sector of `integral`.
    pub(crate) fn scaleless(&self, family: &IntegralFamily, integral: &Integral) -> Result<bool> {
        family.validate_integral(integral)?;
        let key = Key::Scaleless {
            family: Arc::new(FamilyKey::new(family)),
            mask: integral.0.iter().map(|&n| n > 0).collect(),
        };
        if let Some(Value::Scaleless(value)) = self.lookup(&key) {
            return Ok(value);
        }
        let value = scaleless(family, integral)?;
        let bytes = family_bytes(family) + integral.0.len();
        match self.publish(key, Value::Scaleless(value), bytes) {
            Value::Scaleless(value) => Ok(value),
            _ => Ok(value),
        }
    }
}

fn atom_bytes(atom: &Atom) -> usize {
    size_of::<Atom>() + atom.as_view().get_byte_size()
}

fn string_bytes(text: &String) -> usize {
    size_of::<String>() + text.capacity()
}

fn integral_bytes(integral: &Integral) -> usize {
    size_of::<Integral>() + integral.0.capacity() * size_of::<i16>()
}

fn family_bytes(family: &IntegralFamily) -> usize {
    size_of::<IntegralFamily>()
        + family.name.capacity()
        + family
            .loops
            .iter()
            .chain(&family.external)
            .map(string_bytes)
            .sum::<usize>()
        + family
            .external_gram
            .iter()
            .flatten()
            .map(atom_bytes)
            .sum::<usize>()
        + family
            .propagators
            .iter()
            .map(|p| {
                size_of::<Propagator>()
                    + atom_bytes(&p.constant)
                    + p.scalar_products.iter().map(atom_bytes).sum::<usize>()
            })
            .sum::<usize>()
}

fn region_bytes(region: &LoopRegion) -> usize {
    size_of::<LoopRegion>()
        + region
            .transformation
            .iter()
            .flatten()
            .map(atom_bytes)
            .sum::<usize>()
        + region.hard.len()
        + region.hard_branches.len()
        + atom_bytes(&region.jacobian_determinant)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A two-loop vacuum family with three distinct masses: its boundary
    /// regions factor into one-loop tadpoles and a massless-line product.
    fn family(mass: i64) -> IntegralFamily {
        IntegralFamily {
            name: "region_cache_sunset".into(),
            loops: vec!["k".into(), "l".into()],
            external: vec![],
            external_gram: vec![],
            propagators: vec![
                Propagator::quadratic(&[1, 0], &[], Atom::num(mass), &[]).unwrap(),
                Propagator::quadratic(&[0, 1], &[], Atom::num(2), &[]).unwrap(),
                Propagator::quadratic(&[1, 1], &[], Atom::one(), &[]).unwrap(),
            ],
            physical_propagators: 3,
            epsilon: symbol!("region_cache_tests::eps"),
            dimension: 4,
        }
    }

    fn mask(family: &IntegralFamily, mode: &MassMode) -> Vec<bool> {
        family
            .deform(symbol!("symbolica_amflow::eta"), mode)
            .unwrap()
            .1
    }

    fn basis() -> Vec<Integral> {
        vec![
            Integral(vec![1, 1, 1]),
            Integral(vec![2, 1, 1]),
            Integral(vec![1, 1, 0]),
        ]
    }

    /// Exact symbolic content of a terms entry, for equality checks.
    #[allow(clippy::type_complexity)]
    fn content(
        terms: &RegionTerms,
    ) -> (
        Atom,
        Vec<Vec<(Atom, Vec<String>)>>,
        Vec<(String, String, Vec<(Integral, String)>)>,
    ) {
        (
            terms.jacobian_determinant.clone(),
            terms
                .coefficients
                .iter()
                .map(|products| {
                    products
                        .iter()
                        .map(|p| (p.coefficient.clone(), p.factors.clone()))
                        .collect()
                })
                .collect(),
            terms
                .requests
                .iter()
                .map(|r| {
                    (
                        r.family_key.clone(),
                        format!("{:?}", r.family),
                        r.targets.clone(),
                    )
                })
                .collect(),
        )
    }

    /// The uncached computation the cache replaced, written out directly.
    #[allow(clippy::type_complexity)]
    fn direct(
        family: &IntegralFamily,
        integral: &Integral,
        shifted: &[bool],
        region: &LoopRegion,
        half_order: usize,
    ) -> (Atom, Vec<Vec<(Atom, Vec<String>)>>) {
        let expansion =
            crate::regions::expand_region(family, integral, shifted, region, half_order).unwrap();
        let coefficients = expansion
            .coefficients
            .iter()
            .map(|expression| {
                crate::integrand::factor_region(
                    expression,
                    &expansion.coordinates,
                    family,
                    &region.hard,
                    10000,
                )
                .unwrap()
                .into_iter()
                .filter(|term| {
                    !term
                        .factors
                        .iter()
                        .any(|f| scaleless(&f.family, &f.integral).unwrap())
                })
                .map(|term| {
                    (
                        term.coefficient,
                        term.factors
                            .iter()
                            .map(|f| f.family.integral_key(&f.integral).unwrap())
                            .collect(),
                    )
                })
                .collect()
            })
            .collect();
        (expansion.jacobian_determinant, coefficients)
    }

    #[test]
    fn cached_region_algebra_equals_the_direct_expansion() {
        let family = family(3);
        let shifted = mask(&family, &MassMode::All);
        let cache = RegionCache::default();
        let plan = cache.plan(&family, &shifted).unwrap();
        assert_eq!(
            format!("{:?}", plan.regions),
            format!(
                "{:?}",
                crate::regions::enumerate_regions(&family, crate::regions::MAX_REGION_CANDIDATES).unwrap()
            )
        );
        let mut nonempty = 0;
        for integral in basis() {
            let powers = cache.powers(&plan, &family, &integral, &shifted).unwrap();
            for (r, region) in plan.regions.iter().enumerate() {
                let expansion =
                    crate::regions::expand_region(&family, &integral, &shifted, region, 0).unwrap();
                assert_eq!(powers.powers[r], -expansion.eta_power.clone());
                for (parity, exponent) in powers.exponents[r].iter().enumerate() {
                    assert_eq!(
                        *exponent,
                        (-expansion.eta_power.clone() + Atom::num((parity as i64, 2)))
                            .together()
                            .cancel()
                    );
                }
                for half_order in [0, 3] {
                    let cold = cache
                        .terms(&plan, &family, &integral, &shifted, r, half_order)
                        .unwrap();
                    let (determinant, coefficients) =
                        direct(&family, &integral, &shifted, region, half_order);
                    let (cached_determinant, cached_coefficients, requests) = content(&cold);
                    assert_eq!(cached_determinant, determinant);
                    assert_eq!(cached_coefficients, coefficients);
                    nonempty += coefficients.iter().filter(|c| !c.is_empty()).count();
                    // Every product factor is requested exactly once.
                    let requested = requests
                        .iter()
                        .flat_map(|(_, _, targets)| targets.iter().map(|(_, key)| key.clone()))
                        .collect::<BTreeSet<_>>();
                    let needed = coefficients
                        .iter()
                        .flatten()
                        .flat_map(|(_, keys)| keys.iter().cloned())
                        .collect::<BTreeSet<_>>();
                    assert_eq!(requested, needed);
                    // A warm lookup returns the same shared entry.
                    let warm = cache
                        .terms(&plan, &family, &integral, &shifted, r, half_order)
                        .unwrap();
                    assert!(Arc::ptr_eq(&cold, &warm));
                }
            }
        }
        assert!(nonempty > 0);
        let stats = cache.stats();
        assert!(stats.hits > 0 && stats.misses > 0, "{stats:?}");
        assert!(stats.bytes <= DEFAULT_REGION_CACHE_BYTES);
        assert_eq!(stats.evictions, 0);
    }

    #[test]
    fn keys_separate_order_master_deformation_and_family() {
        let family = family(3);
        let all = mask(&family, &MassMode::All);
        let one = mask(&family, &MassMode::Propagators(vec![0]));
        assert_ne!(all, one);
        let cache = RegionCache::default();
        let plan = cache.plan(&family, &all).unwrap();
        assert!(Arc::ptr_eq(&plan, &cache.plan(&family, &all).unwrap()));
        // Another deformation mask or another family is another plan.
        let other_mask = cache.plan(&family, &one).unwrap();
        assert_ne!(plan.id, other_mask.id);
        let other_family = family_with(&family, |f| f.propagators[0].constant = Atom::num(-5));
        let other = cache.plan(&other_family, &all).unwrap();
        assert_ne!(plan.id, other.id);
        let renamed = family_with(&family, |f| f.dimension = 6);
        assert_ne!(plan.id, cache.plan(&renamed, &all).unwrap().id);
        let regulator = family_with(&family, |f| f.epsilon = symbol!("region_cache_tests::e2"));
        assert_ne!(plan.id, cache.plan(&regulator, &all).unwrap().id);

        // Another master is another powers entry; another half order is
        // another terms entry with more coefficients.
        let [a, b, _] = basis().try_into().unwrap();
        let pa = cache.powers(&plan, &family, &a, &all).unwrap();
        let pb = cache.powers(&plan, &family, &b, &all).unwrap();
        assert!(!Arc::ptr_eq(&pa, &pb));
        assert_ne!(pa.powers, pb.powers);
        let r = (0..plan.regions.len())
            .find(|&r| {
                !cache
                    .terms(&plan, &family, &a, &all, r, 2)
                    .unwrap()
                    .coefficients
                    .iter()
                    .all(Vec::is_empty)
            })
            .unwrap();
        let low = cache.terms(&plan, &family, &a, &all, r, 0).unwrap();
        let high = cache.terms(&plan, &family, &a, &all, r, 2).unwrap();
        assert_eq!(low.coefficients.len(), 1);
        assert_eq!(high.coefficients.len(), 3);
        assert_eq!(content(&low).1[0], content(&high).1[0]);
        let other_master = cache.terms(&plan, &family, &b, &all, r, 2).unwrap();
        assert!(!Arc::ptr_eq(&high, &other_master));
        // The same master and order under another mask is not shared either.
        let masked = cache.terms(
            &other_mask,
            &family,
            &a,
            &one,
            r.min(other_mask.regions.len() - 1),
            2,
        );
        if let Ok(masked) = masked {
            assert!(!Arc::ptr_eq(&high, &masked));
        }
        // Scaleless decisions are keyed by the family and the sector.
        let zero = Integral(vec![0, 0, 1]);
        assert!(cache.scaleless(&family, &Integral(vec![1, 0, 0])).is_ok());
        assert_eq!(
            cache.scaleless(&family, &zero).unwrap(),
            scaleless(&family, &zero).unwrap()
        );
    }

    fn family_with(
        family: &IntegralFamily,
        edit: impl FnOnce(&mut IntegralFamily),
    ) -> IntegralFamily {
        let mut family = family.clone();
        edit(&mut family);
        family
    }

    #[test]
    fn the_byte_budget_evicts_least_recently_used_entries() {
        let family = family(3);
        let shifted = mask(&family, &MassMode::All);
        let reference = RegionCache::default();
        let plan = reference.plan(&family, &shifted).unwrap();
        let integral = Integral(vec![1, 1, 1]);
        let regions = plan.regions.len();
        let expected = (0..regions)
            .map(|r| {
                content(
                    &reference
                        .terms(&plan, &family, &integral, &shifted, r, 2)
                        .unwrap(),
                )
            })
            .collect::<Vec<_>>();
        let all = reference.stats().bytes;

        // Room for the plan and about two expansions at a time.
        let budget = all / 2;
        let bounded = RegionCache::with_budget(budget);
        let small_plan = bounded.plan(&family, &shifted).unwrap();
        for _ in 0..2 {
            for (r, expected) in expected.iter().enumerate() {
                let terms = bounded
                    .terms(&small_plan, &family, &integral, &shifted, r, 2)
                    .unwrap();
                assert_eq!(&content(&terms), expected);
                let stats = bounded.stats();
                assert!(stats.bytes <= budget, "{stats:?}");
                assert!(stats.peak_bytes <= budget, "{stats:?}");
            }
        }
        let stats = bounded.stats();
        assert!(stats.evictions > 0, "{stats:?}");
        assert!(stats.entries < reference.stats().entries, "{stats:?}");

        // The most recently used entry survives; the least recently used
        // one was evicted first.
        let before = bounded.stats();
        bounded
            .terms(&small_plan, &family, &integral, &shifted, regions - 1, 2)
            .unwrap();
        assert_eq!(bounded.stats().hits, before.hits + 1);

        // A value larger than the whole budget is returned but never kept.
        let tiny = RegionCache::with_budget(64);
        let plan = tiny.plan(&family, &shifted).unwrap();
        let again = tiny.plan(&family, &shifted).unwrap();
        assert!(!Arc::ptr_eq(&plan, &again));
        let stats = tiny.stats();
        assert_eq!((stats.entries, stats.bytes), (0, 0));
        assert_eq!(stats.oversized, 2);
        assert_eq!(
            content(
                &tiny
                    .terms(&again, &family, &integral, &shifted, 0, 2)
                    .unwrap()
            ),
            expected[0]
        );
    }

    #[test]
    fn concurrent_and_nested_workers_share_one_value_per_key() {
        use rayon::prelude::*;
        let family = family(3);
        let shifted = mask(&family, &MassMode::All);
        let reference = RegionCache::default();
        let plan = reference.plan(&family, &shifted).unwrap();
        let jobs = basis()
            .into_iter()
            .flat_map(|integral| {
                (0..plan.regions.len()).flat_map(move |r| {
                    let integral = integral.clone();
                    (0..3).map(move |order| (integral.clone(), r, order))
                })
            })
            .collect::<Vec<_>>();
        let expected = jobs
            .iter()
            .map(|(integral, r, order)| {
                content(
                    &reference
                        .terms(&plan, &family, integral, &shifted, *r, *order)
                        .unwrap(),
                )
            })
            .collect::<Vec<_>>();
        for budget in [DEFAULT_REGION_CACHE_BYTES, reference.stats().bytes / 3] {
            let shared = RegionCache::with_budget(budget);
            let outer = rayon::ThreadPoolBuilder::new()
                .num_threads(4)
                .build()
                .unwrap();
            let results = outer.install(|| {
                (0..8)
                    .into_par_iter()
                    .map(|round| {
                        // A nested pool inside a worker, as in recursive
                        // boundary children evaluated within sample workers.
                        let inner = rayon::ThreadPoolBuilder::new()
                            .num_threads(3)
                            .build()
                            .unwrap();
                        inner.install(|| {
                            jobs.par_iter()
                                .enumerate()
                                .map(|(index, (integral, r, order))| {
                                    let index = (index + round * 7) % jobs.len();
                                    let (integral, r, order) = if round % 2 == 0 {
                                        (integral, *r, *order)
                                    } else {
                                        let (i, r, o) = &jobs[index];
                                        (i, *r, *o)
                                    };
                                    let plan = shared.plan(&family, &shifted).unwrap();
                                    shared.powers(&plan, &family, integral, &shifted).unwrap();
                                    let terms = shared
                                        .terms(&plan, &family, integral, &shifted, r, order)
                                        .unwrap();
                                    (integral.clone(), r, order, content(&terms))
                                })
                                .collect::<Vec<_>>()
                        })
                    })
                    .collect::<Vec<_>>()
            });
            for (integral, r, order, content) in results.into_iter().flatten() {
                let index = jobs
                    .iter()
                    .position(|job| job == &(integral.clone(), r, order))
                    .unwrap();
                assert_eq!(content, expected[index]);
            }
            let stats = shared.stats();
            assert!(stats.bytes <= budget, "{stats:?}");
            assert!(stats.hits > 0, "{stats:?}");
        }
    }

    /// The five-loop cube graph: 12 lines with distinct momenta, unit masses,
    /// completed by three irreducible numerators.
    fn five_loop_cube() -> IntegralFamily {
        const LINES: [[i64; 5]; 15] = [
            [-1, -1, 0, 0, -1],
            [1, 0, -1, 0, 1],
            [0, 1, 1, 0, 0],
            [-1, 0, 0, -1, -1],
            [0, -1, 0, 1, 0],
            [1, 0, 0, 0, 0],
            [0, 0, -1, 0, 1],
            [0, 0, 0, -1, -1],
            [0, 1, 0, 0, 0],
            [0, 0, 1, 0, 0],
            [0, 0, 0, 1, 0],
            [0, 0, 0, 0, 1],
            [1, 1, 0, 0, 0],
            [1, 0, 1, 0, 0],
            [0, 0, 1, 1, 0],
        ];
        IntegralFamily {
            name: "region_cache_five_loop_cube".into(),
            loops: (0..5).map(|i| format!("k{i}")).collect(),
            external: vec![],
            external_gram: vec![],
            propagators: LINES
                .iter()
                .enumerate()
                .map(|(i, line)| {
                    let mass = if i < 12 { Atom::one() } else { Atom::new() };
                    Propagator::quadratic(line, &[], mass, &[]).unwrap()
                })
                .collect(),
            physical_propagators: 12,
            epsilon: symbol!("region_cache_tests::eps"),
            dimension: 3,
        }
    }

    #[test]
    fn a_five_loop_family_with_twelve_lines_plans_every_region() {
        // C(12, 5) = 792 routings: the solver's former budget of 10,000
        // candidates allowed 312 at five loops and failed this family.
        let family = five_loop_cube();
        let shifted = mask(&family, &MassMode::All);
        let cache = RegionCache::default();
        let plan = cache.plan(&family, &shifted).unwrap();
        // The flats of the cube's momentum matroid, counted independently.
        assert_eq!(plan.regions.len(), 163);
        assert_eq!(plan.transformed.len(), 163);
        // The integral with every line once: its leading power in every
        // region, as the direct expansion gives it.
        let integral = Integral([vec![1; 12], vec![0; 3]].concat());
        let powers = cache.powers(&plan, &family, &integral, &shifted).unwrap();
        assert_eq!(powers.powers.len(), 163);
        for (r, region) in plan.regions.iter().enumerate().step_by(17) {
            let expansion =
                crate::regions::expand_region(&family, &integral, &shifted, region, 0).unwrap();
            assert_eq!(powers.powers[r], -expansion.eta_power.clone());
        }
    }
}
