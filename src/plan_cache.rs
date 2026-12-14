//! Reusable pre-sample reduction plans.
//!
//! Preparing an auxiliary-mass flow reduces the deformed family several times
//! (the target closure and every round of the differential closure, for the
//! main flow and for each boundary flow). Each reduction runs the sector,
//! symmetry and parametric searches and plans the substitution of the
//! resulting rules. With symbolic epsilon none of this depends on the epsilon
//! samples, the precision or the fit profile, so a validation fit, a restart,
//! a retry or a second fit profile can reuse it.
//!
//! A [`PlanCache`] stores the exact result of every symbolic-epsilon
//! reduction call (rules, residual masters and nonzero conditions) as soon as
//! the call completes, one file per call. An interrupted preparation keeps the
//! reductions that finished. Entries are keyed by the complete reduction
//! problem: the family (propagator coefficients and masses, external Gram
//! matrix, loop and external labels, physical propagator count, dimension and
//! epsilon symbol), the signed target powers, the numerator structure, the
//! auxiliary-mass mode and deformation, the conventions and the engine
//! revision (crate, RustFlow and dependency source digests and the reduction
//! backend identity). The key material is stored in clear and compared in
//! full on every read, not only through its hash.
//!
//! A hit is revalidated before use: payload digest, schema, arity of every
//! integral, coverage of every requested target, an acyclic substitution
//! graph whose leaves are declared residuals, and coefficients free of symbols
//! foreign to the family. Reductions at a numerical epsilon are never cached.
//! An entry that fails any check is either recomputed and replaced
//! ([`PlanCachePolicy::Recompute`], the default) or reported as an error
//! ([`PlanCachePolicy::Strict`]); it is never used.
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

/// What to do with a cache entry that cannot be used.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum PlanCachePolicy {
    /// Count the entry as invalid, recompute the reduction and replace it.
    #[default]
    Recompute,
    /// Fail with [`crate::Error::Cache`] naming the entry and the reason.
    Strict,
}

/// Counters of one [`PlanCache`] and all its clones.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct PlanCacheStatistics {
    /// Reductions served from a validated entry.
    pub hits: usize,
    /// Reductions computed because no entry existed.
    pub misses: usize,
    /// Entries written.
    pub stored: usize,
    /// Entries rejected by validation (corrupt, incompatible or tampered).
    pub invalid: usize,
    /// Reductions passed through uncached: numerical epsilon or cut
    /// families, or a computed plan that did not validate.
    pub bypassed: usize,
    /// Wall time spent reading and validating hits.
    pub hit_ms: u128,
    /// Wall time spent computing misses (and recomputing invalid entries).
    pub compute_ms: u128,
    /// One line per rejected entry: file name and reason.
    pub invalid_reasons: Vec<String>,
}

/// A persistent directory of reduction plans, shared by every clone.
#[derive(Clone, Debug)]
pub struct PlanCache {
    directory: PathBuf,
    policy: PlanCachePolicy,
    statistics: Arc<Mutex<PlanCacheStatistics>>,
}

impl PlanCache {
    pub fn new(directory: impl Into<PathBuf>) -> Self {
        Self {
            directory: directory.into(),
            policy: PlanCachePolicy::default(),
            statistics: Arc::default(),
        }
    }
    pub fn with_policy(mut self, policy: PlanCachePolicy) -> Self {
        self.policy = policy;
        self
    }
    pub fn directory(&self) -> &Path {
        &self.directory
    }
    pub fn policy(&self) -> PlanCachePolicy {
        self.policy
    }
    pub fn statistics(&self) -> PlanCacheStatistics {
        self.statistics
            .lock()
            .map(|s| s.clone())
            .unwrap_or_default()
    }
    /// Count one preparation that ran without the cache because its
    /// reductions are not symbolic-epsilon uncut reductions.
    pub(crate) fn record_bypass(&self) {
        self.update(|s| s.bypassed += 1);
    }
    fn update(&self, f: impl FnOnce(&mut PlanCacheStatistics)) {
        if let Ok(mut s) = self.statistics.lock() {
            f(&mut s);
        }
    }
}

#[cfg(feature = "automatic")]
pub use backend::PlanCachedBackend;

#[cfg(feature = "automatic")]
mod backend {
    use super::*;
    use crate::cache::StoredReduction;
    use crate::reduction::{Reduction, ReductionBackend};
    use crate::{Error, Integral, IntegralFamily, Result, RunContext};
    use serde::{Deserialize, Serialize};
    use serde_json::{Value, json};
    use std::collections::{BTreeMap, BTreeSet};
    use std::io::Write;
    use std::sync::atomic::{AtomicU64, Ordering};
    use std::time::Instant;
    use symbolica::prelude::*;

    /// Schema of the key material and of the entry codec.
    pub(super) const SCHEMA: &str = "rustflow-presample-plan-v1";
    pub(super) const MAGIC: &[u8] = b"RUSTFLOW-PLAN\0\x01";
    static NEXT_FILE: AtomicU64 = AtomicU64::new(0);

    #[derive(Serialize, Deserialize)]
    pub(super) struct PlanEntry {
        pub(super) schema: String,
        pub(super) key: String,
        /// Canonical JSON of the complete key material.
        pub(super) material: String,
        pub(super) rules: usize,
        pub(super) residuals: usize,
        pub(super) digest: String,
        pub(super) payload: Vec<u8>,
    }

    /// A reduction backend that reads and writes symbolic-epsilon reduction
    /// plans in a [`PlanCache`]. Its identity is the wrapped backend's, so
    /// other caches keyed by backend identity are unaffected.
    pub struct PlanCachedBackend<'a> {
        cache: &'a PlanCache,
        backend: &'a dyn ReductionBackend,
        mode: Value,
    }

    impl<'a> PlanCachedBackend<'a> {
        /// `mode` describes everything outside the reduced family that
        /// selected it, at least the auxiliary-mass mode and deformation; it
        /// is part of the key.
        pub fn new(cache: &'a PlanCache, backend: &'a dyn ReductionBackend, mode: Value) -> Self {
            Self {
                cache,
                backend,
                mode,
            }
        }

        /// Key material of one reduction call: the complete problem and the
        /// engine revision, with every Atom in Symbolica's canonical form.
        pub fn material(&self, family: &IntegralFamily, targets: &[Integral]) -> Result<Value> {
            let canonical = |a: &Atom| a.to_canonical_string();
            // The key does not depend on the order or multiplicity of targets.
            let targets = targets
                .iter()
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect::<Vec<_>>();
            let converted = family.convert()?;
            let fingerprint = converted.family.fingerprint();
            let slots = family.propagators.len();
            Ok(json!({
                "schema": SCHEMA,
                "engine": {
                    "crate": env!("CARGO_PKG_VERSION"),
                    "port_source": env!("PORT_SOURCE_DIGEST"),
                    "dependency_source": env!("DEPENDENCY_SOURCE_DIGEST"),
                    "rustred_source": env!("RUSTRED_SOURCE_DIGEST"),
                    "backend": self.backend.identity(),
                },
                "family": {
                    "name": family.name,
                    "loops": family.loops,
                    "external": family.external,
                    "external_gram": family.external_gram.iter()
                        .map(|r| r.iter().map(canonical).collect::<Vec<_>>()).collect::<Vec<_>>(),
                    "propagators": family.propagators.iter().map(|p| json!({
                        "constant": canonical(&p.constant),
                        "scalar_products": p.scalar_products.iter().map(canonical).collect::<Vec<_>>(),
                    })).collect::<Vec<_>>(),
                    "physical_propagators": family.physical_propagators,
                    "fingerprint": fingerprint,
                },
                "targets": targets.iter().map(|t| &t.0).collect::<Vec<_>>(),
                "numerator": {
                    "irreducible_slots": (family.physical_propagators.min(slots)..slots).collect::<Vec<_>>(),
                    "negative_powers": targets.iter().map(|t| t.0.iter().enumerate()
                        .filter(|(_, n)| **n < 0).map(|(i, n)| (i, *n)).collect::<Vec<_>>())
                        .collect::<Vec<_>>(),
                },
                "mode": self.mode,
                "conventions": {
                    "dimension": format!("{} - 2*{}", family.dimension,
                        Atom::var(family.epsilon).to_canonical_string()),
                    "epsilon": "symbolic",
                },
            }))
        }

        fn path(&self, key: &str) -> PathBuf {
            self.cache.directory.join(format!("plan-{key}.bin"))
        }

        /// Read, check and decode an entry. `Ok(None)`: no entry.
        /// `Err(reason)`: an entry exists and must not be used.
        fn read(
            &self,
            key: &str,
            material: &str,
            family: &IntegralFamily,
            targets: &[Integral],
        ) -> std::result::Result<Option<Reduction>, String> {
            let bytes = match std::fs::read(self.path(key)) {
                Ok(b) => b,
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
                Err(e) => return Err(format!("unreadable: {e}")),
            };
            let body = bytes
                .strip_prefix(MAGIC)
                .ok_or("unknown codec (magic header)")?;
            let (entry, consumed): (PlanEntry, usize) =
                bincode::serde::decode_from_slice(body, bincode::config::standard())
                    .map_err(|e| format!("undecodable entry: {e}"))?;
            if consumed != body.len() {
                return Err("trailing data after the entry".into());
            }
            if entry.schema != SCHEMA {
                return Err(format!("schema {} (expected {SCHEMA})", entry.schema));
            }
            if entry.key != key {
                return Err("stored key differs from the file key".into());
            }
            if entry.material != material {
                return Err("stored key material differs from the requested problem".into());
            }
            if entry.digest != blake3::hash(&entry.payload).to_hex().as_str() {
                return Err("payload digest mismatch".into());
            }
            let stored: StoredReduction =
                bincode::serde::decode_from_slice(&entry.payload, bincode::config::standard())
                    .map_err(|e| format!("undecodable payload: {e}"))
                    .and_then(|(s, n)| {
                        if n == entry.payload.len() {
                            Ok(s)
                        } else {
                            Err("trailing payload data".into())
                        }
                    })?;
            let reduction = stored
                .decode()
                .map_err(|e| format!("undecodable coefficients: {e}"))?;
            if reduction.rules.len() != entry.rules || reduction.residuals.len() != entry.residuals
            {
                return Err("rule or residual count differs from the entry summary".into());
            }
            validate(&reduction, family, targets)?;
            Ok(Some(reduction))
        }

        fn write(&self, key: &str, material: String, reduction: &Reduction) -> Result<()> {
            let payload = bincode::serde::encode_to_vec(
                StoredReduction::encode(reduction)?,
                bincode::config::standard(),
            )
            .map_err(|e| Error::Cache(e.to_string()))?;
            let entry = PlanEntry {
                schema: SCHEMA.into(),
                key: key.into(),
                material,
                rules: reduction.rules.len(),
                residuals: reduction.residuals.len(),
                digest: blake3::hash(&payload).to_hex().to_string(),
                payload,
            };
            std::fs::create_dir_all(&self.cache.directory)?;
            // Temporary names carry a random nonce besides the process id and
            // a counter, so processes on different hosts sharing the
            // directory never collide; a collision is retried.
            let (mut file, temporary) = {
                let mut attempt = 0;
                loop {
                    let temporary = self.cache.directory.join(format!(
                        ".plan-{key}.{}.{}.{:016x}.tmp",
                        std::process::id(),
                        NEXT_FILE.fetch_add(1, Ordering::Relaxed),
                        nonce()
                    ));
                    match std::fs::OpenOptions::new()
                        .write(true)
                        .create_new(true)
                        .open(&temporary)
                    {
                        Ok(file) => break (file, temporary),
                        Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists && attempt < 8 => {
                            attempt += 1;
                        }
                        Err(e) => return Err(e.into()),
                    }
                }
            };
            let write = (|| -> Result<()> {
                let mut writer = std::io::BufWriter::new(&mut file);
                writer.write_all(MAGIC)?;
                bincode::serde::encode_into_std_write(
                    &entry,
                    &mut writer,
                    bincode::config::standard(),
                )
                .map_err(|e| Error::Cache(e.to_string()))?;
                writer.flush()?;
                writer.get_ref().sync_all()?;
                std::fs::rename(&temporary, self.path(key))?;
                Ok(())
            })();
            if write.is_err() {
                let _ = std::fs::remove_file(&temporary);
            }
            write
        }
    }

    /// 64 random bits from the standard library's randomly keyed hasher,
    /// mixed with the time and a process-wide counter.
    fn nonce() -> u64 {
        use std::hash::{BuildHasher, Hasher};
        let mut h = std::collections::hash_map::RandomState::new().build_hasher();
        h.write_u64(NEXT_FILE.fetch_add(1, Ordering::Relaxed));
        if let Ok(t) = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH) {
            h.write_u128(t.as_nanos());
        }
        h.finish()
    }

    /// Structural validation of a reduction plan for `targets` in `family`.
    pub(super) fn validate(
        reduction: &Reduction,
        family: &IntegralFamily,
        targets: &[Integral],
    ) -> std::result::Result<(), String> {
        let n = family.propagators.len();
        let residuals = reduction.residuals.iter().collect::<BTreeSet<_>>();
        for i in reduction
            .rules
            .iter()
            .flat_map(|(lhs, rhs)| std::iter::once(lhs).chain(rhs.keys()))
            .chain(&reduction.residuals)
            .chain(targets)
        {
            if i.0.len() != n {
                return Err(format!("integral {:?} does not have {n} indices", i.0));
            }
        }
        for lhs in reduction.rules.keys() {
            if residuals.contains(lhs) {
                return Err(format!("{:?} is both a rule and a residual", lhs.0));
            }
        }
        // Every target resolves through an acyclic substitution graph whose
        // leaves are declared residuals.
        let mut state = BTreeMap::<&Integral, bool>::new(); // false: open, true: done
        for target in targets {
            if !reduction.rules.contains_key(target) && !residuals.contains(target) {
                return Err(format!(
                    "target {:?} is neither reduced nor a residual",
                    target.0
                ));
            }
            let mut stack = vec![(target, false)];
            while let Some((node, leaving)) = stack.pop() {
                if leaving {
                    state.insert(node, true);
                    continue;
                }
                match state.get(node) {
                    Some(true) => continue,
                    Some(false) => return Err(format!("substitution cycle through {:?}", node.0)),
                    None => {}
                }
                match reduction.rules.get(node) {
                    Some(terms) => {
                        state.insert(node, false);
                        stack.push((node, true));
                        for next in terms.keys() {
                            match state.get(next) {
                                Some(false) => {
                                    return Err(format!("substitution cycle through {:?}", next.0));
                                }
                                Some(true) => {}
                                None => stack.push((next, false)),
                            }
                        }
                    }
                    None if residuals.contains(node) => {
                        state.insert(node, true);
                    }
                    None => return Err(format!("undeclared leaf {:?}", node.0)),
                }
            }
        }
        // Coefficients and conditions may only depend on the family's symbols.
        let mut allowed = ahash::HashSet::default();
        allowed.insert(family.epsilon);
        for a in family
            .propagators
            .iter()
            .flat_map(|p| std::iter::once(&p.constant).chain(&p.scalar_products))
            .chain(family.external_gram.iter().flatten())
        {
            allowed.extend(a.as_view().get_all_symbols(true));
            // Exact complex inputs are carried through the reduction by the
            // reserved imaginary-unit parameter (see `family::encode_complex`).
            let mut scalars = BTreeSet::new();
            if crate::family::scalar_symbols(a.as_view(), &mut scalars).is_ok()
                && scalars.contains(&Atom::var(crate::family::imaginary_parameter()))
            {
                allowed.insert(crate::family::imaginary_parameter());
            }
        }
        for a in reduction
            .rules
            .values()
            .flat_map(|terms| terms.values())
            .chain(&reduction.nonzero_conditions)
        {
            if let Some(s) = a
                .as_view()
                .get_all_symbols(true)
                .into_iter()
                .find(|s| !allowed.contains(s))
            {
                return Err(format!("coefficient symbol {s} is foreign to the family"));
            }
        }
        Ok(())
    }

    impl ReductionBackend for PlanCachedBackend<'_> {
        fn identity(&self) -> String {
            self.backend.identity()
        }
        fn reduce_cut(
            &self,
            family: &crate::cuts::CutFamily,
            targets: &[Integral],
            context: &RunContext,
        ) -> Result<Reduction> {
            self.cache.update(|s| s.bypassed += 1);
            self.backend.reduce_cut(family, targets, context)
        }
        fn reduce_cut_at_epsilon(
            &self,
            family: &crate::cuts::CutFamily,
            targets: &[Integral],
            epsilon: &Rational,
            context: &RunContext,
        ) -> Result<Reduction> {
            self.cache.update(|s| s.bypassed += 1);
            self.backend
                .reduce_cut_at_epsilon(family, targets, epsilon, context)
        }
        // A numerical epsilon makes the plan sample dependent: never cached.
        fn reduce_at_epsilon(
            &self,
            family: &IntegralFamily,
            targets: &[Integral],
            epsilon: &Rational,
            context: &RunContext,
        ) -> Result<Reduction> {
            self.cache.update(|s| s.bypassed += 1);
            self.backend
                .reduce_at_epsilon(family, targets, epsilon, context)
        }
        fn reduce(
            &self,
            family: &IntegralFamily,
            targets: &[Integral],
            context: &RunContext,
        ) -> Result<Reduction> {
            context.cancellation.check()?;
            let material = serde_json::to_string(&self.material(family, targets)?)
                .map_err(|e| Error::Cache(e.to_string()))?;
            let key = blake3::hash(material.as_bytes()).to_hex().to_string();
            let started = Instant::now();
            let invalid = match self.read(&key, &material, family, targets) {
                Ok(Some(reduction)) => {
                    let ms = started.elapsed().as_millis();
                    self.cache.update(|s| {
                        s.hits += 1;
                        s.hit_ms += ms;
                    });
                    return Ok(reduction);
                }
                Ok(None) => false,
                Err(reason) => {
                    let line = format!("plan-{key}.bin: {reason}");
                    self.cache.update(|s| {
                        s.invalid += 1;
                        s.invalid_reasons.push(line.clone());
                    });
                    if self.cache.policy == PlanCachePolicy::Strict {
                        return Err(Error::Cache(format!(
                            "unusable reduction plan cache entry {line}"
                        )));
                    }
                    true
                }
            };
            let started = Instant::now();
            let reduction = self.backend.reduce(family, targets, context)?;
            let ms = started.elapsed().as_millis();
            self.cache.update(|s| {
                if !invalid {
                    s.misses += 1;
                }
                s.compute_ms += ms;
            });
            // Only plans that pass the same validation as a hit are stored.
            if validate(&reduction, family, targets).is_ok() {
                self.write(&key, material, &reduction)?;
                self.cache.update(|s| s.stored += 1);
            } else {
                self.cache.update(|s| s.bypassed += 1);
            }
            Ok(reduction)
        }
    }
}

#[cfg(all(test, feature = "automatic"))]
mod tests;
