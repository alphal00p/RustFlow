//! Per-family front-end state reused by every native search of one family.
//!
//! A shared graph build and each of its derivative extensions call the
//! native solver again on the same converted family. Before this cache each
//! call rebuilt the family's [`rustred::solver::SourceSystem`], ran the
//! `2^lines` zero-sector analyzer pass and repeated the symmetry discovery
//! and the sector census (11-23.5 s per call on one core at 12 lines). All
//! of them are deterministic functions of the family (and of the options
//! named in their keys), so a later call reuses them and computes the same
//! values.
//!
//! The cache is owned by the family's entry in the fit's table of shared
//! graphs (`DagEntry`), outlives its search memo, and is cleared with the
//! family's graph when that is evicted. A reduction session without a table
//! keeps one in its session memo. Entries are typed (`Arc<dyn Any>`) and
//! keyed by strings that name every input they depend on; a lookup with
//! another type misses.
//!
//! Helpers still build their own copies of the sources (`copy_sources`):
//! Symbolica polynomials share their variable context, and the helpers'
//! copies keep their reference counts apart from the owning thread's.
use std::any::Any;
use std::sync::{Arc, Mutex};

/// An opaque cached value.
pub(crate) type Opaque = Arc<dyn Any + Send + Sync>;

/// At most this many keyed front-end values are kept; the oldest go first.
/// A family entry needs three (sources, zero census, symmetry bank); a
/// sampled reduction session that meets several families keeps the two most
/// recent ones.
const MAX_ENTRIES: usize = 6;

/// Wall-clock milliseconds of the phases of one native search, for the
/// progress log (A0). Zero where a phase did not run or was cached.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct PhaseTimes {
    /// Building the family's source system (0 when cached).
    pub sources_ms: u128,
    /// The zero-sector analyzer pass (0 when cached).
    pub zero_ms: u128,
    /// Automorphism discovery and sector census (0 when cached).
    pub census_ms: u128,
    /// The bounded seed envelope, if requested.
    pub envelope_ms: u128,
    /// Symmetry and census routes applied to targets.
    pub symmetry_ms: u128,
    /// Parametric preparation and lookups: generic domains and fixed rays.
    pub rays_ms: u128,
    /// Numeric sector-search waves.
    pub sectors_ms: u128,
    /// Back-substitution and frontier pruning between levels.
    pub frontier_ms: u128,
    /// Fixed-ray searches deferred by the lazy-ray rule.
    pub deferred_rays: usize,
    /// Sector-search waves admitted by the memory governor, and the most
    /// elimination rows one search used.
    pub governed_waves: usize,
    pub max_rows: usize,
    /// Searches run as the parallel sector search (`envelope::reduce_sector`).
    pub parallel_sectors: usize,
    /// Whether the front end (sources, zero census, bank) came from the cache.
    pub cached: bool,
}

impl PhaseTimes {
    /// `key=value` pairs for the progress log.
    pub(crate) fn summary(&self) -> String {
        format!(
            "sources_ms={} zero_ms={} census_ms={} envelope_ms={} symmetry_ms={} rays_ms={} sectors_ms={} frontier_ms={} deferred_rays={} governed_waves={} max_rows={} parallel_sectors={}{}",
            self.sources_ms,
            self.zero_ms,
            self.census_ms,
            self.envelope_ms,
            self.symmetry_ms,
            self.rays_ms,
            self.sectors_ms,
            self.frontier_ms,
            self.deferred_rays,
            self.governed_waves,
            self.max_rows,
            self.parallel_sectors,
            if self.cached { " (front end cached)" } else { "" }
        )
    }
}

/// Bytes charged per recorded sector row count (a map entry).
const ROW_ENTRY_BYTES: usize = 48;

/// The reusable state of one family's native searches.
///
/// Its bytes ([`Self::bytes`]: the estimates its values were inserted with,
/// plus the row counts) are charged to the fit's table of graphs with the
/// family's search memo, and the whole cache is cleared when that memo is
/// shed or the family's graph is evicted.
#[derive(Default)]
pub(crate) struct FamilyCache {
    /// Key, value and the bytes it was estimated to hold.
    front: Mutex<Vec<(String, Opaque, usize)>>,
    /// An opaque slot for an incremental bounded envelope (its echelon kept
    /// across derivative rounds). Cleared with the rest of the cache.
    envelope: Mutex<Option<Opaque>>,
    /// The phase times of the latest search of this family.
    last: Mutex<Option<PhaseTimes>>,
    /// The most elimination rows a numeric search of each sector (bit mask)
    /// needed so far, which sizes the governor's estimate of a later wave.
    rows: Mutex<std::collections::BTreeMap<u64, usize>>,
}

impl FamilyCache {
    /// The value cached under `key`, if it has type `T`.
    pub(crate) fn get<T: Any + Send + Sync>(&self, key: &str) -> Option<Arc<T>> {
        let front = self.front.lock().ok()?;
        front
            .iter()
            .find(|(k, _, _)| k == key)
            .and_then(|(_, value, _)| value.clone().downcast::<T>().ok())
    }

    /// Cache `value` under `key` (replacing an earlier value of that key),
    /// estimated to hold `bytes`.
    pub(crate) fn insert<T: Any + Send + Sync>(&self, key: String, value: Arc<T>, bytes: usize) {
        let Ok(mut front) = self.front.lock() else {
            return;
        };
        front.retain(|(k, _, _)| *k != key);
        if front.len() >= MAX_ENTRIES {
            front.remove(0);
        }
        front.push((key, value, bytes));
    }

    /// The value under `key`, computed by `make` (outside the lock) with its
    /// estimated bytes and cached if it is missing. `make` returning `None`
    /// caches nothing.
    pub(crate) fn get_or_try<T: Any + Send + Sync, E>(
        &self,
        key: &str,
        make: impl FnOnce() -> Result<Option<(Arc<T>, usize)>, E>,
    ) -> Result<(Option<Arc<T>>, bool), E> {
        if let Some(value) = self.get::<T>(key) {
            return Ok((Some(value), true));
        }
        let made = make()?;
        if let Some((value, bytes)) = &made {
            self.insert(key.to_owned(), value.clone(), *bytes);
        }
        Ok((made.map(|(value, _)| value), false))
    }

    /// The bytes the cache holds: its values' estimates and the row counts.
    /// The envelope slot is charged by its user.
    pub(crate) fn bytes(&self) -> usize {
        let front = self
            .front
            .lock()
            .map_or(0, |front| front.iter().map(|(k, _, bytes)| k.len() + bytes).sum());
        let rows = self.rows.lock().map_or(0, |rows| rows.len() * ROW_ENTRY_BYTES);
        front + rows
    }

    /// The slot an incremental envelope keeps its state in.
    #[allow(dead_code)]
    pub(crate) fn envelope_state(&self) -> &Mutex<Option<Opaque>> {
        &self.envelope
    }

    /// Record the phase times of a finished search.
    pub(crate) fn record(&self, times: PhaseTimes) {
        if let Ok(mut last) = self.last.lock() {
            *last = Some(times);
        }
    }

    /// The phase times of the latest search, taken.
    pub(crate) fn take_times(&self) -> Option<PhaseTimes> {
        self.last.lock().ok()?.take()
    }

    /// Record that a numeric search of `sector` (bit mask) used `rows` rows.
    pub(crate) fn record_rows(&self, sector: u64, rows: usize) {
        if let Ok(mut known) = self.rows.lock() {
            let entry = known.entry(sector).or_default();
            *entry = (*entry).max(rows);
        }
    }

    /// The most rows a numeric search of `sector` used so far.
    pub(crate) fn rows_of(&self, sector: u64) -> Option<usize> {
        self.rows.lock().ok()?.get(&sector).copied()
    }

    /// Drop every cached value, the envelope state, the recorded row counts
    /// and the latest phase times.
    pub(crate) fn clear(&self) {
        if let Ok(mut front) = self.front.lock() {
            front.clear();
        }
        if let Ok(mut envelope) = self.envelope.lock() {
            *envelope = None;
        }
        if let Ok(mut rows) = self.rows.lock() {
            rows.clear();
        }
        if let Ok(mut last) = self.last.lock() {
            *last = None;
        }
    }

    /// Number of cached front-end values.
    #[allow(dead_code)]
    pub(crate) fn len(&self) -> usize {
        self.front.lock().map_or(0, |front| front.len())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn typed_entries_hit_only_with_their_type_and_key() {
        let cache = FamilyCache::default();
        cache.insert("a".into(), Arc::new(7usize), 100);
        assert_eq!(cache.get::<usize>("a").as_deref(), Some(&7));
        assert!(cache.get::<u32>("a").is_none());
        assert!(cache.get::<usize>("b").is_none());
        let (value, hit) = cache
            .get_or_try::<usize, ()>("b", || Ok(Some((Arc::new(3), 1000))))
            .unwrap();
        assert_eq!((value.as_deref(), hit), (Some(&3), false));
        let (value, hit) = cache
            .get_or_try::<usize, ()>("b", || panic!("cached"))
            .unwrap();
        assert_eq!((value.as_deref(), hit), (Some(&3), true));
        *cache.envelope_state().lock().unwrap() = Some(Arc::new(1u8));
        cache.record_rows(0b101, 7);
        cache.record(PhaseTimes::default());
        assert_eq!(cache.bytes(), 1 + 100 + 1 + 1000 + ROW_ENTRY_BYTES);
        cache.clear();
        assert_eq!(cache.len(), 0);
        assert_eq!(cache.bytes(), 0);
        assert!(cache.envelope_state().lock().unwrap().is_none());
        assert!(cache.rows_of(0b101).is_none());
        assert!(cache.take_times().is_none());
    }

    #[test]
    fn the_oldest_entries_go_first() {
        let cache = FamilyCache::default();
        for i in 0..MAX_ENTRIES + 2 {
            cache.insert(format!("{i}"), Arc::new(i), 0);
        }
        assert_eq!(cache.len(), MAX_ENTRIES);
        assert!(cache.get::<usize>("0").is_none());
        assert!(cache.get::<usize>("1").is_none());
        assert!(cache.get::<usize>(&format!("{}", MAX_ENTRIES + 1)).is_some());
    }
}
