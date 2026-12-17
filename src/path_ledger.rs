//! Counts of the numerical paths a fit takes, for its progress log.
//!
//! The solver has fast paths (fixed-width Taylor kernels, the recurrence
//! certificate, predicted step proposals, streamed and retained Frobenius
//! bases) that decline to their general counterparts on inputs outside
//! their bounds, and checks of different strength (an infinity start held to
//! the requested digits plus eight against a nearer match held to the
//! transport tolerance). Each decision point counts which way it went. A fit
//! opens a [`PathLedger`] and reports one line with the counts made while it
//! ran, so a receipt shows how often each fast path was taken, how often it
//! fell back and why, and which check certified the infinity starts.
//!
//! The counters only observe: no value, branch or order of the solver
//! depends on them. They are process-wide relaxed atomics, like the
//! allocator's trims: fits that share a process and run at the same time are
//! each credited with the other's counts, so the line is exact for one fit at
//! a time, as the production driver runs them.
use std::sync::atomic::{AtomicU64, Ordering};

/// A counted decision.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Path {
    /// A Taylor recurrence of an ordinary chart in fixed-width arithmetic.
    TaylorFixed,
    /// ... in MPFR, the working width outside 2 to 16 limbs.
    TaylorMpfrWidth,
    /// ... in MPFR, a value outside the fixed kernel's range.
    TaylorMpfrRange,
    /// A Taylor polynomial or derivative summed in fixed-width arithmetic.
    HornerFixed,
    /// ... in MPFR.
    HornerMpfr,
    /// A chart's residual certified by the recurrence certificate.
    CertificateRecurrence,
    /// ... by the complete rational residual chart, the certificate declined.
    CertificateResidualChart,
    /// A chart whose first proposal came from the step prediction.
    PredictedProposal,
    /// A chart whose first trial was accepted.
    FirstTrialAccepted,
    /// A rejected trial (each halves the step).
    RejectedTrial,
    /// A full Frobenius basis evaluated and held.
    BasisFull,
    /// A Frobenius basis streamed to its consumers.
    BasisStreamed,
    /// A stream declined (transformation not evaluable): the full basis.
    BasisStreamDeclined,
    /// A boundary plan or match read from a retained infinity basis.
    BasisRetained,
    /// A retained read that missed a coefficient: the full basis instead.
    BasisRetainedMissed,
    /// Fixed-width real lanes of a streamed basis (points and defects).
    LaneFixed,
    /// ... in MPFR, the working width above the lanes' width.
    LaneMpfr,
    /// An auxiliary-mass solution started from the outer infinity start,
    /// whose series is checked to the requested digits plus eight there.
    InfinityOuterStart,
    /// ... from a nearer match, checked to the full transport tolerance.
    InfinityNearerMatch,
    /// A boundary plan of a recursive boundary.
    RegionPlan,
    /// A boundary match repeated on a basis at more bits.
    BoundaryRefinedMatch,
    /// A rank decision (boundary plan or constraint solve) whose largest
    /// entry passed the absolute tolerance but not the rounding its
    /// elimination could leave: the entry was taken as zero.
    RankAtRoundingNoise,
    /// A Feynman-parameter integral (a vacuum integral of one massive line in
    /// a recursive boundary) whose two endpoint limits were projected.
    FeynmanParameterIntegral,
    /// ... repeated with more guard digits for an ambiguous endpoint bucket.
    FeynmanParameterRetry,
    /// A Feynman-parameter differential system reduced (or read from the
    /// reduction cache) for the fit's evaluator.
    FeynmanParameterSystem,
    /// ... requested while another worker was reducing it: the request
    /// waited for that reduction instead of repeating it.
    FeynmanParameterSystemWait,
    /// An ordinary evaluation repeated with more arithmetic digits.
    EvaluationRetry,
    /// An ambiguous divergent endpoint bucket resolved as a numerical zero.
    DivergenceZero,
    /// ... repeated at higher precision.
    DivergenceRetry,
    /// ... rejected.
    DivergenceReject,
    /// A divergent bucket of a sealed projection (no precision retry):
    /// always an accuracy failure.
    DivergenceSealed,
    /// A definite divergent endpoint bucket far below its weights at the
    /// largest constant, repeated at more working digits with unchanged
    /// endpoint thresholds.
    DivergenceWorkingRetry,
}

const PATHS: usize = Path::DivergenceWorkingRetry as usize + 1;

#[allow(clippy::declare_interior_mutable_const)]
const ZERO: AtomicU64 = AtomicU64::new(0);
static COUNTS: [AtomicU64; PATHS] = [ZERO; PATHS];
/// The most regions of one family's boundary plan, and its routing
/// candidates (routings times hard/soft assignments), since start.
static MAX_REGIONS: AtomicU64 = AtomicU64::new(0);
static MAX_REGION_CANDIDATES: AtomicU64 = AtomicU64::new(0);

/// Count one decision.
#[inline]
pub(crate) fn count(path: Path) {
    COUNTS[path as usize].fetch_add(1, Ordering::Relaxed);
}

/// Count a region enumeration of `regions` regions from `candidates`
/// routing candidates.
pub(crate) fn regions(regions: usize, candidates: u128) {
    MAX_REGIONS.fetch_max(regions as u64, Ordering::Relaxed);
    MAX_REGION_CANDIDATES.fetch_max(
        u64::try_from(candidates).unwrap_or(u64::MAX),
        Ordering::Relaxed,
    );
}

fn snapshot() -> [u64; PATHS] {
    std::array::from_fn(|i| COUNTS[i].load(Ordering::Relaxed))
}

/// The counts made while it is open.
pub(crate) struct PathLedger {
    start: [u64; PATHS],
}

impl PathLedger {
    pub(crate) fn open() -> Self {
        Self { start: snapshot() }
    }

    /// The count of `path` since the ledger opened.
    pub(crate) fn get(&self, path: Path) -> u64 {
        COUNTS[path as usize]
            .load(Ordering::Relaxed)
            .saturating_sub(self.start[path as usize])
    }

    /// One line for the fit's progress log, if anything was counted.
    pub(crate) fn report(&self) -> Option<String> {
        use Path::*;
        let c = |path| self.get(path);
        let now = snapshot();
        if now.iter().zip(&self.start).all(|(a, b)| a == b) {
            return None;
        }
        Some(format!(
            "numerical paths: Taylor recurrences {} fixed-width, {} MPFR ({} width, {} range); \
             sums {} fixed-width, {} MPFR; chart residuals {} by the recurrence certificate, {} by the rational residual chart; \
             {} predicted proposals, {} first trials accepted, {} trials rejected; \
             Frobenius bases {} full, {} streamed, {} streams declined, {} retained reads, {} retained misses; \
             stream lanes {} fixed-width, {} MPFR; \
             infinity starts {} outer (checked to digits+8), {} nearer (checked to the transport tolerance); \
             {} region plans (at most {} regions from {} routing candidates), {} refined boundary matches, {} pivots at rounding noise; \
             {} Feynman-parameter integrals ({} repeated with more guard digits; {} systems reduced, {} waits for a system in reduction); \
             {} evaluation precision retries; ambiguous endpoint buckets {} zero, {} retried, {} rejected, {} sealed failures; \
             {} suppressed definite buckets repeated at more working digits",
            c(TaylorFixed),
            c(TaylorMpfrWidth) + c(TaylorMpfrRange),
            c(TaylorMpfrWidth),
            c(TaylorMpfrRange),
            c(HornerFixed),
            c(HornerMpfr),
            c(CertificateRecurrence),
            c(CertificateResidualChart),
            c(PredictedProposal),
            c(FirstTrialAccepted),
            c(RejectedTrial),
            c(BasisFull),
            c(BasisStreamed),
            c(BasisStreamDeclined),
            c(BasisRetained),
            c(BasisRetainedMissed),
            c(LaneFixed),
            c(LaneMpfr),
            c(InfinityOuterStart),
            c(InfinityNearerMatch),
            c(RegionPlan),
            MAX_REGIONS.load(Ordering::Relaxed),
            MAX_REGION_CANDIDATES.load(Ordering::Relaxed),
            c(BoundaryRefinedMatch),
            c(RankAtRoundingNoise),
            c(FeynmanParameterIntegral),
            c(FeynmanParameterRetry),
            c(FeynmanParameterSystem),
            c(FeynmanParameterSystemWait),
            c(EvaluationRetry),
            c(DivergenceZero),
            c(DivergenceRetry),
            c(DivergenceReject),
            c(DivergenceSealed),
            c(DivergenceWorkingRetry),
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_ledger_reports_the_counts_made_while_it_is_open() {
        let before = PathLedger::open();
        count(Path::InfinityOuterStart);
        let ledger = PathLedger::open();
        // Other tests of the process may count concurrently: only lower
        // bounds hold.
        count(Path::InfinityOuterStart);
        count(Path::InfinityNearerMatch);
        count(Path::InfinityNearerMatch);
        assert!(ledger.get(Path::InfinityOuterStart) >= 1);
        assert!(ledger.get(Path::InfinityNearerMatch) >= 2);
        assert!(before.get(Path::InfinityOuterStart) >= 2);
        let line = ledger.report().unwrap();
        assert!(line.starts_with("numerical paths: "), "{line}");
        assert!(line.contains("nearer (checked to the transport tolerance)"), "{line}");
    }
}
