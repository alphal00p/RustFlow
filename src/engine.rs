//! Preparation, auxiliary-mass flow, and independent epsilon-fit refinement.
use crate::boundary::BoundaryProvider;
use crate::reduction::{ReducedSystem, differential_system};
use crate::*;
use rayon::prelude::*;
use std::collections::BTreeMap;
use symbolica::prelude::*;

mod endpoint_match;
mod euclidean;
#[cfg(test)]
mod first_attempt_review_tests;
mod frobenius_cache;
mod infinity_match;
pub(crate) use infinity_match::match_radius_order;
mod streamed_bases;
#[cfg(test)]
mod sampled_infinity_tests;
#[cfg(test)]
mod room_tests;
pub(crate) mod sampled_recovery;
use sampled_recovery::{RecoveryGrid, SampleRetry};
mod fit_design;
pub use fit_design::first_fit_batch;
pub(crate) use fit_design::{FitGrid, GridSlot, fit_sample_grids};
mod supplied;
mod transport_profile;
pub(crate) use transport_profile::LOCAL_PRECISION_RETRIES;
mod divergent_guard;
pub use supplied::SuppliedAuxiliarySystem;
mod spectral;
use spectral::{SpectralArmValues, SpectralRequest};
pub use spectral::{SpectralExpansion, SpectralSample};

/// What a repeated evaluation concluded about an ambiguous divergent
/// bucket ([`frobenius::Divergence::ambiguous`]).
#[derive(Debug, PartialEq, Eq)]
enum Resolution {
    /// It shrank with the added precision like rounding: a numerical zero.
    Zero,
    /// Repeat at higher precision.
    Retry,
    /// Repeat at this many more working digits, keeping the endpoint
    /// thresholds of the first attempt that asked for it
    /// ([`Ambiguity::resolve`], [`Ambiguity::resolve_definite`]).
    Working(u32),
    /// It persisted, or no retry remains: a divergence that cannot be shown
    /// to vanish.
    Reject,
}

/// Ambiguous divergent buckets seen by the precision retries of one
/// ordinary evaluation, by target and bucket: their `log10` norms and the
/// transport precision they were seen at.
///
/// It also holds the retries at more working digits that a suppressed
/// definite bucket ([`Ambiguity::resolve_definite`], a first one and a
/// follow-up), or an ambiguous one that persisted at more arithmetic digits
/// ([`Ambiguity::resolve`], one), may ask for, and the endpoint thresholds
/// those retries keep.
#[derive(Default)]
pub(crate) struct Ambiguity {
    /// Whether a failure of this attempt is retried at higher precision.
    pub(crate) retry: std::cell::Cell<bool>,
    /// Whether a suppressed bucket may ask for a retry at more working
    /// digits. Only a caller whose retry loop applies
    /// [`Ambiguity::take_working_digits`] and keeps
    /// [`Ambiguity::thresholds`] sets it (the ordinary evaluation); every
    /// other projection keeps definite buckets final.
    pub(crate) working: std::cell::Cell<bool>,
    /// Extra working digits the last resolution asked for.
    working_digits: std::cell::Cell<Option<u32>>,
    /// Retries at more working digits taken, at most
    /// [`transport_profile::WORKING_RETRIES`] per evaluation: the first, and
    /// one follow-up of a definite bucket sized from the fall the first
    /// measured.
    working_retries: std::cell::Cell<u32>,
    /// The working digits (`digits + guard_digits`) of the attempt being
    /// resolved, which the retry loop sets before each attempt.
    attempt_working: std::cell::Cell<u32>,
    /// The endpoint thresholds (accuracy bits and check digits) of the
    /// attempt whose bucket asked for more working digits.
    thresholds: std::cell::Cell<Option<(u32, u32)>>,
    /// The check digits of the precision-limited boundary match whose
    /// attempt took the retry at more working digits
    /// (`recursive::match_shortfall`): the retry's boundary match is judged
    /// at them, not at the more its working digits plan.
    match_digits: std::cell::Cell<Option<u32>>,
    seen: std::cell::RefCell<Vec<Seen>>,
}

/// A bucket an [`Ambiguity`] has decided on: its target, power and log
/// power, its amplitude digits, its excess over the allowed noise when it
/// was definite, the transport bits and the working digits of the attempt
/// that saw it.
#[derive(Clone)]
struct Seen {
    target: usize,
    bucket: (Rational, usize),
    amplitude: f64,
    excess: Option<f64>,
    bits: u32,
    working: u32,
}

impl Ambiguity {
    /// Decide a definite bucket of `target` at `bits` of transport
    /// precision: above what noise at the tolerance in every constant could
    /// leave (`frobenius::Divergence::ambiguous` is false) and cancelled
    /// through fewer than [`transport_profile::PRECISION_LIMITED_CANCELLATION_DIGITS`]
    /// among its terms.
    ///
    /// Such a bucket is a genuine divergence, unless it is suppressed: at
    /// least as many digits below its weights at the largest constant
    /// (`frobenius::Divergence::suppressed_digits`), so its constants
    /// cancelled in their match. An analytically zero constant matched from
    /// transported values is only as accurate as the transport, checked at
    /// `digits + guard_digits - 10` digits relative to the solution and
    /// amplified by the match, whatever the arithmetic precision; the
    /// projection's own uncertainty (the working precision's rounding and
    /// the truncation change) and its allowed noise (the tolerance on every
    /// constant) do not cover that amplification. A suppressed bucket asks
    /// once for a retry at more working digits, which tightens every
    /// accuracy target that feeds the constants, while the projection keeps
    /// the thresholds of this attempt ([`Ambiguity::thresholds`]).
    ///
    /// A bucket at least [`transport_profile::NEGLIGIBLE_BUCKET_DIGITS`]
    /// below the projection's scale (`max(scale, 1)`,
    /// `frobenius::Divergence::scale_digits`) asks for the same retry
    /// however far below its weights it is: it is far below anything the
    /// finite part can show, so the retry costs no more than the sample
    /// retry it replaces, and the bucket is still judged as strictly. On
    /// D2603 (epsilon = 3/100000) a power-(-1), log-0 bucket of 2.38e-527,
    /// against an allowed 5.11e-594, lay only 3.3 digits below its weights
    /// and was rejected, and the whole sample was recomputed at a higher
    /// profile.
    ///
    /// The first retry adds [`working_digits_over`] the bucket's excess over
    /// the allowed noise.
    ///
    /// The bucket is recorded like an ambiguous one. If the retry leaves it
    /// at or below the same allowed noise, [`Ambiguity::resolve`] decides
    /// it: a numerical zero only if it fell by at least half the added
    /// digits. If it is still above the allowed noise, it asks once more, a
    /// follow-up sized from the falls the retry measured ([`follow_up_digits`]),
    /// where it closed on its allowed noise, fell by more than half the
    /// added digits, a retry remains and the follow-up stays within
    /// [`transport_profile::MAXIMUM_WORKING_RETRY_DIGITS`]; a bucket that
    /// fell slower could never pass the numerical-zero rule, nor one whose
    /// allowed noise fell as fast as it, and is rejected at once. It is also rejected after the follow-up, when it was seen
    /// before at lower precision but not at the attempt before a retry at
    /// more working digits, and when no retry remains: no bucket above the
    /// allowed noise is ever accepted.
    fn resolve_definite(
        &self,
        target: usize,
        divergence: &frobenius::Divergence,
        bits: u32,
    ) -> Resolution {
        let mut seen = self.seen.borrow_mut();
        let earlier = seen
            .iter()
            .rev()
            .find(|s| s.target == target && s.bucket == divergence.bucket && s.bits < bits)
            .cloned();
        let suppressed = divergence.suppressed_digits
            >= transport_profile::PRECISION_LIMITED_CANCELLATION_DIGITS;
        if !self.working.get() || !self.retry.get() || !(suppressed || negligible(divergence)) {
            return Resolution::Reject;
        }
        let taken = self.working_retries.get();
        let digits = match earlier {
            None if taken == 0 => working_retry_digits(divergence),
            Some(before) if taken > 0 && taken < transport_profile::WORKING_RETRIES => {
                match follow_up_digits(
                    &before,
                    divergence.amplitude_digits,
                    divergence.excess_digits,
                    self.attempt_working.get(),
                ) {
                    Some(digits) => digits,
                    None => return Resolution::Reject,
                }
            }
            _ => return Resolution::Reject,
        };
        seen.push(Seen {
            target,
            bucket: divergence.bucket.clone(),
            amplitude: divergence.amplitude_digits,
            excess: Some(divergence.excess_digits),
            bits,
            working: self.attempt_working.get(),
        });
        Resolution::Working(digits)
    }

    /// The extra working digits the last resolution asked for, once.
    fn take_working_digits(&self) -> Option<u32> {
        self.working_digits.take()
    }

    /// Count a retry at more working digits taken and keep the endpoint
    /// thresholds of `options`, the first attempt that asked for one.
    fn take_working_retry(&self, options: &FlowOptions) -> Result<()> {
        self.working_retries.set(self.working_retries.get() + 1);
        if self.thresholds.get().is_none() {
            self.thresholds.set(Some((
                transport_profile::working_precision(options)?.bits,
                transport_profile::endpoint_check_digits(options)?,
            )));
        }
        Ok(())
    }

    /// The endpoint thresholds a retry at more working digits keeps.
    fn thresholds(&self) -> Option<(u32, u32)> {
        self.thresholds.get()
    }

    /// The check digits a retry at more working digits for a
    /// precision-limited boundary match keeps for that match.
    fn match_digits(&self) -> Option<u32> {
        self.match_digits.get()
    }

    /// Whether a retry at more working digits was taken.
    fn working_taken(&self) -> bool {
        self.working_retries.get() > 0
    }

    fn record(&self, seen: &mut Vec<Seen>, target: usize, divergence: &frobenius::Divergence, bits: u32) {
        seen.push(Seen {
            target,
            bucket: divergence.bucket.clone(),
            amplitude: divergence.amplitude_digits,
            excess: (!divergence.ambiguous).then_some(divergence.excess_digits),
            bits,
            working: self.attempt_working.get(),
        });
    }

    /// Decide an ambiguous bucket of `target` at `bits` of transport
    /// precision. First seen, it is retried at higher precision while a
    /// retry remains. Seen before at lower precision, it is a numerical zero
    /// if its norm fell by at least half the added decimal digits (and at
    /// least one), and rejected if it stayed within a factor of ten.
    ///
    /// First seen, a suppressed bucket (at least
    /// [`transport_profile::PRECISION_LIMITED_CANCELLATION_DIGITS`] below its
    /// weights at the largest constant) takes the retry at more working
    /// digits at once, where it is still open, rather than one at more
    /// arithmetic digits: its constants were matched from transported
    /// values, whose accuracy the working digits set, and the working retry
    /// raises the arithmetic precision by as many digits, so rounding falls
    /// with it too. It is then decided by the same rule. On D2603 every one
    /// of the 27 arithmetic retries of its 9-master flow's suppressed bucket
    /// (88 to 112 more arithmetic digits) left it where it was and was
    /// followed by the working retry that resolved it.
    ///
    /// A bucket that stayed within a factor of ten at more arithmetic digits
    /// is not their rounding. An analytically zero constant matched from
    /// transported values falls with the working digits instead (see
    /// [`Ambiguity::resolve_definite`]), so where the retry at more working
    /// digits is still open, the bucket is suppressed and a retry remains, it
    /// asks for that retry rather than being rejected. The retry keeps this
    /// attempt's thresholds; the bucket is then decided by the same rule
    /// against the norm it persisted at, and rejected if it persists again.
    /// On D2603 (17 masters, 9 for epsilon = 1/50000) such buckets of
    /// 1.35e-67 against an allowed 1.92e-63 persisted at 36 more arithmetic
    /// digits, and the whole sample was recomputed at a higher profile. The
    /// retry adds [`transport_profile::AMBIGUOUS_WORKING_DIGITS`].
    ///
    /// The retry is sized by the bucket's excess over its own uncertainty,
    /// which on the ordinary path is floored at the working precision. A
    /// bucket whose first attempt was dominated by arithmetic rounding `e`
    /// digits above that floor can therefore be resolved as zero while a
    /// persistent residue up to about `e/2 - 4` digits above the floor
    /// remains. Such a residue is still at least ten digits below the check
    /// ceiling and far below the requested accuracy.
    fn resolve(&self, target: usize, divergence: &frobenius::Divergence, bits: u32) -> Resolution {
        let mut seen = self.seen.borrow_mut();
        let amplitude = divergence.amplitude_digits;
        let earlier = seen
            .iter()
            .rev()
            .find(|s| s.target == target && s.bucket == divergence.bucket && s.bits < bits)
            .map(|s| (s.amplitude, s.bits));
        if let Some((before, at)) = earlier {
            let added = f64::from(bits - at) * std::f64::consts::LOG10_2;
            if amplitude <= before - (added / 2.0).max(1.0) {
                return Resolution::Zero;
            }
            if amplitude >= before - 1.0 {
                if self.working.get()
                    && self.retry.get()
                    && !self.working_taken()
                    && divergence.suppressed_digits
                        >= transport_profile::PRECISION_LIMITED_CANCELLATION_DIGITS
                {
                    self.record(&mut seen, target, divergence, bits);
                    return Resolution::Working(working_retry_digits(divergence));
                }
                return Resolution::Reject;
            }
        }
        if !self.retry.get() {
            return Resolution::Reject;
        }
        self.record(&mut seen, target, divergence, bits);
        if earlier.is_none()
            && self.working.get()
            && !self.working_taken()
            && divergence.suppressed_digits
                >= transport_profile::PRECISION_LIMITED_CANCELLATION_DIGITS
        {
            return Resolution::Working(working_retry_digits(divergence));
        }
        Resolution::Retry
    }
}

/// Decide every divergent bucket of every projected target limit before
/// accepting the finite parts. A definite accuracy failure on any bucket
/// takes precedence over a precision retry, and every target's ambiguous
/// buckets are resolved in the same pass so multi-target ambiguities share
/// one retry.
pub(crate) fn resolve_projected_limits(
    limits: Vec<frobenius::ProjectedLimit>,
    p: Precision,
    transport_bits: u32,
    ambiguity: Option<&Ambiguity>,
) -> Result<Vec<ComplexFloat>> {
    let mut values = Vec::with_capacity(limits.len());
    let mut reject: Option<String> = None;
    let mut retry: Option<(u32, String)> = None;
    let mut working: Option<(u32, String)> = None;
    let mut record_retry = |divergence: &frobenius::Divergence| {
        let minimum_bits = transport_bits.saturating_add(transport_profile::bits_for_digits(
            divergence.excess_digits + 8.0,
        ));
        match &mut retry {
            Some((bits, context)) => {
                if minimum_bits > *bits {
                    *bits = minimum_bits;
                    *context = divergence.message.clone();
                }
            }
            None => retry = Some((minimum_bits, divergence.message.clone())),
        }
    };
    for (target, limit) in limits.into_iter().enumerate() {
        for divergence in &limit.divergences {
            if divergence.ambiguous {
                // Neither cancelled nor within the constants' own
                // uncertainty, yet within what imprecise constants could
                // leave: repeat at higher precision, where a numerical
                // zero shrinks and a genuine pole persists.
                match ambiguity.map_or(Resolution::Reject, |a| {
                    a.resolve(target, divergence, transport_bits)
                }) {
                    Resolution::Zero => {
                        crate::path_ledger::count(crate::path_ledger::Path::DivergenceZero);
                    }
                    Resolution::Retry => {
                        crate::path_ledger::count(crate::path_ledger::Path::DivergenceRetry);
                        record_retry(divergence)
                    }
                    Resolution::Working(digits) => {
                        // Persisted at more arithmetic digits: once more at
                        // more working digits, with this attempt's thresholds.
                        crate::path_ledger::count(
                            crate::path_ledger::Path::DivergenceWorkingRetry,
                        );
                        if working.as_ref().is_none_or(|(d, _)| digits > *d) {
                            working = Some((digits, working_retry_context(divergence)));
                        }
                    }
                    Resolution::Reject => {
                        crate::path_ledger::count(crate::path_ledger::Path::DivergenceReject);
                        reject.get_or_insert_with(|| {
                            format!(
                                "{} (persists at {} bits, or no precision retry remains)",
                                divergence.message, transport_bits
                            )
                        });
                    }
                }
            } else if divergence.cancelled_digits
                >= transport_profile::PRECISION_LIMITED_CANCELLATION_DIGITS
            {
                // Terms that cancelled through many digits and still miss
                // the tolerance carry rounding, not a physical divergence:
                // ask for more digits at the same tolerance.
                record_retry(divergence);
            } else {
                match ambiguity.map_or(Resolution::Reject, |a| {
                    a.resolve_definite(target, divergence, transport_bits)
                }) {
                    Resolution::Working(digits) => {
                        // Suppressed far below its weights at the largest
                        // constant, or negligible: at more working digits,
                        // with the first attempt's thresholds.
                        crate::path_ledger::count(
                            crate::path_ledger::Path::DivergenceWorkingRetry,
                        );
                        if working.as_ref().is_none_or(|(d, _)| digits > *d) {
                            working = Some((digits, working_retry_context(divergence)));
                        }
                    }
                    _ => {
                        // Too little cancellation for rounding, or still
                        // above the allowed noise after more working
                        // digits: a genuine divergence of the target,
                        // never a finite part.
                        reject.get_or_insert_with(|| {
                            if ambiguity.is_some_and(Ambiguity::working_taken) {
                                format!(
                                    "{} (persists at {} bits after a retry at more working digits)",
                                    divergence.message, transport_bits
                                )
                            } else {
                                divergence.message.clone()
                            }
                        });
                    }
                }
            }
        }
        // Return values at the evaluation precision.
        values.push(p.round(&limit.value));
    }
    if let Some(message) = reject {
        return Err(Error::Accuracy(message));
    }
    if let (Some((digits, context)), Some(ambiguity)) = (working, ambiguity) {
        // The retry also gives any arithmetic precision another bucket asked
        // for; with none, the added working digits raise it.
        ambiguity.working_digits.set(Some(digits));
        return Err(Error::InsufficientPrecision {
            minimum_bits: retry.map_or(transport_bits, |(bits, _)| bits),
            context,
        });
    }
    if let Some((minimum_bits, context)) = retry {
        return Err(Error::InsufficientPrecision {
            minimum_bits,
            context,
        });
    }
    Ok(values)
}

/// The endpoint thresholds of an ordinary evaluation at `options`: the
/// accuracy floor of its divergent buckets (the bits of its working
/// precision) and its endpoint check digits; or, on a retry at more working
/// digits, those of the attempt that asked for it ([`Ambiguity::thresholds`]),
/// so the retry is judged by exactly the same tolerance, ceiling, allowed
/// noise and accuracy floor.
fn endpoint_thresholds(options: &FlowOptions, ambiguity: Option<&Ambiguity>) -> Result<(u32, u32)> {
    if let Some(kept) = ambiguity.and_then(Ambiguity::thresholds) {
        return Ok(kept);
    }
    Ok((
        transport_profile::working_precision(options)?.bits,
        transport_profile::endpoint_check_digits(options)?,
    ))
}

/// Run `attempt` at `options`, and repeat it after a precision failure, at
/// most `LOCAL_PRECISION_RETRIES` times: with more arithmetic digits and
/// unchanged accuracy targets, or, where a suppressed bucket asked for it
/// ([`Ambiguity::resolve_definite`], [`Ambiguity::resolve`]), with more
/// working digits and the endpoint thresholds of the first attempt that
/// asked. A boundary match whose residual the precision left
/// (`recursive::match_shortfall`) takes the first retry at more working
/// digits, where it is still open: by [`working_digits_over`] its residual's
/// excess over the tolerance, judged at the check digits of the attempt that
/// saw it. Any other failure, and a
/// precision failure after the last retry, is returned.
/// `emit` reports each retry; `flow` names the flow (key, epsilon, masters)
/// for the transport trace.
fn precision_retries<T>(
    options: std::borrow::Cow<'_, FlowOptions>,
    ambiguity: &Ambiguity,
    mut attempt: impl FnMut(&FlowOptions, &Ambiguity) -> Result<T>,
    emit: impl Fn(String) -> Result<()>,
    flow: impl Fn() -> (String, f64, usize),
) -> Result<T> {
    let mut current = options;
    for retry in 0.. {
        ambiguity
            .retry
            .set(retry < transport_profile::LOCAL_PRECISION_RETRIES);
        ambiguity
            .attempt_working
            .set(current.digits.saturating_add(current.guard_digits));
        match attempt(&current, ambiguity) {
            Err(Error::InsufficientPrecision {
                minimum_bits,
                context: reason,
            }) if retry < transport_profile::LOCAL_PRECISION_RETRIES => {
                crate::path_ledger::count(crate::path_ledger::Path::EvaluationRetry);
                let working = ambiguity.take_working_digits();
                let next = match working {
                    Some(digits) => {
                        ambiguity.take_working_retry(&current)?;
                        transport_profile::working_retry_options(&current, digits, minimum_bits)?
                    }
                    None => transport_profile::retry_options(&current, minimum_bits)?,
                };
                crate::ode::transport_trace::record("retry", || {
                    let (key, eps, masters) = flow();
                    serde_json::json!({
                        "key": key,
                        "eps": eps,
                        "masters": masters,
                        "minimum_bits": minimum_bits,
                        "reason": reason.chars().take(600).collect::<String>(),
                        "arithmetic_guard_digits": next.arithmetic_guard_digits,
                        "guard_digits": next.guard_digits,
                        "working_digits": working,
                        "thresholds": ambiguity.thresholds(),
                    })
                });
                emit(match working {
                    Some(digits) => format!(
                        "retrying the auxiliary-mass solution at {} working digits ({digits} more) with {} arithmetic guard digits, keeping the endpoint thresholds of the attempt before ({reason})",
                        next.digits + next.guard_digits,
                        next.arithmetic_guard_digits
                    ),
                    None => format!(
                        "retrying the auxiliary-mass solution with {} arithmetic guard digits ({reason})",
                        next.arithmetic_guard_digits
                    ),
                })?;
                current = std::borrow::Cow::Owned(next);
            }
            Err(error)
                if retry < transport_profile::LOCAL_PRECISION_RETRIES
                    && ambiguity.working.get()
                    && !ambiguity.working_taken()
                    && crate::recursive::match_shortfall(&error).is_some() =>
            {
                let shortfall =
                    crate::recursive::match_shortfall(&error).expect("a precision-limited match");
                crate::path_ledger::count(crate::path_ledger::Path::EvaluationRetry);
                let digits = working_digits_over(shortfall.excess_digits);
                ambiguity.take_working_retry(&current)?;
                ambiguity.match_digits.set(Some(shortfall.check_digits));
                let next = transport_profile::working_retry_options(&current, digits, 0)?;
                let reason = match &error {
                    Error::Numerical(message) => message.clone(),
                    other => other.to_string(),
                };
                crate::ode::transport_trace::record("retry", || {
                    let (key, eps, masters) = flow();
                    serde_json::json!({
                        "key": key,
                        "eps": eps,
                        "masters": masters,
                        "minimum_bits": 0,
                        "reason": reason.chars().take(600).collect::<String>(),
                        "arithmetic_guard_digits": next.arithmetic_guard_digits,
                        "guard_digits": next.guard_digits,
                        "working_digits": digits,
                        "thresholds": ambiguity.thresholds(),
                        "match_digits": shortfall.check_digits,
                    })
                });
                emit(format!(
                    "retrying the auxiliary-mass solution at {} working digits ({digits} more) with {} arithmetic guard digits, keeping the endpoint thresholds and the boundary match's {} check digits of the attempt before ({reason})",
                    next.digits + next.guard_digits,
                    next.arithmetic_guard_digits,
                    shortfall.check_digits
                ))?;
                current = std::borrow::Cow::Owned(next);
            }
            result => return result,
        }
    }
    unreachable!("the retry loop returns")
}

/// Whether `divergence` is negligible: at least
/// [`transport_profile::NEGLIGIBLE_BUCKET_DIGITS`] below its projection's
/// scale, `max(scale, 1)` ([`Ambiguity::resolve_definite`]).
fn negligible(divergence: &frobenius::Divergence) -> bool {
    divergence.amplitude_digits
        <= divergence.scale_digits - transport_profile::NEGLIGIBLE_BUCKET_DIGITS
}

/// Extra working digits for a failure `excess` digits above its tolerance:
/// [`transport_profile::WORKING_DIGITS_PER_FALLEN_DIGIT`] per digit of its
/// excess, and eight more, so that what falls with the working digits ends
/// below the tolerance with digits to spare. At most
/// [`transport_profile::MAXIMUM_WORKING_RETRY_DIGITS`].
fn working_digits_over(excess: f64) -> u32 {
    let cap = transport_profile::MAXIMUM_WORKING_RETRY_DIGITS;
    let digits =
        (excess.max(0.0) * transport_profile::WORKING_DIGITS_PER_FALLEN_DIGIT).ceil() + 8.0;
    if digits.is_finite() {
        digits.min(f64::from(cap)) as u32
    } else {
        cap
    }
}

/// Extra working digits for a suppressed bucket: a definite one's
/// [`working_digits_over`] its excess over the allowed noise;
/// [`transport_profile::AMBIGUOUS_WORKING_DIGITS`] for an ambiguous one,
/// already below it, which must fall by half of them.
fn working_retry_digits(divergence: &frobenius::Divergence) -> u32 {
    if divergence.ambiguous {
        transport_profile::AMBIGUOUS_WORKING_DIGITS
    } else {
        working_digits_over(divergence.excess_digits)
    }
}

/// Margin, in digits below the allowed noise, a follow-up retry at more
/// working digits is sized to leave a bucket ([`follow_up_digits`]).
const FOLLOW_UP_MARGIN_DIGITS: f64 = 2.0;

/// The follow-up working digits for a definite bucket of `amplitude` digits,
/// still `excess` digits above its allowed noise at `working` working
/// digits, that was `before` at fewer, definite too. Two falls per added
/// working digit are measured: `e`, of its excess over the allowed noise,
/// which scales with the weights of its terms and can fall with the bucket,
/// and `r`, of the bucket itself. The follow-up is the larger of what ends
/// it [`FOLLOW_UP_MARGIN_DIGITS`] below the allowed noise at `e` and what
/// makes it fall one digit more than half the added digits at `r`, the
/// numerical-zero rule of [`Ambiguity::resolve`] that then decides it.
/// `None` when `e` is not positive or `r` at most one half, with no added
/// digits or no definite `before`, or for a follow-up beyond
/// [`transport_profile::MAXIMUM_WORKING_RETRY_DIGITS`]. D2603's negligible
/// power-(-1), log-0 buckets (25 and 36 masters) fell two digits per working
/// digit, and their allowed noise with them: their excess stayed at 66.2
/// and 70.0 digits after 108 and 113 more.
fn follow_up_digits(before: &Seen, amplitude: f64, excess: f64, working: u32) -> Option<u32> {
    let added = f64::from(working.checked_sub(before.working).filter(|added| *added > 0)?);
    let closing = (before.excess? - excess) / added;
    let rate = (before.amplitude - amplitude) / added;
    if !(closing > 0.0 && rate > 0.5) {
        return None;
    }
    let digits = ((excess.max(0.0) + FOLLOW_UP_MARGIN_DIGITS) / closing)
        .max(1.0 / (rate - 0.5))
        .ceil();
    (digits.is_finite()
        && digits <= f64::from(transport_profile::MAXIMUM_WORKING_RETRY_DIGITS))
    .then_some(digits as u32)
}

fn working_retry_context(divergence: &frobenius::Divergence) -> String {
    let largest = divergence
        .dominant
        .map(|(column, digits)| {
            format!("; its largest term is endpoint column {column}, whose constant is 10^{digits:.1} of the largest")
        })
        .unwrap_or_default();
    let below_scale = if negligible(divergence) {
        format!(
            ", {:.1} digits below the scale",
            divergence.scale_digits - divergence.amplitude_digits
        )
    } else {
        String::new()
    };
    format!(
        "{} [{:.1} digits below its weights at the largest constant{below_scale}{largest}]",
        divergence.message, divergence.suppressed_digits
    )
}

pub struct PreparedFlow {
    pub family: IntegralFamily,
    pub reduced: ReducedSystem,
    pub system: DifferentialSystem,
    frobenius_preparations: std::sync::Arc<frobenius_cache::FrobeniusPreparations>,
    epsilon_sample: Option<Rational>,
    deformation_mask: Vec<bool>,
    supplied: Option<supplied::SuppliedSeal>,
    // Retained independently of caller-mutable evaluation options and checked
    // on every evaluation, including systems loaded from the symbolic cache.
    principal_mass_constraints: Vec<Complex<Rational>>,
    // Public family fields can be replaced after preparation. A certificate
    // only applies to the exact family snapshot that was checked.
    positive_mass_contour: Option<String>,
    pub basis_refinement: Option<crate::refine::RefinementReport>,
}

impl PreparedFlow {
    pub fn new(
        family: &IntegralFamily,
        targets: &[Integral],
        point: &KinematicPoint,
        backend: &dyn ReductionBackend,
        options: &FlowOptions,
        context: &RunContext,
    ) -> Result<Self> {
        context.cancellation.check()?;
        options.validate()?;
        if options.recursion != RecursionMode::Amf {
            return Err(Error::Unsupported(
                "PreparedFlow prepares AMF systems; use solve_integrals for FT recursion".into(),
            ));
        }
        if targets.is_empty() {
            return Err(Error::InvalidInput("empty target list".into()));
        }
        let mut family = family.at(point);
        family.dimension = options.dimension;
        family.validate()?;
        for target in targets {
            family.validate_integral(target)?;
        }
        let principal_mass_constraints =
            crate::vacuum_peel::principal_mass_constraints(&family, targets)?;
        crate::vacuum_peel::validate_principal_mass_constraints(
            &principal_mass_constraints,
            options.prescription,
        )?;
        let eta = symbol!("symbolica_amflow::eta");
        let (auxiliary, mask) = family.deform(eta, &options.mass_mode)?;
        let positive_mass_contour =
            euclidean::positive_mass_contour(&auxiliary, eta)?.then(|| format!("{family:?}"));
        let cache = options
            .cache_directory
            .as_ref()
            .map(|directory| -> Result<_> {
                Ok((
                    directory,
                    crate::cache::system_key(&family, targets, backend, options)?,
                ))
            })
            .transpose()?;
        if let Some((directory, key)) = &cache
            && let Some((reduced, basis_refinement)) = crate::cache::read_system(directory, key)?
        {
            let system = DifferentialSystem {
                variable: eta,
                matrix: reduced.matrix.clone(),
            };
            return Ok(Self {
                family,
                reduced,
                system,
                basis_refinement,
                frobenius_preparations: Default::default(),
                epsilon_sample: None,
                deformation_mask: mask,
                supplied: None,
                principal_mass_constraints,
                positive_mass_contour,
            });
        }
        let session = crate::reduction::ReductionSession::new(backend);
        let backend = &session as &dyn ReductionBackend;
        let mut reduced = if options.skip_reduction {
            crate::reduction::differential_system_skip_initial(
                backend, &auxiliary, targets, &mask, 12, context,
            )?
        } else {
            differential_system(backend, &auxiliary, targets, &mask, 12, context)?
        };
        let basis_refinement = if options.refine_basis {
            Some(crate::refine::refine_basis(
                &mut reduced,
                eta,
                family.epsilon,
                32,
            )?)
        } else {
            None
        };
        if let Some((directory, key)) = cache {
            crate::cache::write_system(directory, &key, &reduced, &basis_refinement)?;
        }
        let system = DifferentialSystem {
            variable: eta,
            matrix: reduced.matrix.clone(),
        };
        context.emit(Progress::Prepared {
            basis_size: reduced.basis.len(),
            blocks: if reduced.basis.is_empty() {
                vec![]
            } else {
                system.blocks()?.iter().map(Vec::len).collect()
            },
        })?;
        Ok(Self {
            family,
            reduced,
            system,
            basis_refinement,
            frobenius_preparations: Default::default(),
            epsilon_sample: None,
            deformation_mask: mask,
            supplied: None,
            principal_mass_constraints,
            positive_mass_contour,
        })
    }
    /// Prepare at an exact regulator sample. Dimension-factorizing refinement
    /// retains symbolic epsilon instead, producing a reusable symbolic flow.
    pub fn new_at_epsilon(
        family: &IntegralFamily,
        targets: &[Integral],
        point: &KinematicPoint,
        backend: &dyn ReductionBackend,
        options: &FlowOptions,
        context: &RunContext,
        epsilon: &Rational,
    ) -> Result<Self> {
        if options.refine_basis {
            return Self::new(family, targets, point, backend, options, context);
        }
        // Within a fit, one raw symbolic-regulator search per family serves
        // every coordinate, replayed exactly on this fiber. A degenerate fiber
        // redoes the whole preparation with a fresh sampled search, so a flow
        // never mixes the two reductions.
        if let Some(dags) = context.symbolic_dags()
            && let Some(profile) = backend.native_dag_profile()
        {
            let shared = crate::reduction::DagBackend::new(backend, profile, epsilon.clone(), dags);
            match Self::new(family, targets, point, &shared, options, context) {
                Ok(mut flow) => {
                    flow.epsilon_sample = Some(epsilon.clone());
                    return Ok(flow);
                }
                Err(error) if shared.degenerate() => {
                    shared.record_fallback();
                    context.emit(Progress::Stage {
                        name: format!(
                            "falling back to a fresh sampled reduction at epsilon={epsilon}: {error}"
                        ),
                    })?;
                }
                Err(error) => return Err(error),
            }
        }
        let sampled = crate::reduction::SampledBackend {
            backend,
            epsilon: epsilon.clone(),
        };
        let mut flow = Self::new(family, targets, point, &sampled, options, context)?;
        flow.epsilon_sample = Some(epsilon.clone());
        Ok(flow)
    }

    fn lift_exponents(
        &self,
        basis: &mut frobenius::FrobeniusBasis,
        allow_unmatched: bool,
    ) -> Result<Vec<usize>> {
        let Some(epsilon) = &self.epsilon_sample else {
            return Ok(Vec::new());
        };
        Self::lift_sampled_exponents(
            basis,
            epsilon,
            self.family.epsilon,
            self.family.loops.len(),
            allow_unmatched,
        )
    }

    /// Lift each sampled indicial exponent at auxiliary-mass infinity to its
    /// dimensional class `b + s eps` (`2b` an integer, `|s| <= 2 loops`), the
    /// only classes the regions have, and return the columns no class lifts
    /// (allowed with `allow_unmatched` alone, when the boundary matches every
    /// region power). A complex or nonrational root, a root with several
    /// lifts at this sample, and a root without one otherwise, fail.
    ///
    /// An unmatched root may be at an integer distance from another one, by
    /// a generic resonance or an accident of the sample (`D0247`'s 105- and
    /// 148-master children: `z^l`, a double `z^l` with a logarithm and
    /// `z^(l+1)` for `l = 1/4 + 11/2 eps`). That is admitted. A physical
    /// region's power is `hard (d/2 - eps) - scaling/2`
    /// (`regions::region_eta_power`), in `Z/2 + Z eps`, as is every lifted
    /// column's. An unmatched root `u` is in no such class at this sample:
    /// `u - b - s eps` is not in `Z/2` for any lifted `(b, s)` (else
    /// `(u - s eps, s)` would be a lift of `u`, which has none; debug builds
    /// assert it), so its column shares its powers and logarithms with no
    /// region and no lifted column, only with other unmatched columns. The
    /// region match therefore constrains every unmatched column to its own
    /// exact zero
    /// (`boundary::match_regions_with_precision_hint`: a column whose class
    /// no region has gets the row `c = 0`), whatever their integer spacings,
    /// multiplicities or logarithms, and `check_unmatched_infinity_constants`
    /// requires each of those constants to be exactly zero. The physical
    /// solution lies in the lifted columns alone, which no resonance among
    /// unmatched columns can reach.
    fn lift_sampled_exponents(
        basis: &mut frobenius::FrobeniusBasis,
        epsilon: &Rational,
        regulator: Symbol,
        loops: usize,
        allow_unmatched: bool,
    ) -> Result<Vec<usize>> {
        let limit = 2 * loops as i64;
        let mut unmatched = Vec::new();
        let mut unmatched_values: Vec<Rational> = Vec::new();
        let mut lifted: Vec<(Rational, i64)> = Vec::new();
        for (index, column) in basis.columns.iter_mut().enumerate() {
            let value = if let AtomView::Num(n) = column.exponent.as_view() {
                if let symbolica::coefficient::Coefficient::Complex(c) =
                    n.get_coeff_view().to_owned()
                {
                    if !c.im.is_zero() {
                        return Err(Error::Unsupported("complex sampled indicial root".into()));
                    }
                    c.re
                } else {
                    return Err(Error::Unsupported(
                        "nonrational sampled indicial root".into(),
                    ));
                }
            } else {
                return Err(Error::Unsupported(
                    "nonnumeric sampled indicial root".into(),
                ));
            };
            let candidates = (-limit..=limit)
                .filter_map(|slope| {
                    let base = &value - &(epsilon * &Rational::from(slope));
                    (&base * &Rational::from(2))
                        .is_integer()
                        .then_some((base, slope))
                })
                .collect::<Vec<_>>();
            if candidates.is_empty() && allow_unmatched {
                // Preserve the exact rational exponent. Full region matching
                // must subsequently prove its homogeneous constant is zero.
                unmatched.push(index);
                unmatched_values.push(value);
                continue;
            }
            if candidates.len() != 1 {
                return Err(Error::Unsupported(format!(
                    "sample epsilon={epsilon} does not uniquely identify dimensional indicial sector {value} ({} candidates); a redundant reduction basis may require a deeper IBP search",
                    candidates.len()
                )));
            }
            let (base, slope) = &candidates[0];
            column.exponent = Atom::num(base.clone()) + Atom::num(*slope) * Atom::var(regulator);
            if !lifted.contains(&candidates[0]) {
                lifted.push(candidates[0].clone());
            }
        }
        // The invariant the admission of unmatched roots rests on (see
        // above): no unmatched root lies in a lifted column's class, or in
        // its half-integer shift, at this sample. It holds by construction:
        // `value - base - slope eps` in `Z/2` would make `(value - slope eps,
        // slope)` a candidate of `value`, which had none. Debug builds check
        // it; it cannot fail at run time.
        #[cfg(debug_assertions)]
        for value in &unmatched_values {
            for (base, slope) in &lifted {
                let offset = &(value - base) - &(epsilon * &Rational::from(*slope));
                debug_assert!(
                    !(&offset * &Rational::from(2)).is_integer(),
                    "unmatched sampled exponent {value} lies in the class of the lifted {base} + {slope}*eps at eps={epsilon}"
                );
            }
        }
        Ok(unmatched)
    }

    pub fn evaluate(
        &self,
        eps: &Rational,
        options: &FlowOptions,
        boundary: &dyn BoundaryProvider,
        context: &RunContext,
    ) -> Result<Vec<ComplexFloat>> {
        Ok(self.evaluate_with(eps, options, boundary, context, None)?.0)
    }

    /// The sample pipeline of [`PreparedFlow::evaluate`]. With a spectral
    /// request it also returns the `eta -> infinity` target expansions and the
    /// target values transported along an extra arm (see `evaluate_spectral`);
    /// the endpoint values are computed by exactly the same operations.
    ///
    /// An ordinary evaluation that reports insufficient arithmetic precision
    /// is repeated, at most `LOCAL_PRECISION_RETRIES` times, with more
    /// arithmetic digits and unchanged accuracy targets. Any other failure,
    /// and a precision failure after the last retry, is returned.
    ///
    /// A sample's flow then returns the exact preparation of its endpoint
    /// basis (normal form, eigenspaces and exact rows): a recursive boundary
    /// keeps its sampled child flows until the sample ends, and evaluates one
    /// again only at another precision, which prepares it again with the
    /// same exact result. A flow shared by several samples keeps it.
    fn evaluate_with(
        &self,
        eps: &Rational,
        options: &FlowOptions,
        boundary: &dyn BoundaryProvider,
        context: &RunContext,
        spectral: Option<SpectralRequest<'_>>,
    ) -> Result<(Vec<ComplexFloat>, Option<SpectralArmValues>)> {
        // A precision-limited boundary match this flow did not repeat is
        // returned as the inconsistency it is, so that no flow evaluating
        // this one takes it for its own match.
        let result = self
            .evaluate_attempts(eps, options, boundary, context, spectral)
            .map_err(crate::recursive::unmarked);
        if self.epsilon_sample.is_some() {
            self.frobenius_preparations.release(false);
            self.frobenius_preparations.release(true);
        }
        result
    }

    /// Whether this flow holds the exact preparations of its endpoint and
    /// infinity bases now.
    #[cfg(test)]
    pub(crate) fn holds_preparations(&self) -> (bool, bool) {
        self.frobenius_preparations.holds()
    }

    fn evaluate_attempts(
        &self,
        eps: &Rational,
        options: &FlowOptions,
        boundary: &dyn BoundaryProvider,
        context: &RunContext,
        spectral: Option<SpectralRequest<'_>>,
    ) -> Result<(Vec<ComplexFloat>, Option<SpectralArmValues>)> {
        if spectral.is_some() || self.supplied.is_some() {
            return self.evaluate_once(eps, options, boundary, context, spectral, None);
        }
        // Divergent endpoint buckets that need more than the working
        // precision get it from the first attempt (see `divergent_guard`).
        let current = match self.first_attempt_options(eps, options, context)? {
            Some(sized) => std::borrow::Cow::Owned(sized),
            None => std::borrow::Cow::Borrowed(options),
        };
        let ambiguity = Ambiguity::default();
        ambiguity.working.set(true);
        precision_retries(
            current,
            &ambiguity,
            |options, ambiguity| {
                self.evaluate_once(eps, options, boundary, context, None, Some(ambiguity))
            },
            |name| context.emit(Progress::Stage { name }),
            || {
                (
                    blake3::hash(format!("{:?}", self.family).as_bytes()).to_hex()[..12]
                        .to_string(),
                    eps.to_f64(),
                    self.reduced.basis.len(),
                )
            },
        )
    }

    fn evaluate_once(
        &self,
        eps: &Rational,
        options: &FlowOptions,
        boundary: &dyn BoundaryProvider,
        context: &RunContext,
        spectral: Option<SpectralRequest<'_>>,
        ambiguity: Option<&Ambiguity>,
    ) -> Result<(Vec<ComplexFloat>, Option<SpectralArmValues>)> {
        self.validate_supplied_contract(options)?;
        crate::vacuum_peel::validate_principal_mass_constraints(
            &self.principal_mass_constraints,
            options.prescription,
        )?;
        if self
            .epsilon_sample
            .as_ref()
            .is_some_and(|sample| sample != eps)
        {
            return Err(Error::InvalidInput(
                "prepared system belongs to a different epsilon sample".into(),
            ));
        }
        options.validate()?;
        context.cancellation.check()?;
        let digits = options
            .digits
            .checked_add(options.guard_digits)
            .and_then(|v| v.checked_add(options.arithmetic_guard_digits))
            .ok_or_else(|| Error::InvalidInput("precision overflow".into()))?;
        let p = Precision::decimal(digits)?;
        let parameters =
            ahash::HashMap::from_iter([(Atom::var(self.family.epsilon), p.rational(eps))]);
        // Spectral arms evaluate the target expansion at finite points and
        // supplied connections keep their sealed contour: both retain the
        // guarded endpoint rule and one precision. Ordinary flows place the
        // endpoint from the poles of A only and check the match there, and
        // transport (and match) with automatic scratch precision and order.
        // Boundary data and recursive children keep the evaluation precision `p`.
        let ordinary = spectral.is_none() && self.supplied.is_none();
        let pt = if ordinary {
            Precision::decimal(transport_profile::transport_digits(options, digits))?
        } else {
            p
        };
        let transport_parameters =
            ahash::HashMap::from_iter([(Atom::var(self.family.epsilon), pt.rational(eps))]);
        // Preserve original rational denominator domains before cancellation,
        // then specialize epsilon exactly. Floating substitution can miss an
        // identically zero eta-dependent condition at a rational sample.
        let epsilon_rule =
            BTreeMap::from([(Atom::var(self.family.epsilon), Atom::num(eps.clone()))]);
        let guards = crate::physical_conditions::canonical_conditions(
            &self.reduced.nonzero_conditions,
            &std::collections::BTreeSet::from([
                self.system.variable,
                self.family.epsilon,
                crate::family::imaginary_parameter(),
            ]),
        )?
        .iter()
        .map(|condition| {
            let specialized = crate::family::substitute(condition, &epsilon_rule)
                .together()
                .cancel();
            if specialized.is_zero() {
                return Err(Error::Reduction(format!(
                    "a reduction nonzero condition vanishes identically at epsilon={eps}"
                )));
            }
            Ok(specialized)
        })
        .collect::<Result<Vec<_>>>()?;
        if self.reduced.basis.is_empty() {
            if spectral.is_some() {
                return Err(Error::Unsupported(
                    "spectral evaluation needs a nonempty master basis".into(),
                ));
            }
            return Ok((vec![p.zero(); self.reduced.targets.len()], None));
        }
        let stage = |name: &str| {
            context.emit(Progress::Stage {
                name: format!(
                    "{name} ({} masters, {} loops)",
                    self.reduced.basis.len(),
                    self.family.loops.len()
                ),
            })
        };
        stage("constructing the expansion at auxiliary-mass infinity")?;
        let preparation = self
            .frobenius_preparations
            .get(&self.system, true, context)?;
        let allow_unmatched = self.family.loops.len() > 1 && boundary.matches_complete_regions();
        // An ordinary flow matched by complete regions evaluates its infinity
        // basis at the transport precision, like the physical endpoint: a
        // near-resonant recurrence can cancel tens of digits, and the basis
        // feeds both the transported start and the nearer-match check. The
        // region data, recursive children and constraint tolerances keep `p`.
        // Other providers check their constants at the basis precision.
        let (pi, infinity_parameters) = if ordinary && boundary.matches_complete_regions() {
            (pt, &transport_parameters)
        } else {
            (p, &parameters)
        };
        // A provider that plans its boundary from the lowest orders first
        // gets only those; it builds the complete basis once, after any
        // recursive boundary values it collects without one.
        let planning = boundary
            .planning_order()
            .filter(|&order| order < options.series_order);
        // The infinity basis is read through the boundary match's tolerances
        // and defect checks, like its streamed completion: fixed-width sums.
        // The heavy phases below (bases held whole, the retained stream, the
        // compile and the transport) take their working sets from the fit's
        // memory budget (crate::governor); admission decides only when they run.
        let n = self.system.matrix.len();
        let mut infinity = {
            let order = planning.unwrap_or(options.series_order);
            let _admitted = crate::governor::admit_in(context, crate::governor::Phase::FrobeniusBasis, || {
                crate::governor::estimate::basis(n, n, order + 1, pi)
            })?;
            preparation.evaluate_with_fixed_sums(pi, infinity_parameters, order, context)?
        };
        let unmatched = self.lift_exponents(&mut infinity, allow_unmatched)?;
        ensure_generic_indicial(&infinity, infinity_parameters)?;
        stage("generating and matching native asymptotic boundary regions")?;
        let regenerate =
            |precision: Precision, order: usize| -> Result<frobenius::FrobeniusBasis> {
                let parameters = ahash::HashMap::from_iter([(
                    Atom::var(self.family.epsilon),
                    precision.rational(eps),
                )]);
                let mut refined = {
                    let _admitted =
                        crate::governor::admit_in(context, crate::governor::Phase::FrobeniusBasis, || {
                            crate::governor::estimate::basis(n, n, order + 1, precision)
                        })?;
                    preparation.evaluate_with_fixed_sums(precision, &parameters, order, context)?
                };
                if self.lift_exponents(&mut refined, allow_unmatched)? != unmatched {
                    return Err(Error::Numerical(
                        "infinity exponent classes changed under arithmetic refinement".into(),
                    ));
                }
                ensure_generic_indicial(&refined, &parameters)?;
                Ok(refined)
            };
        let complete = |precision: Precision| {
            // A planning prefix is completed at the same precision, after
            // any recursive boundary values; a precision-limited match
            // regenerates the basis at a higher one.
            stage(if precision.bits == pi.bits {
                "completing the infinity boundary basis after the boundary plan"
            } else {
                "regenerating the infinity boundary basis at higher precision"
            })?;
            regenerate(precision, options.series_order)
        };
        let direction = if options.prescription == Prescription::PlusI0 {
            -1
        } else {
            1
        };
        let positive_mass_contour = self
            .positive_mass_contour
            .as_ref()
            .is_some_and(|original| original == &format!("{:?}", self.family));
        let ray = |radius: &symbolica::domains::float::Float| {
            if positive_mass_contour {
                ComplexFloat::new(radius.clone(), pt.real(0))
            } else {
                ComplexFloat::new(pt.real(0), radius.clone() * direction)
            }
        };
        let checks_nearer =
            spectral.is_none() && self.supplied.is_none() && boundary.matches_complete_regions();
        let plan_candidates = |compiled: &crate::ode::CompiledSystem,
                               start: &ComplexFloat,
                               end: &ComplexFloat,
                               source_outer: &symbolica::domains::float::Float| {
            let path = compiled.plan_path(start, end, -direction)?;
            let candidate = if checks_nearer {
                let ratio = infinity_match::matching_ratio(
                    infinity_match::local_check_digits(pt, options),
                    options.series_order,
                );
                infinity_match::matching_candidates(pt, start, &path, source_outer, ratio)
            } else {
                Vec::new()
            };
            Ok::<_, Error>((path, candidate))
        };
        // The compiled transport system is built only after the boundary
        // constants, or when a complete basis streams to the points it
        // fixes: it is not needed by the recursive children, and a worker
        // would otherwise hold one per ancestor flow while they run.
        let build_setup = || -> Result<InfinitySetup> {
            stage("compiling the auxiliary-mass differential equation")?;
            let mut compiled = {
                let _admitted = crate::governor::admit_in(context, crate::governor::Phase::Compile, || {
                    crate::governor::estimate::compile(&self.system.matrix, pt)
                })?;
                self.system.compile(pt, &transport_parameters)?
            };
            let source_outer = compiled
                .poles
                .iter()
                .map(|x| pt.norm(x))
                .fold(pt.real(1), |a, b| if a > b { a } else { b });
            // The endpoint expansion converges up to the nearest nonzero pole of
            // A itself; declared nonzero domains below are not singular points.
            let source_inner = endpoint_match::inner_source_radius(pt, &compiled.poles);
            compiled.exclude_polynomials(&guards)?;
            let maximum = compiled
                .poles
                .iter()
                .map(|v| pt.norm(v))
                .fold(pt.real(1), |a, b| if a > b { a } else { b });
            let check_digits = crate::ode::transport_check_digits(pt, options);
            // An ordinary flow starts where its series order meets the
            // transport's check digits, at least eight times the largest
            // pole or guard root (`infinity_match::outer_start_radius`); a
            // sealed start stays at eight times it.
            let start_radius = if ordinary {
                infinity_match::outer_start_radius(
                    &maximum,
                    &source_outer,
                    check_digits,
                    options.series_order,
                )
            } else {
                maximum * infinity_match::NOMINAL_START_FACTOR
            };
            let nominal_start = crate::ode::transport_trace::magnitude(&start_radius);
            let start = ray(&start_radius);
            // The outer start keeps the infinity series only if its source
            // defect, every omitted power included, is within the requested
            // accuracy plus eight digits there; a gap series agrees with any
            // longer truncation. A nearer match is held to the full transport
            // tolerance; the outer start never was, and the fit's refinement
            // verifies what it delivers. Ordinary flows step outward on the
            // same ray; others have no room to move their sealed start.
            let fallback_digits = options.digits.saturating_add(8).min(check_digits);
            let infinity_rows =
                frobenius::defect::DefectRows::at_infinity(pt, &compiled.polynomial_rows);
            let mut transport_options = options.clone();
            if ordinary {
                let order = transport_profile::transport_order(options, check_digits);
                // Keep the requested order if the larger workspace is not admitted.
                if crate::series_limits::admit_bytes(
                    order,
                    compiled.taylor_workspace_bytes(order, 1),
                    "automatic Taylor transport order",
                )
                .is_ok()
                {
                    transport_options.series_order = order;
                }
            }
            let end = if ordinary {
                ray(&endpoint_match::endpoint_radius(
                    pt,
                    &compiled.poles,
                    &source_inner,
                    check_digits,
                    options.series_order,
                    &ray,
                ))
            } else {
                ray(&(endpoint_match::inner_source_radius(pt, &compiled.poles) / 8))
            };
            // The nearer-match candidates from the outer start, which a
            // retreat of the start replans.
            let (path, candidate) = plan_candidates(&compiled, &start, &end, &source_outer)?;
            // A nearer match needs its reference point, eight times farther
            // out than the matching point, below an eighth of the outer start.
            // When declared nonzero domains put the outer start short of that
            // room but well beyond the matching point, no candidate fits and
            // the whole exterior would be transported: plan the candidates
            // from farther out on the same ray instead, where the sized match
            // and one retreat fit. Only the candidates move. The outer start,
            // its source-defect check and its path are those of an unmoved
            // start, and when no candidate is accepted the transport starts
            // there exactly as it would without them.
            let room = checks_nearer
                .then(|| {
                    infinity_match::matching_ratio(
                        infinity_match::local_check_digits(pt, options),
                        options.series_order,
                    )
                })
                .and_then(|ratio| {
                    infinity_match::matching_room(pt, &start, &path, &source_outer, ratio)
                });
            #[cfg(test)]
            let room = room.filter(|_| !room_tests::NO_ROOM.with(std::cell::Cell::get));
            let (candidate, candidate_path) = match room {
                // The unmoved start and its path are planned already, so a
                // moved path that cannot be planned only loses the nearer
                // match: the flow keeps its unmoved candidates. Only
                // cancellation is passed on.
                Some(radius) => {
                    match plan_candidates(&compiled, &ray(&radius), &end, &source_outer) {
                        Err(Error::Cancelled) => return Err(Error::Cancelled),
                        Err(_) => (candidate, None),
                        Ok((moved_path, moved)) => {
                            let moved = infinity_match::gaining_candidates(pt, &start, moved);
                            if moved.is_empty() {
                                (candidate, None)
                            } else {
                                #[cfg(test)]
                                room_tests::ROOM_MOVES.with(|moves| moves.set(moves.get() + 1));
                                (moved, Some(moved_path))
                            }
                        }
                    }
                }
                None => (candidate, None),
            };
            Ok(InfinitySetup {
                compiled,
                source_outer,
                source_inner,
                nominal_start,
                check_digits,
                fallback_digits,
                infinity_rows,
                start,
                transport_options,
                end,
                path,
                candidate,
                candidate_path,
            })
        };
        let setup = std::cell::OnceCell::new();
        // A recursive boundary completes its basis as a stream that keeps
        // what its plan and match read, together with the values at the
        // outer start and at the nearer-match candidates from it, the only
        // other reads of the basis. A spectral arm reads the whole basis.
        // A plan its prefix cannot certify reads a stream of the retained
        // coefficients only: it builds no set-up, which the recursive
        // children would otherwise hold while they run. The match after the
        // children streams the basis again rather than take the plan's
        // stream: that stream would have to keep the match's reads across
        // the children, and those include every column's top orders for the
        // source-defect check (the check combines them with the matched
        // constants, so they cannot be reduced before the match). Measured
        // on D0471 (E6.3), keeping them held about 0.55 GB per 142-master
        // flow, sixteen at once, while the children ran.
        let streamed_outer = std::cell::RefCell::new(None);
        // The retained basis outlives its stream until the boundary match
        // ends, possibly across recursive children: its bytes stay charged.
        let retained_charge = std::cell::RefCell::new(None);
        let retained = |precision: Precision,
                        retention: &frobenius::stream::Retention,
                        reads: frobenius::stream::RetainedReads|
         -> Result<Option<frobenius::stream::RetainedBasis>> {
            let matched = reads == frobenius::stream::RetainedReads::Match;
            stage(if !matched {
                "completing the infinity boundary basis for the boundary plan"
            } else if precision.bits == pi.bits {
                "completing the infinity boundary basis after the boundary plan"
            } else {
                "regenerating the infinity boundary basis at higher precision"
            })?;
            if matched && setup.get().is_none() {
                let built = build_setup()?;
                let _ = setup.set(built);
            }
            let parameters = ahash::HashMap::from_iter([(
                Atom::var(self.family.epsilon),
                precision.rational(eps),
            )]);
            let points = match setup.get().filter(|_| matched) {
                Some(setup) => streamed_bases::InfinityPoints {
                    start: Some(&setup.start),
                    parameters: infinity_parameters,
                    candidates: &setup.candidate,
                    streamed: 0..infinity_match::STREAMED_CANDIDATES.min(setup.candidate.len()),
                    check: infinity_match::check_precision(precision, pt).map(|w| {
                        (w, infinity_match::check_parameters(w, self.family.epsilon, eps))
                    }),
                    top: setup.infinity_rows.top_orders(),
                },
                None => streamed_bases::InfinityPoints {
                    start: None,
                    parameters: infinity_parameters,
                    candidates: &[],
                    streamed: 0..0,
                    check: None,
                    top: 0,
                },
            };
            let admitted = crate::governor::admit_in(context, crate::governor::Phase::FrobeniusStream, || {
                let orders = options.series_order + 1;
                crate::governor::estimate::stream(
                    retention.kept_values(n, orders),
                    n,
                    orders,
                    preparation.widest_eigenspace(),
                    precision,
                )
            })?;
            let streamed = streamed_bases::stream_infinity(
                &preparation,
                precision,
                &parameters,
                options.series_order,
                context,
                retention,
                &points,
                |basis| {
                    if self.lift_exponents(basis, allow_unmatched)? != unmatched {
                        return Err(Error::Numerical(
                            "infinity exponent classes changed under arithmetic refinement".into(),
                        ));
                    }
                    ensure_generic_indicial(basis, &parameters)
                },
            )?;
            // The stream was admitted for everything it may keep; once it
            // has finished, charge only what it holds while the flow goes on:
            // the kept coefficients and, when matched, the digest (about
            // three quarters of the estimate on five-loop boundaries).
            *retained_charge.borrow_mut() = match (admitted, &streamed) {
                (Some(mut reservation), Some((kept, outer))) => {
                    let orders = options.series_order + 1;
                    let stored = kept.values() as u128;
                    let digest = if matched { outer.digest.held_values() } else { 0 };
                    let held = crate::governor::estimate::retained(stored.saturating_add(digest), precision);
                    crate::ode::transport_trace::record("retained_stream", || {
                        serde_json::json!({
                            "masters": n,
                            "orders": orders,
                            "columns": kept.columns(),
                            "bits": precision.bits,
                            "matched": matched,
                            "estimated_values": retention.kept_values(n, orders).to_string(),
                            "stored_values": stored.to_string(),
                            "digest_values": digest.to_string(),
                            "admitted_bytes": reservation.bytes(),
                            "charged_bytes": held.min(reservation.bytes()),
                        })
                    });
                    if held < reservation.bytes() {
                        reservation.resize(held);
                    }
                    Some(reservation.into_charge())
                }
                _ => None,
            };
            Ok(streamed.map(|(kept, outer)| {
                if matched {
                    *streamed_outer.borrow_mut() = Some(outer);
                }
                kept
            }))
        };
        #[cfg(test)]
        let streams = !frobenius::stream::retention_stats::full(self.family.epsilon);
        #[cfg(not(test))]
        let streams = true;
        // A retry at more working digits for a precision-limited boundary
        // match judges it at the check digits of the attempt before
        // (`precision_retries`); every other evaluation, including the
        // recursive children its provider evaluates, at its own.
        let (constants, kept) = crate::recursive::with_kept_match_digits(
            ambiguity.and_then(Ambiguity::match_digits),
            || -> Result<_> {
                Ok(if planning.is_some() && spectral.is_none() && streams {
                    boundary.constants_with_retained_basis(
                        &self.family,
                        &self.reduced.basis,
                        &self.deformation_mask,
                        eps,
                        p,
                        &mut infinity,
                        &complete,
                        &retained,
                    )?
                } else if planning.is_some() {
                    let constants = boundary.constants_with_planning_prefix(
                        &self.family,
                        &self.reduced.basis,
                        &self.deformation_mask,
                        eps,
                        p,
                        &mut infinity,
                        &complete,
                    )?;
                    (constants, None)
                } else {
                    let constants = boundary.constants_with_refinement(
                        &self.family,
                        &self.reduced.basis,
                        &self.deformation_mask,
                        eps,
                        p,
                        &mut infinity,
                        &complete,
                    )?;
                    (constants, None)
                })
            },
        )?;
        retained_charge.borrow_mut().take();
        // Constants matched on a retained basis leave `infinity` without
        // coefficients: its values are those streamed with the basis.
        let mut streamed = match kept {
            Some(kept) => {
                #[cfg(test)]
                frobenius::stream::retention_stats::RETAINED
                    .fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                let outer = streamed_outer
                    .into_inner()
                    .filter(|outer: &streamed_bases::StreamedInfinity| {
                        outer.precision.bits == kept.precision.bits
                    })
                    .ok_or_else(|| {
                        Error::Numerical("a retained infinity basis lost its stream".into())
                    })?;
                infinity = streamed_bases::skeleton(outer.exponents.clone(), outer.precision);
                Some(outer)
            }
            None => None,
        };
        check_unmatched_infinity_constants(&infinity, &constants, &unmatched)?;
        let InfinitySetup {
            compiled,
            source_outer,
            source_inner,
            nominal_start,
            check_digits,
            fallback_digits,
            infinity_rows,
            start,
            transport_options,
            end,
            path,
            candidate,
            candidate_path,
        } = match setup.into_inner() {
            Some(setup) => setup,
            None => build_setup()?,
        };
        let _trace_tag = crate::ode::transport_trace::tag(|| {
            serde_json::json!({
                "family": &self.family.name,
                "key": blake3::hash(format!("{:?}", self.family).as_bytes()).to_hex()[..12],
                "masters": self.reduced.basis.len(),
                "loops": self.family.loops.len(),
                "eps": eps.to_f64(),
                "bits": pt.bits,
                "digits": options.digits,
                "guard_digits": options.guard_digits,
                "arithmetic_guard_digits": options.arithmetic_guard_digits,
            })
        });
        let outer_start = start.clone();
        // A streamed start whose defect check fails, or does not evaluate,
        // continues on the complete basis, which retreats as before.
        let keeps_start = streamed.as_ref().is_some_and(|outer| {
            outer
                .digest
                .defect(0, &infinity_rows, &constants, &pi.tolerance(fallback_digits))
                .and_then(|report| report.deficit())
                .is_ok_and(|deficit| deficit <= 0.0)
        });
        if !keeps_start && let Some(outer) = streamed.take() {
            infinity = regenerate(outer.precision, options.series_order)?;
        }
        let start = if keeps_start {
            start
        } else {
            infinity_match::outer_start(
                &infinity_rows,
                &infinity,
                infinity_parameters,
                &constants,
                start,
                ordinary,
                &pi.tolerance(fallback_digits),
                |start, deficit| {
                    stage(&format!(
                        "moving the outer infinity start outward (radius {:.3e}, source defect {deficit:.1} digits)",
                        pt.norm(start).to_f64()
                    ))
                },
            )?
        };
        // A retreated start replans its candidates on its own path.
        let (path, candidate, candidate_path) = if start == outer_start {
            (path, candidate, candidate_path)
        } else {
            let (path, candidate) = plan_candidates(&compiled, &start, &end, &source_outer)?;
            (path, candidate, None)
        };
        // The path that the candidates' waypoint indices refer to.
        let candidate_route = candidate_path.as_deref().unwrap_or(path.as_slice());
        let initial = {
            let at_start = match &streamed {
                Some(outer) => outer.digest.matrix(0)?,
                None => infinity.evaluate(&pi.div(&pi.i(1), &start), infinity_parameters)?,
            };
            at_start
                .iter()
                .map(|row| {
                    row.iter()
                        .zip(&constants)
                        .fold(pi.zero(), |s, (v, c)| pi.add(&s, &pi.mul(v, c)))
                })
                .collect::<Vec<_>>()
        };
        let spectral = spectral
            .map(|request| {
                self.spectral_prepare(
                    request,
                    p,
                    &infinity,
                    &constants,
                    &parameters,
                    &start,
                    &initial,
                )
            })
            .transpose()?;
        let outer_point = start.clone();
        let mut entrance = BoundaryData {
            point: start,
            values: initial.iter().map(|v| pt.round(v)).collect(),
        };
        let mut remaining = path.as_slice();
        let mut matched_index = None;
        // A streamed outer basis holds the first candidates only; the rest
        // stream with the same recurrence when every one of them is rejected.
        let streamed_outer = streamed
            .as_ref()
            .map(|outer| (outer.precision, outer.exponents.clone()));
        let rest = |index: usize| -> Result<infinity_match::OuterBasis> {
            let (precision, exponents) = streamed_outer.ok_or_else(|| {
                Error::Numerical("a full infinity basis holds every nearer candidate".into())
            })?;
            let parameters = ahash::HashMap::from_iter([(
                Atom::var(self.family.epsilon),
                precision.rational(eps),
            )]);
            let points = streamed_bases::InfinityPoints {
                start: None,
                parameters: infinity_parameters,
                candidates: &candidate,
                streamed: index..candidate.len(),
                check: infinity_match::check_precision(precision, pt).map(|w| {
                    (w, infinity_match::check_parameters(w, self.family.epsilon, eps))
                }),
                top: infinity_rows.top_orders(),
            };
            let streamed = streamed_bases::stream_candidates(
                &preparation,
                precision,
                &parameters,
                options.series_order,
                context,
                &exponents,
                &points,
                |basis| {
                    if self.lift_exponents(basis, allow_unmatched)? != unmatched {
                        return Err(Error::Numerical(
                            "infinity exponent classes changed under arithmetic refinement".into(),
                        ));
                    }
                    ensure_generic_indicial(basis, &parameters)
                },
            )?;
            Ok(match streamed {
                Some(streamed) => infinity_match::OuterBasis::Streamed(streamed),
                None => infinity_match::OuterBasis::Full(regenerate(precision, options.series_order)?),
            })
        };
        if candidate.is_empty() {
            crate::path_ledger::count(crate::path_ledger::Path::InfinityOuterStart);
            drop(infinity);
            drop(streamed);
        } else if let Some(matched) = infinity_match::check_point_at(
            match streamed {
                Some(outer) => infinity_match::OuterBasis::Streamed(outer),
                None => infinity_match::OuterBasis::Full(infinity),
            },
            &constants,
            &candidate,
            pt,
            self.family.epsilon,
            eps,
            options,
            Some(&infinity_rows),
            // The check reads the regenerated basis only at its candidate
            // points: stream it there unless a point needs the full basis.
            |precision, order, points| {
                let parameters = ahash::HashMap::from_iter([(
                    Atom::var(self.family.epsilon),
                    precision.rational(eps),
                )]);
                let streamed = streamed_bases::stream_points(
                    &preparation,
                    precision,
                    &parameters,
                    order,
                    context,
                    points.z,
                    points.w,
                    points.parameters,
                    |basis| {
                        if self.lift_exponents(basis, allow_unmatched)? != unmatched {
                            return Err(Error::Numerical(
                                "infinity exponent classes changed under arithmetic refinement"
                                    .into(),
                            ));
                        }
                        ensure_generic_indicial(basis, &parameters)
                    },
                )?;
                match streamed {
                    Some(basis) => Ok(basis),
                    None => regenerate(precision, order)
                        .map(|basis| streamed_bases::CheckBasis::full(basis, context)),
                }
            },
            rest,
        )?
        .filter(|_| {
            #[cfg(test)]
            if room_tests::REJECT_NEARER.with(std::cell::Cell::get) {
                return false;
            }
            true
        }) {
            crate::path_ledger::count(crate::path_ledger::Path::InfinityNearerMatch);
            let points = &candidate[matched.index];
            matched_index = Some(matched.index);
            let skip = points.first_waypoint;
            let retreats = if matched.index == 0 {
                String::new()
            } else {
                format!(", after {} outward retreats", matched.index)
            };
            stage(&format!(
                "matching the infinity solution on the guarded contour (radius {:.8e} to {:.8e}, {skip} exterior waypoints{retreats})",
                p.norm(&entrance.point),
                p.norm(&points.start)
            ))?;
            entrance = BoundaryData {
                point: points.start.clone(),
                values: matched.values.iter().map(|v| pt.round(v)).collect(),
            };
            remaining = &candidate_route[skip..];
        } else {
            crate::path_ledger::count(crate::path_ledger::Path::InfinityOuterStart);
            stage(&format!(
                "retaining the outer infinity match after checking {} nearer points",
                candidate.len()
            ))?;
        }
        // Nothing past the infinity match reads its source rows: release
        // them before the transport, endpoint basis and its refinement.
        drop(infinity_rows);
        // Nor its exact preparation. A sample's flow is evaluated once (a
        // retry with more arithmetic digits prepares it again, exactly the
        // same), so it returns the preparation here; a flow shared by
        // several samples keeps it for the others.
        if self.epsilon_sample.is_some() {
            drop(preparation);
            self.frobenius_preparations.release(true);
        }
        crate::ode::transport_trace::record("setup", || {
            let points = |points: &[ComplexFloat]| {
                points
                    .iter()
                    .map(crate::ode::transport_trace::point)
                    .collect::<Vec<_>>()
            };
            serde_json::json!({
                "poles": points(compiled.singular_points()),
                "guards": points(compiled.guard_roots()),
                "nominal_start": nominal_start,
                "outer": crate::ode::transport_trace::point(&outer_point),
                "entrance": crate::ode::transport_trace::point(&entrance.point),
                "end": crate::ode::transport_trace::point(&end),
                "path": points(&path),
                "remaining": remaining.len(),
                "candidates": candidate.len(),
                "matched_index": matched_index,
                "room": candidate_path.is_some(),
                "source_outer": crate::ode::transport_trace::magnitude(&source_outer),
                "source_inner": crate::ode::transport_trace::magnitude(&source_inner),
                "check_digits": check_digits,
                "order": transport_options.series_order,
                "series_order": options.series_order,
            })
        });
        stage("transporting the auxiliary-mass solution")?;
        let transported = {
            // The charts' workspace and the storage of their recurrence
            // certificates (`CompiledSystem::transport_workspace_bytes`).
            let _admitted = crate::governor::admit_in(context, crate::governor::Phase::Transport, || {
                usize::try_from(compiled.transport_workspace_bytes(&transport_options))
                    .unwrap_or(usize::MAX)
            })?;
            compiled.transport(&entrance, remaining, &transport_options, context)?
        };
        stage("constructing the physical endpoint expansion")?;
        // Reduction coefficients are multiplied into endpoint series before
        // selecting the physical constant; poles in these coefficients matter.
        let weights = self.target_weights();
        let endpoint_preparation = self
            .frobenius_preparations
            .get(&self.system, false, context)?;
        // An ordinary match reads the endpoint basis at its matching points
        // and the projection reads its lowest orders: stream it past them.
        let streamed = if ordinary {
            streamed_bases::StreamedEndpoint::new(
                &endpoint_preparation,
                pt,
                &transport_parameters,
                options.series_order,
                context,
                frobenius::defect::DefectRows::top_orders_at_origin(&compiled.polynomial_rows),
                &end,
                |basis| {
                    self.lift_exponents(basis, false)?;
                    ensure_generic_indicial(basis, &transport_parameters)
                },
                |basis| {
                    frobenius::limit_projection_order(
                        basis,
                        &weights,
                        self.family.epsilon,
                        self.system.variable,
                        options.series_order,
                    )
                },
            )?
        } else {
            None
        };
        // Admitted while the full basis is evaluated, then charged for what
        // it holds for as long as it is held (Review E9 M-1).
        let mut endpoint_charge = None;
        let full_endpoint = if streamed.is_some() {
            None
        } else {
            // An ordinary match checks its divergent buckets against a
            // refined basis. The sealed projection of the other flows skips
            // a divergent bucket only when it is exactly empty, which needs
            // the exact zeros of the MPFR sums.
            let admitted = crate::governor::admit_in(context, crate::governor::Phase::FrobeniusBasis, || {
                crate::governor::estimate::basis(n, n, options.series_order + 1, pt)
            })?;
            let mut endpoint = if ordinary {
                endpoint_preparation.evaluate_with_fixed_sums(
                    pt,
                    &transport_parameters,
                    options.series_order,
                    context,
                )?
            } else {
                endpoint_preparation.evaluate(
                    pt,
                    &transport_parameters,
                    options.series_order,
                    context,
                )?
            };
            self.lift_exponents(&mut endpoint, false)?;
            ensure_generic_indicial(&endpoint, &transport_parameters)?;
            // Built, the basis is held while the match and the projection
            // read it: keep its admission as a charge of what it holds, so
            // that the transports of a retreat and the refined bases the
            // projection asks for queue for the budget (work under way
            // first), as a streamed endpoint's do. Kept as a running
            // admission, it made theirs nested: admitted at once, whatever
            // the budget held (Review E9 M-1).
            endpoint_charge = streamed_bases::charge_full_endpoint(admitted, &endpoint);
            Some(endpoint)
        };
        // The basis a projection reads: the full basis, or the streamed
        // basis's lowest orders.
        let endpoint: &frobenius::FrobeniusBasis = match (&streamed, &full_endpoint) {
            (Some(streamed), _) => &streamed.prefix,
            (None, Some(full)) => full,
            (None, None) => unreachable!("one endpoint basis is built"),
        };
        let matched_endpoint: &dyn endpoint_match::EndpointBasis = match &streamed {
            Some(streamed) => streamed,
            None => endpoint,
        };
        // The working precision of this evaluation (`digits + guard_digits`).
        // Transport is checked at `max(digits + 8, digits + guard_digits -
        // 10)` digits and the arithmetic guard digits are scratch: matched
        // endpoint constants are no more accurate than about this, whatever
        // the arithmetic precision.
        // A divergent bucket below it is a numerical zero (see
        // `frobenius::project_limit_terms_at_accuracy`).
        let (accuracy_bits, endpoint_check_digits) = endpoint_thresholds(options, ambiguity)?;
        // The endpoint basis at more bits, built only if a divergent bucket
        // fails at `pt`: an analytically zero basis entry shrinks with the
        // precision, a genuine pole does not. Refinement `n` (1 or 2, the
        // second only for a bucket the first changed by more than a factor
        // of two without settling it) is at
        // `pt + n max(pt / 2, 64)` bits, on the MPFR sums: an analytically
        // zero entry is an exact zero there or a residual that shrinks with
        // the precision (`frobenius::PreparedFrobenius::evaluate_refined`).
        let refined_endpoints = [std::cell::OnceCell::new(), std::cell::OnceCell::new()];
        // The refined bases are read until the projection ends, after their
        // evaluations' admissions: what they hold stays charged until then
        // (Review E6 H1: 93 MB a 142-master flow, uncounted).
        let refined_charges = std::cell::RefCell::new(Vec::new());
        let refine = |level: u32| -> Result<&frobenius::FrobeniusBasis> {
            let refined_endpoint = level
                .checked_sub(1)
                .and_then(|index| refined_endpoints.get(index as usize))
                .ok_or_else(|| Error::Limit(format!("no endpoint refinement {level}")))?;
            if let Some(basis) = refined_endpoint.get() {
                return Ok(basis);
            }
            let fine = Precision {
                bits: (pt.bits / 2)
                    .max(64)
                    .checked_mul(level)
                    .and_then(|added| pt.bits.checked_add(added))
                    .ok_or_else(|| Error::Limit("refined endpoint precision overflow".into()))?,
            };
            let parameters =
                ahash::HashMap::from_iter([(Atom::var(self.family.epsilon), fine.rational(eps))]);
            // A projection reads only the low orders of each column; the
            // recurrence is causal, so they are the same at any longer order.
            let order = frobenius::limit_projection_order(
                endpoint,
                &weights,
                self.family.epsilon,
                self.system.variable,
                options.series_order,
            );
            stage(&format!(
                "refining the physical endpoint expansion{} to check a divergent power (order {order} of {})",
                if level > 1 { " again" } else { "" },
                options.series_order
            ))?;
            // The preparation the endpoint basis was evaluated from, held
            // since then: the flow's cache may have returned its copy
            // meanwhile (a flow evaluated on two threads at once), and an
            // admitted phase does not wait for another thread to rebuild it.
            // It holds the endpoint basis's orders through `order` and the
            // transformation's span, with every logarithm power they have
            // there (`estimate::basis` counts one each: a third of the
            // 690,864 values of a 148-master refine).
            let span = matched_endpoint
                .orders()?
                .saturating_sub(options.series_order + 1);
            let values = streamed_bases::values_through(endpoint, order + 1 + span);
            let admitted = streamed_bases::admit_refined(context, values, n, fine)?;
            let mut basis = endpoint_preparation.evaluate_refined(fine, &parameters, order, context)?;
            self.lift_exponents(&mut basis, false)?;
            if let Some(charge) = streamed_bases::charge_full_endpoint(admitted, &basis) {
                refined_charges.borrow_mut().push(charge);
            }
            Ok(refined_endpoint.get_or_init(|| basis))
        };
        let values = if ordinary {
            let checked = endpoint_match::EndpointMatch {
                endpoint: matched_endpoint,
                compiled: &compiled,
                parameters: &transport_parameters,
                options: &transport_options,
                context,
                side: -direction,
                check_digits,
                ray: &ray,
            }
            .checked(
                &BoundaryData {
                    point: end,
                    values: transported.values,
                },
                |constants, reference| {
                    stage("extracting the dimensionally regulated physical limit")?;
                    weights
                        .iter()
                        .map(|weights| {
                            frobenius::project_limit_terms_at_accuracy(
                                endpoint,
                                constants,
                                Some(reference),
                                weights,
                                self.family.epsilon,
                                self.system.variable,
                                &transport_parameters,
                                endpoint_check_digits,
                                Some(&refine),
                                Some(accuracy_bits),
                            )
                        })
                        .collect()
                },
                stage,
            )?;
            resolve_projected_limits(checked.values, p, pt.bits, ambiguity)?
        } else {
            let constants = endpoint.match_values(&end, &transported.values, &parameters)?;
            let deficit = frobenius::defect::defect_deficit(
                &frobenius::defect::DefectRows::at_origin(pt, &compiled.polynomial_rows),
                endpoint,
                &transport_parameters,
                &constants,
                &end,
                &pt.tolerance(fallback_digits),
            )?;
            if deficit > 0.0 {
                return Err(Error::Accuracy(format!(
                    "the endpoint series misses its source equation by {deficit:.1} digits"
                )));
            }
            stage("extracting the dimensionally regulated physical limit")?;
            weights
                .iter()
                .map(|weights| {
                    frobenius::project_limit_at_digits(
                        endpoint,
                        &constants,
                        weights,
                        self.family.epsilon,
                        self.system.variable,
                        &parameters,
                        endpoint_check_digits,
                    )
                })
                .collect::<Result<Vec<_>>>()?
        };
        // The spectral arm needs neither endpoint basis.
        drop(refined_endpoints);
        drop(refined_charges);
        drop(streamed);
        drop(full_endpoint);
        drop(endpoint_charge);
        let arm = spectral
            .map(|prepared| {
                stage("transporting along the spectral arm")?;
                prepared.transport(p, &compiled, options, context)
            })
            .transpose()?;
        Ok((values, arm))
    }
}

/// The transport set-up of a flow, which does not depend on its infinity
/// basis: the compiled system, the outer start, the endpoint and the
/// nearer-match candidates from that start.
struct InfinitySetup {
    compiled: crate::ode::CompiledSystem,
    source_outer: symbolica::domains::float::Float,
    /// The endpoint expansion's convergence radius (transport trace only).
    source_inner: symbolica::domains::float::Float,
    /// Eight times the largest retained root (transport trace only).
    nominal_start: f64,
    check_digits: u32,
    fallback_digits: u32,
    infinity_rows: frobenius::defect::DefectRows,
    start: ComplexFloat,
    transport_options: FlowOptions,
    end: ComplexFloat,
    path: Vec<ComplexFloat>,
    candidate: Vec<infinity_match::MatchingPoints>,
    /// The path from a farther start on the same ray from which the
    /// candidates were planned when the outer start leaves them no room
    /// (`infinity_match::matching_room`); their waypoint indices refer to it.
    candidate_path: Option<Vec<ComplexFloat>>,
}

fn check_unmatched_infinity_constants(
    basis: &frobenius::FrobeniusBasis,
    constants: &[ComplexFloat],
    unmatched: &[usize],
) -> Result<()> {
    if constants.len() != basis.columns.len() {
        return Err(Error::InvalidInput(
            "boundary constant vector dimension".into(),
        ));
    }
    for &index in unmatched {
        if constants[index] != basis.precision.zero() {
            return Err(Error::Unsupported(format!(
                "unmatched sampled indicial sector {} has nonzero amplitude at auxiliary-mass infinity",
                basis.columns[index].exponent
            )));
        }
    }
    Ok(())
}

pub(crate) fn ensure_generic_indicial(
    basis: &frobenius::FrobeniusBasis,
    parameters: &ahash::HashMap<Atom, ComplexFloat>,
) -> Result<()> {
    frobenius::ensure_generic_exponents(
        &basis
            .columns
            .iter()
            .map(|column| &column.exponent)
            .collect::<Vec<_>>(),
        basis.precision,
        parameters,
    )
}

pub(crate) use crate::frobenius::project_limit;

pub fn evaluate_samples(
    prepared: &PreparedFlow,
    samples: &[Rational],
    options: &FlowOptions,
    boundary: &dyn BoundaryProvider,
    context: &RunContext,
) -> Result<Vec<Vec<ComplexFloat>>> {
    options.validate()?;
    let workers = SampleWorkers::new(options.workers)?;
    evaluate_samples_on(prepared, samples, options, boundary, context, &workers)
}

fn evaluate_samples_on(
    prepared: &PreparedFlow,
    samples: &[Rational],
    options: &FlowOptions,
    boundary: &dyn BoundaryProvider,
    context: &RunContext,
    workers: &SampleWorkers,
) -> Result<Vec<Vec<ComplexFloat>>> {
    if samples.iter().any(|v| v.is_zero()) {
        return Err(Error::InvalidInput(
            "epsilon samples must be nonzero".into(),
        ));
    }
    workers.map(samples, |(index, eps)| {
        context.emit(Progress::Sample {
            index,
            total: samples.len(),
        })?;
        prepared.evaluate(eps, options, boundary, context)
    })
}

/// Workers for the epsilon samples of a fit. One pool serves every refinement
/// attempt, so later grids reuse the same threads and their allocator arenas
/// instead of spawning a fresh pool per grid. A single worker runs on the
/// calling thread; option validation rejects a zero count. Several workers
/// run beside an allocator [`Trimmer`](crate::allocator::Trimmer), which
/// returns what their arenas free while the pool lives.
pub(crate) struct SampleWorkers {
    pool: Option<std::sync::Arc<rayon::ThreadPool>>,
    /// Held for its lifetime: it stops when the workers are dropped.
    _trimmer: Option<crate::allocator::Trimmer>,
}

impl SampleWorkers {
    pub(crate) fn new(workers: usize) -> Result<Self> {
        if workers <= 1 {
            return Ok(Self {
                pool: None,
                _trimmer: None,
            });
        }
        // Sample workers run symbolic matrix assembly, normalization, and
        // recursive boundary calls directly on their thread stacks; Linux's
        // default 2 MiB Rayon stack overflows on deep five-loop expressions
        // (matching `symbolic_dag::detached`'s 64 MiB stack).
        rayon::ThreadPoolBuilder::new()
            .num_threads(workers)
            .thread_name(|index| format!("rustflow-sample-{index}"))
            .stack_size(64 << 20)
            .build()
            .map(|pool| Self {
                pool: Some(std::sync::Arc::new(pool)),
                _trimmer: crate::allocator::Trimmer::start(),
            })
            .map_err(|e| Error::InvalidInput(e.to_string()))
    }

    pub(crate) fn pool(&self) -> Option<&rayon::ThreadPool> {
        self.pool.as_deref()
    }

    /// Let native searches of the fit in `context` use idle workers.
    pub(crate) fn share_with_native_searches(&self, context: &RunContext) {
        if let (Some(pool), Some(dags)) = (&self.pool, context.symbolic_dags()) {
            dags.attach_pool(pool);
        }
    }

    /// Evaluate every sample, collecting the results in sample order.
    pub(crate) fn map<T: Send>(
        &self,
        samples: &[Rational],
        evaluate: impl Fn((usize, &Rational)) -> Result<T> + Sync + Send,
    ) -> Result<Vec<T>> {
        match &self.pool {
            None => samples.iter().enumerate().map(evaluate).collect(),
            Some(pool) => pool.install(|| samples.par_iter().enumerate().map(evaluate).collect()),
        }
    }
}

fn has_linear_propagators(family: &IntegralFamily) -> bool {
    let quadratic = family.loops.len() * (family.loops.len() + 1) / 2;
    family
        .propagators
        .iter()
        .take(family.physical_propagators)
        .any(|d| {
            d.scalar_products.iter().take(quadratic).all(Atom::is_zero)
                && d.scalar_products
                    .iter()
                    .skip(quadratic)
                    .any(|a| !a.is_zero())
        })
}

pub fn solve_integrals(
    family: &IntegralFamily,
    targets: &[Integral],
    point: &KinematicPoint,
    last: i32,
    options: &FlowOptions,
    backend: &dyn ReductionBackend,
    context: &RunContext,
) -> Result<Vec<LaurentExpansion>> {
    options.validate()?;
    if targets.is_empty() {
        return Err(Error::InvalidInput("empty target list".into()));
    }
    // FT combines denominators directly, including linear ones. Its Schwinger
    // polynomial check below certifies the parameter domain before recursion;
    // it does not need the rank-one quadratic deformation used by AMF.
    if options.recursion == RecursionMode::Amf && has_linear_propagators(&family.at(point)) {
        let prepared = crate::linear::PreparedLinearFlow::new(
            family, targets, point, backend, options, context,
        )?;
        return fit_samples_refined(
            targets.len(),
            family.loops.len(),
            last,
            options,
            |samples, refined, workers| {
                workers.map(samples, |(index, epsilon)| {
                    context.emit(Progress::Sample {
                        index,
                        total: samples.len(),
                    })?;
                    Ok(prepared
                        .evaluate(epsilon, refined, backend, context)?
                        .values)
                })
            },
        );
    }
    if options.recursion == RecursionMode::Ft {
        let mut family = family.at(point);
        family.dimension = options.dimension;
        let evaluator = crate::ft::FtEvaluator::new(backend, context);
        return fit_samples_refined(
            targets.len(),
            family.loops.len(),
            last,
            options,
            |samples, refined, workers| {
                workers.map(samples, |(index, eps)| {
                    context.emit(Progress::Sample {
                        index,
                        total: samples.len(),
                    })?;
                    targets
                        .iter()
                        .map(|target| evaluator.evaluate(&family, target, eps, refined))
                        .collect::<Result<Vec<_>>>()
                })
            },
        );
    }
    if options.sampled_reduction && !options.refine_basis && family.loops.len() > 1 {
        // Every coordinate, refinement attempt and recursive child of this
        // fit shares one raw symbolic reduction graph per family.
        let dags = crate::reduction::SymbolicDags::for_workers(
            options.workers,
            crate::governor::budget_for(options)?,
        );
        let context = &context.with_symbolic_dags(&dags);
        let mut specialized = family.at(point);
        specialized.dimension = options.dimension;
        specialized.validate()?;
        for integral in targets {
            specialized.validate_integral(integral)?;
        }
        let terminal = vacuum_terminal_plan(&specialized, targets, options)?;
        let boundary = crate::recursive::RecursiveBoundary::new(backend, options, context);
        let leading = -2 * (family.loops.len() as i32);
        let batches = std::cell::Cell::new(0usize);
        return fit_sample_grids(
            targets.len(),
            leading,
            last,
            Some(family.loops.len()),
            options,
            context,
            |grids, workers| {
                release_search_memos(batches.replace(batches.get() + 1), context)?;
                let recovery =
                    RecoveryGrid::batch(options, leading, last, grids.iter().map(|g| g.slot));
                let batch = recovery
                    .iter()
                    .zip(grids)
                    .map(|(recovery, grid)| (recovery, grid.samples.as_slice()))
                    .collect::<Vec<_>>();
                RecoveryGrid::evaluate_batch(&batch, workers, context, |item| {
                    context.emit(Progress::Sample {
                        index: item.position,
                        total: item.total,
                    })?;
                    let boundary = boundary.sampled_coordinate_at(item.position, item.total);
                    Ok(evaluate_sampled_coordinate(
                        &specialized,
                        targets,
                        terminal.as_ref(),
                        item.epsilon,
                        &grids[item.grid].options,
                        backend,
                        &boundary,
                        context,
                        &mut recovery[item.grid].sample(),
                    )?
                    .values)
                })
            },
        );
    }
    let prepared = PreparedFlow::new(family, targets, point, backend, options, context)?;
    let boundary = crate::recursive::RecursiveBoundary::new(backend, options, context);
    solve_prepared(&prepared, last, options, &boundary, context)
}

enum VacuumTerminal {
    MixedBubbles(Vec<Vec<crate::mixed_bubbles::RadialTerm>>),
    DressedSunset(crate::massless_dressed_sunset::Plan),
    KiteSunset(crate::massless_kite_sunset::Plan),
    EqualMassBubbles(crate::equal_mass_bubble_terms::Plan),
}

fn vacuum_terminal_plan(
    family: &IntegralFamily,
    targets: &[Integral],
    options: &FlowOptions,
) -> Result<Option<VacuumTerminal>> {
    if family.dimension == 3
        && family.external.is_empty()
        && !options.skip_reduction
        && options.prescription == Prescription::PlusI0
        && matches!(options.mass_mode, MassMode::Auto | MassMode::Mass)
    {
        if let Some(terms) = crate::mixed_bubbles::plan(family, targets)? {
            return Ok(Some(VacuumTerminal::MixedBubbles(terms)));
        }
        if let Some(sunset) = crate::massless_dressed_sunset::plan(family, targets)? {
            return Ok(Some(VacuumTerminal::DressedSunset(sunset)));
        }
        if let Some(kite) = crate::massless_kite_sunset::plan(family, targets)? {
            return Ok(Some(VacuumTerminal::KiteSunset(kite)));
        }
        Ok(crate::equal_mass_bubble_terms::plan(family, targets)?
            .map(VacuumTerminal::EqualMassBubbles))
    } else {
        Ok(None)
    }
}

fn evaluate_vacuum_terminal(
    family: &IntegralFamily,
    terminal: Option<&VacuumTerminal>,
    epsilon: &Rational,
    options: &FlowOptions,
    context: &RunContext,
) -> Result<Option<Vec<ComplexFloat>>> {
    if let Some(plan) = terminal {
        let precision = Precision::decimal(options.digits + options.guard_digits)?;
        let (values, method) = match plan {
            VacuumTerminal::MixedBubbles(terms) => (
                crate::mixed_bubble_series::evaluate(
                    terms,
                    family.dimension,
                    epsilon,
                    precision,
                    context,
                )?,
                "evaluated mixed vacuum bubbles by radial integration",
            ),
            VacuumTerminal::DressedSunset(sunset) => (
                sunset.evaluate(epsilon, precision)?,
                "evaluated massless bubble insertions on an equal-mass vacuum sunset",
            ),
            VacuumTerminal::KiteSunset(kite) => (
                kite.evaluate(epsilon, precision)?,
                "evaluated a massless two-loop propagator against an equal-mass bubble",
            ),
            VacuumTerminal::EqualMassBubbles(bubbles) => (
                crate::mixed_bubble_series::evaluate_equal(
                    &bubbles.at_epsilon(epsilon)?,
                    family.dimension,
                    epsilon,
                    precision,
                    context,
                )?,
                "evaluated equal-mass and massless vacuum bubbles by radial integration",
            ),
        };
        if let Some(values) = values {
            context.emit(Progress::Stage {
                name: method.into(),
            })?;
            return Ok(Some(values));
        }
    }
    Ok(None)
}

#[allow(clippy::too_many_arguments)]
fn evaluate_sampled_coordinate(
    family: &IntegralFamily,
    targets: &[Integral],
    terminal: Option<&VacuumTerminal>,
    epsilon: &Rational,
    nominal: &FlowOptions,
    backend: &dyn ReductionBackend,
    boundary: &crate::recursive::RecursiveBoundary<'_>,
    context: &RunContext,
    retry: &mut SampleRetry<'_>,
) -> Result<crate::sample_checkpoint::SampleEvaluation> {
    if let Some(values) = evaluate_vacuum_terminal(family, terminal, epsilon, nominal, context)? {
        return Ok(values.into());
    }
    let compute = |options: &FlowOptions, boundary: &dyn BoundaryProvider| {
        PreparedFlow::new_at_epsilon(
            family,
            targets,
            &KinematicPoint::default(),
            backend,
            options,
            context,
            epsilon,
        )?
        .evaluate(epsilon, options, boundary, context)
    };
    match compute(nominal, boundary) {
        Ok(values) => Ok(values.into()),
        Err(error) => {
            let (values, recovery) = retry.evaluate(
                nominal,
                epsilon,
                targets.len(),
                context,
                |grid, root, boundary, working| {
                    crate::sample_checkpoint::recovery_source_key(
                        family, targets, epsilon, root, boundary, backend, working, grid,
                    )
                },
                |higher| {
                    // Exact region algebra does not depend on the recovery
                    // precision, so the recovery provider shares it.
                    let boundary = crate::recursive::RecursiveBoundary::new(
                        backend,
                        &higher.boundary,
                        context,
                    )
                    .sharing_regions(boundary);
                    compute(&higher.root, &boundary)
                },
                error,
            )?;
            Ok(crate::sample_checkpoint::SampleEvaluation {
                values,
                recovery: Some(recovery),
            })
        }
    }
}

pub fn solve_prepared(
    prepared: &PreparedFlow,
    last: i32,
    options: &FlowOptions,
    boundary: &dyn BoundaryProvider,
    context: &RunContext,
) -> Result<Vec<LaurentExpansion>> {
    fit_samples_refined(
        prepared.reduced.targets.len(),
        prepared.family.loops.len(),
        last,
        options,
        |samples, refined, workers| {
            evaluate_samples_on(prepared, samples, refined, boundary, context, workers)
        },
    )
}

/// Evaluate a sum of exact integral combinations, potentially from different
/// denominator completions or partial-fraction families. Coefficients are
/// applied at each exact nonzero epsilon sample before Laurent fitting. Their
/// epsilon poles extend the leading-power bound instead of being truncated.
pub fn solve_integral_combinations(
    groups: &[(IntegralFamily, crate::reduction::LinearCombination)],
    point: &KinematicPoint,
    last: i32,
    options: &FlowOptions,
    backend: &dyn ReductionBackend,
    context: &RunContext,
) -> Result<LaurentExpansion> {
    let groups = groups
        .iter()
        .map(|(family, terms)| (family.clone(), vec![terms.clone()]))
        .collect::<Vec<_>>();
    let mut values = solve_integral_projections(&groups, point, last, options, backend, context)?;
    Ok(values.remove(0))
}

/// Evaluate several exact linear projections together. Every family contributes
/// the same number of output rows, which are summed across families. Integral
/// targets shared by rows are evaluated once per epsilon sample, before any
/// projection is fitted. Empty rows contribute zero; weights remain exact
/// rational functions until numerical specialization.
pub fn solve_integral_projections(
    groups: &[(IntegralFamily, Vec<crate::reduction::LinearCombination>)],
    point: &KinematicPoint,
    last: i32,
    options: &FlowOptions,
    backend: &dyn ReductionBackend,
    context: &RunContext,
) -> Result<Vec<LaurentExpansion>> {
    solve_integral_projections_normalized(
        groups,
        point,
        last,
        options,
        backend,
        context,
        &Default::default(),
    )
}

/// Batched projections with explicitly registered algebraic roots and a common
/// analytic normalization. All factors are evaluated at each finite epsilon,
/// including during independent higher-precision refinement.
#[allow(clippy::too_many_arguments)]
pub fn solve_integral_projections_normalized(
    groups: &[(IntegralFamily, Vec<crate::reduction::LinearCombination>)],
    point: &KinematicPoint,
    last: i32,
    options: &FlowOptions,
    backend: &dyn ReductionBackend,
    context: &RunContext,
    factors: &crate::ProjectionFactors,
) -> Result<Vec<LaurentExpansion>> {
    solve_integral_projections_with_preparer(
        groups, point, last, options, backend, context, factors, None,
    )
}

/// Preparation is replaceable by a supplied closed connection; projection,
/// checkpointing, normalization and independent epsilon refinement stay shared.
pub(crate) type ProjectionPreparer<'a> =
    dyn Fn(&IntegralFamily, &[Integral], &FlowOptions, &RunContext) -> Result<PreparedFlow> + 'a;

#[allow(clippy::too_many_arguments)]
pub(crate) fn solve_integral_projections_with_preparer(
    groups: &[(IntegralFamily, Vec<crate::reduction::LinearCombination>)],
    point: &KinematicPoint,
    last: i32,
    options: &FlowOptions,
    backend: &dyn ReductionBackend,
    context: &RunContext,
    factors: &crate::ProjectionFactors,
    supplied_preparer: Option<&ProjectionPreparer<'_>>,
) -> Result<Vec<LaurentExpansion>> {
    options.validate()?;
    context.cancellation.check()?;
    // Sampled families and their recursive children share one raw symbolic
    // reduction graph per family across every coordinate of this fit.
    let dags = (options.sampled_reduction && !options.refine_basis)
        .then(|| crate::governor::budget_for(options))
        .transpose()?
        .map(|budget| crate::reduction::SymbolicDags::for_workers(options.workers, budget));
    let scoped;
    let context = if let Some(dags) = &dags {
        scoped = context.with_symbolic_dags(dags);
        &scoped
    } else {
        context
    };
    if supplied_preparer.is_some() && options.recursion != RecursionMode::Amf {
        return Err(Error::Unsupported(
            "a supplied auxiliary-mass connection requires AMF recursion".into(),
        ));
    }
    let factors = factors.at(point)?;
    let outputs = groups.first().map_or(0, |(_, rows)| rows.len());
    if outputs == 0 || groups.iter().any(|(_, rows)| rows.len() != outputs) {
        return Err(Error::InvalidInput(
            "integral projections require equal, nonzero output row counts".into(),
        ));
    }
    enum Preparation {
        Amf(PreparedFlow),
        Linear(crate::linear::PreparedLinearFlow),
        Sampled(Option<VacuumTerminal>),
        Ft,
    }
    let mut prepared = Vec::new();
    let mut leading = 0i32;
    for (family, rows) in groups {
        if supplied_preparer.is_some() && family.dimension != options.dimension {
            return Err(Error::InvalidInput(
                "supplied projection family dimension differs from evaluation dimension".into(),
            ));
        }
        let mut family = family.at(point);
        family.dimension = options.dimension;
        family.validate()?;
        if factors.roots.iter().any(|r| r.symbol == family.epsilon) {
            return Err(Error::InvalidInput(
                "projection root cannot be epsilon".into(),
            ));
        }
        let allowed = factors
            .roots
            .iter()
            .map(|r| Atom::var(r.symbol))
            .chain([
                Atom::var(family.epsilon),
                Atom::var(crate::family::imaginary_parameter()),
            ])
            .collect::<std::collections::BTreeSet<_>>();
        let mut targets = std::collections::BTreeSet::new();
        let mut coefficients = Vec::with_capacity(outputs);
        let bound = i32::try_from(family.loops.len())
            .ok()
            .and_then(|n| n.checked_mul(-2))
            .ok_or_else(|| Error::Limit("Laurent pole bound overflow".into()))?;
        leading = leading.min(bound);
        for terms in rows {
            let mut row = BTreeMap::new();
            for (integral, coefficient) in terms {
                family.validate_integral(integral)?;
                let coefficient = point.apply(coefficient).together().cancel();
                if coefficient.is_zero() {
                    continue;
                }
                let valuation =
                    projection_weight_valuation(&coefficient, family.epsilon, &allowed)?;
                leading = leading.min(
                    bound
                        .checked_add(valuation)
                        .ok_or_else(|| Error::Limit("weighted Laurent bound overflow".into()))?,
                );
                targets.insert(integral.clone());
                row.insert(integral.clone(), coefficient);
            }
            coefficients.push(row);
        }
        let integrals = targets.into_iter().collect::<Vec<_>>();
        if integrals.is_empty() {
            continue;
        }
        let coefficients = coefficients
            .into_iter()
            .map(|row| {
                integrals
                    .iter()
                    .map(|integral| row.get(integral).cloned().unwrap_or_default())
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let preparation = if let Some(prepare) = supplied_preparer {
            Preparation::Amf(prepare(&family, &integrals, options, context)?)
        } else if options.recursion == RecursionMode::Ft {
            Preparation::Ft
        } else if has_linear_propagators(&family) {
            Preparation::Linear(crate::linear::PreparedLinearFlow::new(
                &family,
                &integrals,
                &KinematicPoint::default(),
                backend,
                options,
                context,
            )?)
        } else if options.sampled_reduction && !options.refine_basis && family.loops.len() > 1 {
            Preparation::Sampled(vacuum_terminal_plan(&family, &integrals, options)?)
        } else {
            Preparation::Amf(PreparedFlow::new(
                &family,
                &integrals,
                &KinematicPoint::default(),
                backend,
                options,
                context,
            )?)
        };
        if let Preparation::Amf(flow) = &preparation {
            // The immutable prepared flow is shared by every sample below.
            // Validate its sealed declaration even when all samples are hits.
            flow.validate_supplied_contract(options)?;
        }
        prepared.push((family, integrals, coefficients, preparation));
    }
    let boundary = crate::recursive::RecursiveBoundary::new(backend, options, context);
    let ft = crate::ft::FtEvaluator::new(backend, context);
    let sampled_fit = prepared
        .iter()
        .any(|(_, _, _, preparation)| matches!(preparation, Preparation::Sampled(_)));
    let batches = std::cell::Cell::new(0usize);
    // A union retry assumes the nearest regulator singularity of the most
    // loops.
    let loops = prepared.iter().map(|(family, ..)| family.loops.len()).max();
    fit_sample_grids(
        outputs,
        leading,
        last,
        loops,
        options,
        context,
        |grids, workers| {
            release_search_memos(batches.replace(batches.get() + 1), context)?;
            let recovery =
                RecoveryGrid::batch(options, leading, last, grids.iter().map(|g| g.slot));
            let parameters = grids
                .iter()
                .map(|grid| {
                    let p = grid.precision()?;
                    Ok((p, factors.parameters(p)?))
                })
                .collect::<Result<Vec<_>>>()?;
            let evaluate = |item: sampled_recovery::BatchItem<'_>| {
                let epsilon = item.epsilon;
                let refined = &grids[item.grid].options;
                let recovery = &recovery[item.grid];
                let (p, root_parameters) = &parameters[item.grid];
                let p = *p;
                context.emit(Progress::Sample {
                    index: item.position,
                    total: item.total,
                })?;
                let sampled_boundary =
                    sampled_fit.then(|| boundary.sampled_coordinate_at(item.position, item.total));
                let boundary = sampled_boundary.as_ref().unwrap_or(&boundary);
                let mut sums = vec![p.zero(); outputs];
                let mut retry = recovery.sample();
                for (family, integrals, coefficients, preparation) in &prepared {
                    let values = match preparation {
                        Preparation::Sampled(terminal) => {
                            crate::sample_checkpoint::evaluate_sampled(
                                family,
                                integrals,
                                epsilon,
                                refined,
                                backend,
                                context,
                                recovery,
                                || {
                                    evaluate_sampled_coordinate(
                                        family,
                                        integrals,
                                        terminal.as_ref(),
                                        epsilon,
                                        refined,
                                        backend,
                                        boundary,
                                        context,
                                        &mut retry,
                                    )
                                },
                            )?
                        }
                        _ => crate::sample_checkpoint::evaluate(
                            family,
                            integrals,
                            epsilon,
                            refined,
                            backend,
                            match preparation {
                                Preparation::Amf(flow) => flow.source_identity(),
                                _ => None,
                            },
                            || match preparation {
                                Preparation::Amf(flow) => {
                                    flow.evaluate(epsilon, refined, boundary, context)
                                }
                                Preparation::Linear(flow) => {
                                    Ok(flow.evaluate(epsilon, refined, backend, context)?.values)
                                }
                                Preparation::Ft => integrals
                                    .iter()
                                    .map(|i| ft.evaluate(family, i, epsilon, refined))
                                    .collect::<Result<Vec<_>>>(),
                                Preparation::Sampled(_) => unreachable!(),
                            },
                        )?,
                    };
                    let mut parameters = root_parameters.clone();
                    parameters.insert(Atom::var(family.epsilon), p.rational(epsilon));
                    for (sum, row) in sums.iter_mut().zip(coefficients) {
                        for (coefficient, value) in row.iter().zip(&values) {
                            if !coefficient.is_zero() {
                                *sum =
                                    p.add(sum, &p.mul(&p.eval(coefficient, &parameters)?, value));
                            }
                        }
                    }
                }
                let normalization = factors.evaluate(epsilon, p)?;
                Ok(sums
                    .iter()
                    .map(|value| p.mul(value, &normalization))
                    .collect())
            };
            let batch = recovery
                .iter()
                .zip(grids)
                .map(|(recovery, grid)| (recovery, grid.samples.as_slice()))
                .collect::<Vec<_>>();
            if sampled_fit {
                RecoveryGrid::evaluate_batch(&batch, workers, context, evaluate)
            } else {
                // Unsampled preparations keep plain indexed collection.
                workers.share_with_native_searches(context);
                let items = batch_items(grids);
                let values = workers.map(&items.1, |(position, _)| evaluate(items.0[position]))?;
                Ok(regroup(grids, &items.0, values))
            }
        },
    )
}

/// The coordinates of a batch in feeding order (the last grid first) and
/// their regulator values.
fn batch_items(grids: &[FitGrid]) -> (Vec<sampled_recovery::BatchItem<'_>>, Vec<Rational>) {
    let total = grids.iter().map(|grid| grid.samples.len()).sum();
    let items = grids
        .iter()
        .enumerate()
        .rev()
        .flat_map(|(grid, fit)| {
            fit.samples
                .iter()
                .enumerate()
                .map(move |(index, epsilon)| (grid, index, epsilon))
        })
        .enumerate()
        .map(
            |(position, (grid, index, epsilon))| sampled_recovery::BatchItem {
                grid,
                index,
                position,
                total,
                epsilon,
            },
        )
        .collect::<Vec<_>>();
    let epsilons = items.iter().map(|item| item.epsilon.clone()).collect();
    (items, epsilons)
}

/// Values in feeding order, regrouped by grid and sample.
fn regroup<T>(
    grids: &[FitGrid],
    items: &[sampled_recovery::BatchItem<'_>],
    values: Vec<T>,
) -> Vec<Vec<T>> {
    let mut grouped = grids
        .iter()
        .map(|grid| Vec::with_capacity(grid.samples.len()))
        .collect::<Vec<_>>();
    for (item, value) in items.iter().zip(values) {
        debug_assert_eq!(grouped[item.grid].len(), item.index);
        grouped[item.grid].push(value);
    }
    grouped
}

/// Admit an exact specialized projection weight and retain its epsilon pole.
/// Shared by ordinary and cut projections before finite-sample multiplication.
pub(crate) fn projection_weight_valuation(
    coefficient: &Atom,
    epsilon: Symbol,
    allowed: &std::collections::BTreeSet<Atom>,
) -> Result<i32> {
    let mut symbols = Default::default();
    crate::family::scalar_symbols(coefficient.as_view(), &mut symbols)?;
    if !symbols.is_subset(allowed) {
        return Err(Error::InvalidInput(
            "projection coefficient has unsubstituted variables or unregistered roots".into(),
        ));
    }
    let encoded = crate::family::encode_complex(coefficient);
    let _: RationalPolynomial<IntegerRing, u16> = encoded
        .try_to_rational_polynomial(&Q, &Z, None)
        .map_err(|e| {
            Error::Unsupported(format!(
                "combination weights must be exact rational functions: {e}"
            ))
        })?;
    let expansion = encoded
        .series(epsilon, 0, 1)
        .map_err(|e| Error::Unsupported(e.to_string()))?;
    let valuation = if expansion.is_zero() {
        0
    } else {
        expansion
            .get_trailing_exponent()
            .to_string()
            .parse::<i32>()
            .map_err(|_| {
                Error::Unsupported("noninteger epsilon valuation in combination weight".into())
            })?
            .min(0)
    };
    Ok(valuation)
}

fn fit_samples_refined(
    targets: usize,
    loops: usize,
    last: i32,
    options: &FlowOptions,
    evaluate: impl Fn(&[Rational], &FlowOptions, &SampleWorkers) -> Result<Vec<Vec<ComplexFloat>>>,
) -> Result<Vec<LaurentExpansion>> {
    let leading = -2 * (loops as i32);
    fit_samples_with_attempt(
        targets,
        leading,
        last,
        Some(loops),
        options,
        |samples, refined, _, workers| evaluate(samples, refined, workers),
    )
}

pub(crate) fn fit_samples_refined_leading(
    targets: usize,
    leading: i32,
    last: i32,
    options: &FlowOptions,
    evaluate: impl Fn(&[Rational], &FlowOptions, &SampleWorkers) -> Result<Vec<Vec<ComplexFloat>>>,
) -> Result<Vec<LaurentExpansion>> {
    fit_samples_with_attempt(
        targets,
        leading,
        last,
        None,
        options,
        |samples, refined, _, workers| evaluate(samples, refined, workers),
    )
}

const FIT_ORDER_INCREMENT: usize = 16;

fn next_fit_digits(current: u32) -> Result<u32> {
    current
        .checked_add(32)
        .ok_or_else(|| Error::Limit("epsilon fit precision overflow".into()))
}

/// Working digits of a fit attempt. A refinement must be numerically
/// independent of the attempt it checks: it adds nodes, shrinks the exact
/// radius and transport terms, and uses strictly more arithmetic digits. A
/// profile that already rises governs; otherwise, as after a precision hint
/// overtook the profile, raise the previous attempt's digits.
fn fit_attempt_digits(profile_digits: u32, previous_digits: Option<u32>) -> Result<u32> {
    match previous_digits {
        Some(previous) if profile_digits <= previous => next_fit_digits(previous),
        _ => Ok(profile_digits),
    }
}

/// Before a later batch of fit grids (`batch > 0`), release the shared graph
/// table's search memos: they serve the first batch's builds, and later
/// batches only replay the graphs. Every sample worker is idle, so the freed
/// pages go back to the operating system at once (the trim after the
/// previous batch ran before this release).
fn release_search_memos(batch: usize, context: &RunContext) -> Result<()> {
    match context.symbolic_dags() {
        Some(dags) if batch > 0 => {
            dags.release_search_memos()?;
            crate::reduction::trim_allocator();
            Ok(())
        }
        _ => Ok(()),
    }
}

/// Fit through `evaluate(samples, refined options, grid index, workers)`,
/// evaluating the grids of a batch one after another. Fits whose coordinates
/// can share the sample workers use [`fit_sample_grids`] directly. `loops`
/// sets the nearest regulator singularity a union retry of a narrow pair
/// assumes (`epsilon::singularity_digits`); without it `1/10`.
fn fit_samples_with_attempt(
    targets: usize,
    leading: i32,
    last: i32,
    loops: Option<usize>,
    options: &FlowOptions,
    evaluate: impl Fn(
        &[Rational],
        &FlowOptions,
        usize,
        &SampleWorkers,
    ) -> Result<Vec<Vec<ComplexFloat>>>,
) -> Result<Vec<LaurentExpansion>> {
    fit_sample_grids(
        targets,
        leading,
        last,
        loops,
        options,
        &RunContext::default(),
        |grids, workers| {
            grids
                .iter()
                .map(|grid| evaluate(&grid.samples, &grid.options, grid.slot.index(), workers))
                .collect()
        },
    )
}

#[cfg(test)]
mod projection_tests;

#[cfg(test)]
mod ambiguity_tests {
    use super::*;

    fn divergence(target_digits: f64) -> frobenius::Divergence {
        frobenius::Divergence {
            message: String::new(),
            cancelled_digits: 0.0,
            excess_digits: 5.0,
            ambiguous: true,
            bucket: (Rational::from(-1), 0),
            amplitude_digits: target_digits,
            suppressed_digits: 0.0,
            scale_digits: 0.0,
            dominant: None,
        }
    }

    /// An ambiguous bucket is retried once at higher precision; a numerical
    /// zero that shrank with the added digits is accepted, a persistent
    /// amplitude is rejected, and none is ever accepted without a retry.
    #[test]
    fn ambiguous_buckets_are_retried_and_resolved_by_persistence() {
        // 10^-100 / eta, unchanged at higher precision: rejected.
        let persistent = Ambiguity::default();
        persistent.retry.set(true);
        assert_eq!(
            persistent.resolve(0, &divergence(-100.0), 400),
            Resolution::Retry
        );
        assert_eq!(
            persistent.resolve(0, &divergence(-100.3), 600),
            Resolution::Reject
        );
        // A rounding zero falls with the 60 added digits: accepted.
        let rounding = Ambiguity::default();
        rounding.retry.set(true);
        assert_eq!(
            rounding.resolve(0, &divergence(-90.0), 400),
            Resolution::Retry
        );
        assert_eq!(
            rounding.resolve(0, &divergence(-150.0), 600),
            Resolution::Zero
        );
        // Another target's bucket is judged on its own.
        assert_eq!(
            rounding.resolve(1, &divergence(-150.0), 600),
            Resolution::Retry
        );
        // Without a remaining retry nothing is accepted.
        let last = Ambiguity::default();
        assert_eq!(
            last.resolve(0, &divergence(-100.0), 400),
            Resolution::Reject
        );
        // A partial fall retries while it can, then rejects.
        let partial = Ambiguity::default();
        partial.retry.set(true);
        assert_eq!(
            partial.resolve(0, &divergence(-90.0), 400),
            Resolution::Retry
        );
        assert_eq!(
            partial.resolve(0, &divergence(-95.0), 600),
            Resolution::Retry
        );
        partial.retry.set(false);
        assert_eq!(
            partial.resolve(0, &divergence(-97.0), 800),
            Resolution::Reject
        );
    }

    /// A suppressed ambiguous bucket, far below its weights (D2603, epsilon =
    /// 1/50000, 9 masters), takes the retry at more working digits when
    /// first seen, rather than first persisting at more arithmetic digits; it
    /// is then a numerical zero only if it falls by half the added digits,
    /// and rejected if it persists. One first retried at more arithmetic
    /// digits, not yet suppressed, still asks for it once it persists
    /// suppressed. Without that retry it is rejected as before.
    #[test]
    fn suppressed_ambiguous_buckets_ask_once_for_more_working_digits() {
        let suppressed = |amplitude: f64| frobenius::Divergence {
            suppressed_digits: 67.0,
            ..divergence(amplitude)
        };
        let asked = || {
            let ambiguity = Ambiguity::default();
            ambiguity.working.set(true);
            ambiguity.retry.set(true);
            assert_eq!(
                ambiguity.resolve(0, &suppressed(-66.9), 900),
                Resolution::Working(transport_profile::AMBIGUOUS_WORKING_DIGITS)
            );
            // The retry loop takes it; it is the last attempt.
            ambiguity.working_retries.set(1);
            ambiguity.retry.set(false);
            ambiguity
        };
        // Twelve more working digits (40 bits): a fall of eight is a zero,
        // one of three is not, and a persistent bucket is rejected.
        assert_eq!(
            asked().resolve(0, &suppressed(-74.9), 940),
            Resolution::Zero
        );
        assert_eq!(
            asked().resolve(0, &suppressed(-69.9), 940),
            Resolution::Reject
        );
        assert_eq!(
            asked().resolve(0, &suppressed(-67.0), 940),
            Resolution::Reject
        );
        // First retried at more arithmetic digits, not yet suppressed: it
        // asks once it persists suppressed.
        let late = Ambiguity::default();
        late.working.set(true);
        late.retry.set(true);
        assert_eq!(late.resolve(0, &divergence(-66.9), 900), Resolution::Retry);
        assert_eq!(
            late.resolve(0, &suppressed(-66.9), 1010),
            Resolution::Working(transport_profile::AMBIGUOUS_WORKING_DIGITS)
        );
        // Never asked: a bucket not far below its weights, an evaluation
        // without the retry, and one that took it already, are retried at
        // more arithmetic digits and rejected when they persist; on the last
        // attempt nothing is retried.
        for (working, taken, divergence) in [
            (true, false, divergence(-66.9)),
            (false, false, suppressed(-66.9)),
            (true, true, suppressed(-66.9)),
        ] {
            let ambiguity = Ambiguity::default();
            ambiguity.working.set(working);
            ambiguity.working_retries.set(u32::from(taken));
            ambiguity.retry.set(true);
            assert_eq!(ambiguity.resolve(0, &divergence, 900), Resolution::Retry);
            assert_eq!(ambiguity.resolve(0, &divergence, 1010), Resolution::Reject);
        }
        let last = Ambiguity::default();
        last.working.set(true);
        assert_eq!(
            last.resolve(0, &suppressed(-66.9), 900),
            Resolution::Reject
        );
    }

    fn bucket_divergence(
        power: i64,
        ambiguous: bool,
        amplitude_digits: f64,
        excess_digits: f64,
    ) -> frobenius::Divergence {
        frobenius::Divergence {
            message: format!("bucket eta^{power}"),
            cancelled_digits: 0.0,
            excess_digits,
            ambiguous,
            bucket: (Rational::from(power), 0),
            amplitude_digits,
            suppressed_digits: 0.0,
            scale_digits: 0.0,
            dominant: None,
        }
    }

    fn limit_with(
        p: Precision,
        value: i64,
        divergences: Vec<frobenius::Divergence>,
    ) -> frobenius::ProjectedLimit {
        frobenius::ProjectedLimit {
            value: p.i(value),
            reference: None,
            scale: p.real(1),
            divergences,
        }
    }

    /// A shrinking ambiguous bucket must never hide a later genuine pole or
    /// persistent ambiguous bucket on the same target.
    #[test]
    fn resolved_ambiguous_bucket_never_hides_later_divergences_on_same_target() -> Result<()> {
        let p = Precision::decimal(40)?;
        // Counterexample 1: ambiguous (-2, 0) before a definite O(1) pole (-1, 0).
        let ambiguity = Ambiguity::default();
        ambiguity.retry.set(true);
        let result = resolve_projected_limits(
            vec![limit_with(
                p,
                7,
                vec![
                    bucket_divergence(-2, true, -90.0, 5.0),
                    bucket_divergence(-1, false, 0.0, 50.0),
                ],
            )],
            p,
            400,
            Some(&ambiguity),
        );
        assert!(matches!(result, Err(Error::Accuracy(_))), "{result:?}");

        // Counterexample 2: two ambiguous buckets on the same target; (-2, 0)
        // shrinks like rounding while (-1, 0) persists.
        let ambiguity = Ambiguity::default();
        ambiguity.retry.set(true);
        let attempt0 = resolve_projected_limits(
            vec![limit_with(
                p,
                7,
                vec![
                    bucket_divergence(-2, true, -90.0, 4.0),
                    bucket_divergence(-1, true, -100.0, 9.0),
                ],
            )],
            p,
            400,
            Some(&ambiguity),
        );
        assert!(
            matches!(attempt0, Err(Error::InsufficientPrecision { .. })),
            "{attempt0:?}"
        );
        let attempt1 = resolve_projected_limits(
            vec![limit_with(
                p,
                7,
                vec![
                    bucket_divergence(-2, true, -150.0, 4.0),
                    bucket_divergence(-1, true, -100.1, 9.0),
                ],
            )],
            p,
            600,
            Some(&ambiguity),
        );
        assert!(matches!(attempt1, Err(Error::Accuracy(_))), "{attempt1:?}");

        // When both ambiguous buckets shrink with the added precision, the
        // finite part is accepted.
        let both_shrink = Ambiguity::default();
        both_shrink.retry.set(true);
        assert!(matches!(
            resolve_projected_limits(
                vec![limit_with(
                    p,
                    7,
                    vec![
                        bucket_divergence(-2, true, -90.0, 4.0),
                        bucket_divergence(-1, true, -100.0, 9.0),
                    ],
                )],
                p,
                400,
                Some(&both_shrink),
            ),
            Err(Error::InsufficientPrecision { .. })
        ));
        both_shrink.retry.set(false);
        let values = resolve_projected_limits(
            vec![limit_with(
                p,
                7,
                vec![
                    bucket_divergence(-2, true, -150.0, 4.0),
                    bucket_divergence(-1, true, -160.0, 9.0),
                ],
            )],
            p,
            600,
            Some(&both_shrink),
        )?;
        assert_eq!(values, vec![p.i(7)]);
        Ok(())
    }

    /// Ambiguous buckets on several targets are recorded in the same pass and
    /// resolve together on one precision retry.
    #[test]
    fn ambiguous_buckets_across_targets_share_a_single_retry() -> Result<()> {
        let p = Precision::decimal(40)?;
        let ambiguity = Ambiguity::default();
        ambiguity.retry.set(true);
        let attempt0 = resolve_projected_limits(
            vec![
                limit_with(p, 11, vec![bucket_divergence(-1, true, -90.0, 3.0)]),
                limit_with(p, 13, vec![bucket_divergence(-2, true, -95.0, 12.0)]),
                limit_with(p, 17, vec![bucket_divergence(-1, true, -88.0, 5.0)]),
            ],
            p,
            400,
            Some(&ambiguity),
        );
        match attempt0 {
            Err(Error::InsufficientPrecision { minimum_bits, .. }) => {
                assert_eq!(
                    minimum_bits,
                    400 + transport_profile::bits_for_digits(12.0 + 8.0)
                );
            }
            other => panic!("expected combined retry, got {other:?}"),
        }
        // One retry suffices for all three targets even with no further retry.
        ambiguity.retry.set(false);
        let values = resolve_projected_limits(
            vec![
                limit_with(p, 11, vec![bucket_divergence(-1, true, -150.0, 3.0)]),
                limit_with(p, 13, vec![bucket_divergence(-2, true, -155.0, 12.0)]),
                limit_with(p, 17, vec![bucket_divergence(-1, true, -148.0, 5.0)]),
            ],
            p,
            600,
            Some(&ambiguity),
        )?;
        assert_eq!(values, vec![p.i(11), p.i(13), p.i(17)]);
        Ok(())
    }

    fn definite(
        amplitude_digits: f64,
        excess_digits: f64,
        suppressed_digits: f64,
    ) -> frobenius::Divergence {
        frobenius::Divergence {
            message: "uncancelled bucket eta^0 log^1".into(),
            cancelled_digits: 0.0,
            excess_digits,
            ambiguous: false,
            bucket: (Rational::zero(), 1),
            amplitude_digits,
            suppressed_digits,
            scale_digits: 0.0,
            dominant: Some((3, amplitude_digits)),
        }
    }

    fn working(retry: bool) -> Ambiguity {
        let ambiguity = Ambiguity::default();
        ambiguity.working.set(true);
        ambiguity.retry.set(retry);
        ambiguity
    }

    /// A definite bucket far below its weights at the largest constant (the
    /// D2603 boundary child: 3.27e-67 against 1.26e-69 allowed, 68.6 digits
    /// below its weights) asks once for more working digits; anything else
    /// definite is rejected at once, and nothing above the allowed noise is
    /// ever accepted.
    #[test]
    fn suppressed_definite_buckets_ask_once_for_more_working_digits() -> Result<()> {
        let p = Precision::decimal(40)?;
        let first = || vec![limit_with(p, 7, vec![definite(-66.5, 2.41, 68.6)])];
        let ambiguity = working(true);
        match resolve_projected_limits(first(), p, 500, Some(&ambiguity)) {
            Err(Error::InsufficientPrecision { minimum_bits, .. }) => {
                assert_eq!(minimum_bits, 500)
            }
            other => panic!("expected a working retry, got {other:?}"),
        }
        // Its 2.41 digits over the allowed noise at 1.5 working digits each,
        // and eight.
        assert_eq!(ambiguity.take_working_digits(), Some(12));
        assert_eq!(ambiguity.take_working_digits(), None);
        let options = FlowOptions {
            guard_digits: 83,
            ..FlowOptions::default()
        };
        ambiguity.take_working_retry(&options)?;
        assert_eq!(
            ambiguity.thresholds(),
            Some((
                transport_profile::working_precision(&options)?.bits,
                transport_profile::endpoint_check_digits(&options)?
            ))
        );
        // Below the allowed noise and 11 digits smaller at 37 more bits: a
        // numerical zero.
        let mut zero = definite(-77.5, -8.6, 79.6);
        zero.ambiguous = true;
        assert_eq!(
            resolve_projected_limits(
                vec![limit_with(p, 7, vec![zero])],
                p,
                537,
                Some(&ambiguity)
            )?,
            vec![p.i(7)]
        );

        // Still above the allowed noise after the retry: rejected, even with
        // a retry left, and never asks again.
        let persistent = working(true);
        assert!(matches!(
            resolve_projected_limits(first(), p, 500, Some(&persistent)),
            Err(Error::InsufficientPrecision { .. })
        ));
        assert_eq!(persistent.take_working_digits(), Some(12));
        persistent.take_working_retry(&options)?;
        let result = resolve_projected_limits(
            vec![limit_with(p, 7, vec![definite(-66.6, 2.3, 68.7)])],
            p,
            537,
            Some(&persistent),
        );
        match result {
            Err(Error::Accuracy(message)) => assert!(message.contains("persists"), "{message}"),
            other => panic!("expected a rejection, got {other:?}"),
        }
        assert_eq!(persistent.take_working_digits(), None);

        // Below the allowed noise but fallen by less than half the added
        // digits: never accepted. It is retried at more arithmetic precision
        // while a retry remains (Ambiguity::resolve), and rejected once none
        // does; it never asks for more working digits again.
        for retry_left in [true, false] {
            let stuck = working(true);
            assert!(resolve_projected_limits(first(), p, 500, Some(&stuck)).is_err());
            assert_eq!(stuck.take_working_digits(), Some(12));
            stuck.take_working_retry(&options)?;
            stuck.retry.set(retry_left);
            let mut barely = definite(-69.0, -0.1, 71.1);
            barely.ambiguous = true;
            let result =
                resolve_projected_limits(vec![limit_with(p, 7, vec![barely])], p, 537, Some(&stuck));
            if retry_left {
                assert!(
                    matches!(result, Err(Error::InsufficientPrecision { .. })),
                    "{result:?}"
                );
            } else {
                assert!(matches!(result, Err(Error::Accuracy(_))), "{result:?}");
            }
            assert_eq!(stuck.take_working_digits(), None);
        }

        // Rejected at once: a bucket near its weights' size (a pole of a
        // constant like the largest), a projection that cannot retry at more
        // working digits (Feynman-parameter integrals), and the last attempt.
        for (ambiguity, divergence) in [
            (working(true), definite(-1.0, 70.0, 3.0)),
            (Ambiguity::default(), definite(-66.5, 2.41, 68.6)),
            (working(false), definite(-66.5, 2.41, 68.6)),
        ] {
            ambiguity.retry.set(ambiguity.retry.get() || !ambiguity.working.get());
            assert!(matches!(
                resolve_projected_limits(
                    vec![limit_with(p, 7, vec![divergence])],
                    p,
                    500,
                    Some(&ambiguity)
                ),
                Err(Error::Accuracy(_))
            ));
            assert_eq!(ambiguity.take_working_digits(), None);
        }

        // Another target's genuine divergence takes precedence and leaves no
        // request behind.
        let mixed = working(true);
        assert!(matches!(
            resolve_projected_limits(
                vec![
                    limit_with(p, 7, vec![definite(-66.5, 2.41, 68.6)]),
                    limit_with(p, 9, vec![definite(-1.0, 70.0, 3.0)]),
                ],
                p,
                500,
                Some(&mixed)
            ),
            Err(Error::Accuracy(_))
        ));
        assert_eq!(mixed.take_working_digits(), None);
        Ok(())
    }

    /// D2603 at epsilon = 3/100000: a definite power-(-1), log-0 bucket of
    /// 2.38e-527 against an allowed 5.11e-594 lies only 3.3 digits below its
    /// weights at the largest constant, but 526.6 below the projection's
    /// scale. It asks for more working digits, 109 (its 66.7 digits over the
    /// allowed noise at 1.5 working digits each, and eight), and is then
    /// accepted only as a
    /// numerical zero below the allowed noise, fallen by at least half the
    /// added digits; it is rejected if it persists. A bucket as far above
    /// its allowed noise but within 20 digits of the scale (of one, or of a
    /// larger finite part) is a genuine divergence, rejected at once.
    #[test]
    fn a_negligible_definite_bucket_asks_once_for_more_working_digits() -> Result<()> {
        let p = Precision::decimal(40)?;
        let first = || vec![limit_with(p, 7, vec![definite(-526.6, 66.67, 3.33)])];
        let options = FlowOptions {
            guard_digits: 83,
            ..FlowOptions::default()
        };
        let retried = |ambiguity: &Ambiguity| -> Result<()> {
            match resolve_projected_limits(first(), p, 500, Some(ambiguity)) {
                Err(Error::InsufficientPrecision {
                    minimum_bits,
                    context,
                }) => {
                    assert_eq!(minimum_bits, 500);
                    assert!(
                        context.contains("[3.3 digits below its weights at the largest constant, 526.6 digits below the scale;"),
                        "{context}"
                    );
                }
                other => panic!("expected a working retry, got {other:?}"),
            }
            assert_eq!(ambiguity.take_working_digits(), Some(109));
            ambiguity.take_working_retry(&options)
        };
        // A numerical zero at 249 more bits: accepted.
        let ambiguity = working(true);
        retried(&ambiguity)?;
        let mut zero = definite(-602.0, -8.0, 3.3);
        zero.ambiguous = true;
        assert_eq!(
            resolve_projected_limits(vec![limit_with(p, 7, vec![zero])], p, 749, Some(&ambiguity))?,
            vec![p.i(7)]
        );
        // Persisting above the allowed noise: rejected, never asks again.
        let persistent = working(true);
        retried(&persistent)?;
        match resolve_projected_limits(
            vec![limit_with(p, 7, vec![definite(-526.5, 66.7, 3.3)])],
            p,
            749,
            Some(&persistent),
        ) {
            Err(Error::Accuracy(message)) => assert!(message.contains("persists"), "{message}"),
            other => panic!("expected a rejection, got {other:?}"),
        }
        assert_eq!(persistent.take_working_digits(), None);
        // Below the allowed noise but fallen by less than half the added
        // digits, with no retry left: rejected.
        let stuck = working(true);
        retried(&stuck)?;
        stuck.retry.set(false);
        let mut barely = definite(-560.0, -1.0, 3.3);
        barely.ambiguous = true;
        assert!(matches!(
            resolve_projected_limits(vec![limit_with(p, 7, vec![barely])], p, 749, Some(&stuck)),
            Err(Error::Accuracy(_))
        ));
        // Genuine: 1e-5 beside a unit scale, and 1 beside a scale of 1e15,
        // are rejected at once and ask for nothing.
        let mut large_scale = definite(0.0, 60.0, 3.3);
        large_scale.scale_digits = 15.0;
        for divergence in [definite(-5.0, 60.0, 3.3), large_scale] {
            let genuine = working(true);
            assert!(matches!(
                resolve_projected_limits(vec![limit_with(p, 7, vec![divergence])], p, 500, Some(&genuine)),
                Err(Error::Accuracy(_))
            ));
            assert_eq!(genuine.take_working_digits(), None);
        }
        Ok(())
    }

    /// The boundary match of one component whose two coefficients of the
    /// same constant, 7, differ by `5 10^-(digits + 1)` relative, `digits`
    /// following the working digits; judged at check digits that grow with
    /// them too, as `recursive::boundary_constraint_digits` does.
    fn boundary_match(options: &FlowOptions, accurate: Option<i64>) -> Result<Vec<ComplexFloat>> {
        let p = Precision::decimal(160)?;
        let basis = frobenius::FrobeniusBasis {
            precision: p,
            columns: vec![frobenius::FrobeniusColumn {
                exponent: Atom::num(0),
                coefficients: vec![vec![vec![p.i(1)]], vec![vec![p.i(1)]]],
            }],
        };
        let added = i64::from(options.guard_digits) - 83;
        let digits = accurate.unwrap_or(68 + added);
        let delta = p.mul(&p.i(5), &p.powi(&p.i(10), -(digits + 1)));
        let data = vec![vec![crate::boundary::RegionBoundary {
            exponent: Atom::num(0),
            coefficients: vec![p.i(7), p.mul(&p.i(7), &p.add(&p.i(1), &delta))],
        }]];
        let planned = 71 + added as u32;
        crate::recursive::match_region_constants(&basis, &data, planned, None).map(|(constants, _)| constants)
    }

    /// Step 3 (D2603 at epsilon = 1/187500, whose whole sample was
    /// recomputed after "inconsistent asymptotic boundary constraints ... max
    /// relative residual 1.670e-68, tolerance 1.000e-71"): a boundary match
    /// whose residual lies far below its terms takes the evaluation's first
    /// retry at more working digits, by 1.5 working digits per digit of its
    /// excess over the tolerance and eight (13), and the retry's match is
    /// judged at the check digits of the attempt before (71), not at the 84
    /// its working digits plan, nor
    /// fewer. A genuine inconsistency (7 against 8) fails at once, a
    /// precision-limited match that persists after the retry fails, and
    /// either returns from the flow as the plain inconsistency.
    #[test]
    fn a_precision_limited_boundary_match_is_repeated_at_more_working_digits() -> Result<()> {
        let options = FlowOptions {
            guard_digits: 83,
            ..FlowOptions::default()
        };
        let run = |accurate: Option<i64>, genuine: bool| {
            let ambiguity = Ambiguity::default();
            ambiguity.working.set(true);
            let attempts = std::cell::RefCell::new(Vec::new());
            let messages = std::cell::RefCell::new(Vec::new());
            let result = precision_retries(
                std::borrow::Cow::Borrowed(&options),
                &ambiguity,
                |options, ambiguity| {
                    attempts.borrow_mut().push((options.guard_digits, ambiguity.match_digits()));
                    crate::recursive::with_kept_match_digits(ambiguity.match_digits(), || {
                        if genuine {
                            let p = Precision::decimal(160)?;
                            let basis = frobenius::FrobeniusBasis {
                                precision: p,
                                columns: vec![frobenius::FrobeniusColumn {
                                    exponent: Atom::num(0),
                                    coefficients: vec![vec![vec![p.i(1)]], vec![vec![p.i(1)]]],
                                }],
                            };
                            let data = vec![vec![crate::boundary::RegionBoundary {
                                exponent: Atom::num(0),
                                coefficients: vec![p.i(7), p.i(8)],
                            }]];
                            crate::recursive::match_region_constants(&basis, &data, 71, None)
                                .map(|(constants, _)| constants)
                        } else {
                            boundary_match(options, accurate)
                        }
                    })
                },
                |message| {
                    messages.borrow_mut().push(message);
                    Ok(())
                },
                || ("boundary".into(), 0.0, 1),
            );
            (result, attempts.into_inner(), messages.into_inner())
        };
        // Repeated at 13 more working digits and matched at 71 check digits.
        let (result, attempts, messages) = run(None, false);
        let constants = result?;
        let p = Precision::decimal(160)?;
        assert!(p.close(&constants[0], &p.i(7), 75), "{constants:?}");
        assert_eq!(attempts, vec![(83, None), (96, Some(71))]);
        assert_eq!(messages.len(), 1);
        assert!(
            messages[0].starts_with("retrying the auxiliary-mass solution at 116 working digits (13 more) with 0 arithmetic guard digits, keeping the endpoint thresholds and the boundary match's 71 check digits of the attempt before (precision-limited boundary match [71 check digits, 2.70 digits over, 68.3 digits below its terms]: inconsistent asymptotic boundary constraints (1 of 2 equations violated;"),
            "{}",
            messages[0]
        );
        // At the 84 digits the retry plans, its data would not match.
        let retry = transport_profile::working_retry_options(&options, 13, 0)?;
        assert!(crate::recursive::with_kept_match_digits(None, || boundary_match(&retry, None)).is_err());
        assert!(crate::recursive::with_kept_match_digits(Some(71), || boundary_match(&retry, None)).is_ok());
        // Persisting at the same residual: rejected after the retry, and
        // returned unmarked from the flow.
        let (result, attempts, messages) = run(Some(68), false);
        assert_eq!(attempts, vec![(83, None), (96, Some(71))]);
        assert_eq!(messages.len(), 1);
        let error = result.expect_err("a persisting residual");
        assert!(crate::recursive::match_shortfall(&error).is_some(), "{error}");
        match crate::recursive::unmarked(error) {
            Error::Numerical(message) => {
                assert!(message.starts_with("inconsistent asymptotic boundary constraints (1 of 2 equations violated;"), "{message}")
            }
            other => panic!("{other:?}"),
        }
        // A genuine inconsistency fails at once, unmarked.
        let (result, attempts, messages) = run(None, true);
        assert_eq!(attempts, vec![(83, None)]);
        assert!(messages.is_empty());
        match result {
            Err(Error::Numerical(message)) => {
                assert!(message.starts_with("inconsistent asymptotic boundary constraints (1 of 2 equations violated;"), "{message}")
            }
            other => panic!("{other:?}"),
        }
        // Where the retry at more working digits was taken (by a bucket), or
        // no retry is open, a precision-limited match fails at once.
        let taken = Ambiguity::default();
        taken.working.set(true);
        taken.take_working_retry(&options)?;
        let calls = std::cell::Cell::new(0);
        let result = precision_retries(
            std::borrow::Cow::Borrowed(&options),
            &taken,
            |options, _| {
                calls.set(calls.get() + 1);
                boundary_match(options, Some(68))
            },
            |_| Ok(()),
            || ("boundary".into(), 0.0, 1),
        );
        assert_eq!(calls.get(), 1);
        assert!(crate::recursive::match_shortfall(&result.expect_err("no retry")).is_some());
        Ok(())
    }

    /// One ordinary evaluation through the real endpoint projection and the
    /// retry loop: two masters, a finite weight on the first and `1/eta` on
    /// the second, whose constant is zero analytically. It is matched at
    /// `options` as `10^-noise(options)` of the first. Returns the outcome
    /// and the endpoint tolerance of every attempt.
    fn evaluate_divergent_flow(
        noise: impl Fn(&FlowOptions) -> i64,
    ) -> (Result<Vec<ComplexFloat>>, Vec<String>) {
        let eta = symbol!("working_retry_tests::eta");
        let epsilon = symbol!("working_retry_tests::eps");
        let options = FlowOptions {
            guard_digits: 83,
            ..FlowOptions::default()
        };
        let ambiguity = Ambiguity::default();
        ambiguity.working.set(true);
        let attempts = std::cell::RefCell::new(Vec::new());
        let result = precision_retries(
            std::borrow::Cow::Borrowed(&options),
            &ambiguity,
            |options, ambiguity| {
                let evaluation = options.digits + options.guard_digits + options.arithmetic_guard_digits;
                let pt = Precision::decimal(transport_profile::transport_digits(options, evaluation))?;
                let column = |entries: [i64; 2]| frobenius::FrobeniusColumn {
                    exponent: Atom::num(0),
                    coefficients: vec![
                        vec![entries.iter().map(|v| pt.i(*v)).collect()],
                        vec![vec![pt.zero(), pt.zero()]],
                    ],
                };
                let basis = frobenius::FrobeniusBasis {
                    columns: vec![column([1, 0]), column([0, 1])],
                    precision: pt,
                };
                let zero = pt.powi(&pt.i(10), -noise(options));
                let constants = [pt.i(1), zero];
                let (accuracy_bits, check_digits) = endpoint_thresholds(options, Some(ambiguity))?;
                attempts
                    .borrow_mut()
                    .push(format!("{:.2e}", pt.tolerance(check_digits).to_f64()));
                let limit = frobenius::project_limit_terms_at_accuracy(
                    &basis,
                    &constants,
                    Some(&constants),
                    &[Atom::one(), Atom::one() / Atom::var(eta)],
                    epsilon,
                    eta,
                    &ahash::HashMap::default(),
                    check_digits,
                    None,
                    Some(accuracy_bits),
                )?;
                resolve_projected_limits(vec![limit], pt, pt.bits, Some(ambiguity))
            },
            |_| Ok(()),
            || (String::new(), 0.0, 2),
        );
        (result, attempts.into_inner())
    }

    /// A numerical zero matched from transported values, 24 digits worse
    /// than the transport check digits (`digits + guard_digits - 10`): at
    /// 103 working digits it lies two digits above the allowed noise
    /// (`10^-71`) and is definite. The one retry at 11 more working digits
    /// shrinks it by as many, below the same allowed noise, and the
    /// evaluation succeeds with its finite part; no outer retry is needed.
    #[test]
    fn a_numerical_zero_above_the_allowed_noise_passes_after_more_working_digits() -> Result<()> {
        let (result, tolerances) = evaluate_divergent_flow(|options| {
            i64::from(options.digits + options.guard_digits - 10) - 24
        });
        let values = result?;
        assert_eq!(values.len(), 1);
        let p = Precision::decimal(40)?;
        assert!(p.close(&values[0], &p.i(1), 30), "{values:?}");
        // Exactly one retry, judged by the first attempt's tolerance.
        assert_eq!(tolerances, vec!["1.00e-71", "1.00e-71"]);
        Ok(())
    }

    /// A genuine tiny divergence (a constant of `10^-50`, at any precision)
    /// is retried once at more working digits, stays above the allowed
    /// noise and is rejected with its own message.
    #[test]
    fn a_genuine_tiny_divergence_stays_above_the_allowed_noise_and_fails() {
        let (result, tolerances) = evaluate_divergent_flow(|_| 50);
        match result {
            Err(Error::Accuracy(message)) => {
                assert!(
                    message.starts_with(
                        "uncancelled physical endpoint divergence at power -1, log 0: coefficient norm 1.00e-50"
                    ),
                    "{message}"
                );
                assert!(message.contains("tolerance 1.00e-71"), "{message}");
                assert!(message.contains("persists"), "{message}");
            }
            other => panic!("expected an accuracy failure, got {other:?}"),
        }
        assert_eq!(tolerances, vec!["1.00e-71", "1.00e-71"]);
    }

    /// A numerical zero below the allowed noise but far above the working
    /// precision's rounding (ambiguous), far below its weights, which more
    /// arithmetic digits would leave where it is: the retry at twelve more
    /// working digits, taken at once, sees it fall by twelve, and the
    /// evaluation succeeds after one retry, judged by the first attempt's
    /// tolerance.
    #[test]
    fn a_suppressed_ambiguous_numerical_zero_passes_after_one_retry_at_more_working_digits()
    -> Result<()> {
        let (result, tolerances) = evaluate_divergent_flow(|options| {
            i64::from(options.digits + options.guard_digits - 10) - 15
        });
        let values = result?;
        let p = Precision::decimal(40)?;
        assert!(p.close(&values[0], &p.i(1), 30), "{values:?}");
        assert_eq!(tolerances, vec!["1.00e-71", "1.00e-71"]);
        Ok(())
    }

    /// A genuine pole below the allowed noise (a constant of `10^-80` at any
    /// precision) persists at more working digits, and is rejected after that
    /// one retry.
    #[test]
    fn an_ambiguous_genuine_pole_persists_at_more_working_digits_and_fails() {
        let (result, tolerances) = evaluate_divergent_flow(|_| 80);
        match result {
            Err(Error::Accuracy(message)) => {
                assert!(
                    message.starts_with(
                        "unresolved physical endpoint divergence at power -1, log 0: coefficient norm 1.00e-80"
                    ),
                    "{message}"
                );
                assert!(message.contains("persists at"), "{message}");
            }
            other => panic!("expected an accuracy failure, got {other:?}"),
        }
        assert_eq!(tolerances, vec!["1.00e-71", "1.00e-71"]);
    }

    /// A numerical zero 40 digits above the allowed noise that falls only
    /// 0.55 digits per working digit, as D2603's 66-master buckets did: the
    /// first retry, sized for a fall of 2/3 per digit, leaves it three
    /// digits above the allowed noise; the follow-up, sized from the fall it
    /// measured, takes it below and it falls by more than half the added
    /// digits there, so the evaluation succeeds. Every attempt is judged by
    /// the first one's tolerance.
    #[test]
    fn a_numerical_zero_falling_at_half_a_digit_per_working_digit_passes_after_a_follow_up()
    -> Result<()> {
        let (result, tolerances) = evaluate_divergent_flow(|options| {
            31 + i64::from(options.digits + options.guard_digits - 103) * 55 / 100
        });
        let values = result?;
        let p = Precision::decimal(40)?;
        assert!(p.close(&values[0], &p.i(1), 30), "{values:?}");
        assert_eq!(tolerances, vec!["1.00e-71", "1.00e-71", "1.00e-71"]);
        Ok(())
    }

    /// A bucket that falls by less than half the added working digits could
    /// never pass the numerical-zero rule: after the first retry it is
    /// rejected at once, with no follow-up. One that stops falling after
    /// the follow-up is rejected after it: no third retry at more working
    /// digits, and no attempt beyond the evaluation's retries.
    #[test]
    fn a_slow_or_stalled_fall_is_rejected_without_further_working_retries() {
        for (noise, attempts) in [
            (
                Box::new(|options: &FlowOptions| {
                    31 + i64::from(options.digits + options.guard_digits - 103) * 45 / 100
                }) as Box<dyn Fn(&FlowOptions) -> i64>,
                2,
            ),
            (
                Box::new(|options: &FlowOptions| {
                    31 + (i64::from(options.digits + options.guard_digits - 103) * 55 / 100).min(37)
                }),
                3,
            ),
        ] {
            let (result, tolerances) = evaluate_divergent_flow(noise);
            match result {
                Err(Error::Accuracy(message)) => {
                    assert!(
                        message.starts_with("uncancelled physical endpoint divergence at power -1, log 0"),
                        "{message}"
                    );
                    assert!(message.contains("persists"), "{message}");
                }
                other => panic!("expected an accuracy failure, got {other:?}"),
            }
            assert_eq!(tolerances, vec!["1.00e-71"; attempts]);
        }
    }

    /// The follow-up is sized from the measured falls: to end two digits
    /// below the allowed noise at the rate the bucket closed on it, and to
    /// fall one digit more than half the added digits; none for a fall of at
    /// most half a digit per working digit, an allowed noise that fell as
    /// fast, no added digits, an unresolved bucket before, or more than the
    /// cap.
    #[test]
    fn the_follow_up_is_sized_from_the_measured_fall_and_capped() {
        let seen = |amplitude: f64, excess: Option<f64>, working: u32| Seen {
            target: 0,
            bucket: (Rational::from(-1), 0),
            amplitude,
            excess,
            bits: 500,
            working,
        };
        // An allowed noise of 1e-102 throughout.
        let before = seen(-31.0, Some(71.0), 103);
        // 1.0 per digit: 3 over, so five more digits.
        assert_eq!(follow_up_digits(&before, -99.0, 3.0, 171), Some(5));
        // 0.75 per digit and 20 over: 30.
        assert_eq!(follow_up_digits(&before, -82.0, 20.0, 171), Some(30));
        // Half a digit per digit or less, or a growing bucket: none.
        assert_eq!(follow_up_digits(&before, -65.0, 37.0, 171), None);
        assert_eq!(follow_up_digits(&before, -30.0, 72.0, 171), None);
        // No added working digits, or an unresolved bucket before: none.
        assert_eq!(follow_up_digits(&before, -68.0, 34.0, 103), None);
        assert_eq!(follow_up_digits(&seen(-31.0, None, 103), -99.0, 3.0, 171), None);
        // An allowed noise of 1e-70: 0.544 per digit and 2 over, where the
        // half-digit rule needs 23.
        let near = seen(-31.0, Some(39.0), 103);
        assert_eq!(follow_up_digits(&near, -68.0, 2.0, 171), Some(23));
        // Just above half a digit per digit the half-digit rule needs more
        // than the cap: none.
        assert_eq!(follow_up_digits(&near, -65.2, 4.8, 171), None);
        // D2603's negligible bucket (25 masters, epsilon = 1/100000) fell
        // from 3.81e-307 to 2.55e-522 at 108 more working digits, its allowed
        // noise as fast: 66.2 digits over both times, no follow-up. Had it
        // closed by 56.2 digits, 24 more would end it two below.
        let negligible = seen(-306.42, Some(66.2), 101);
        assert_eq!(follow_up_digits(&negligible, -521.59, 66.2, 209), None);
        assert_eq!(follow_up_digits(&negligible, -521.59, 10.0, 209), Some(24));
        // Closing too slowly for the cap: none.
        assert_eq!(follow_up_digits(&negligible, -521.59, 40.0, 209), None);
        // The first retry is capped too.
        assert_eq!(working_digits_over(2.0), 11);
        assert_eq!(working_digits_over(40.0), 68);
        assert_eq!(
            working_digits_over(1e6),
            transport_profile::MAXIMUM_WORKING_RETRY_DIGITS
        );
        assert_eq!(
            working_digits_over(f64::INFINITY),
            transport_profile::MAXIMUM_WORKING_RETRY_DIGITS
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn balanced_laurent_reconstruction_verifies_poles_and_positive_orders() -> Result<()> {
        // The narrow window epsilon^-2..2 (12 nodes) misses the fourth-order
        // pole; its union fit finds it and the next pair fits epsilon^-4..2.
        for (epsilon_fit, expected_calls) in [
            (EpsilonFitDesign::Wide, vec![16, 16]),
            (EpsilonFitDesign::default(), vec![12, 12, 16, 16]),
        ] {
            let calls = std::cell::RefCell::new(Vec::new());
            let options = FlowOptions {
                digits: 20,
                guard_digits: 24,
                epsilon_fit,
                ..Default::default()
            };
            let fits = fit_samples_refined_leading(1, -4, 2, &options, |samples, refined, _| {
                let p = Precision::decimal(refined.digits + refined.guard_digits)?;
                assert!(samples.iter().any(|value| value < &Rational::zero()));
                calls.borrow_mut().push(samples.len());
                // epsilon^-4/(1-epsilon) has every coefficient equal to one.
                Ok(samples
                    .iter()
                    .map(|sample| {
                        let epsilon = p.rational(sample);
                        vec![p.div(
                            &p.i(1),
                            &p.mul(&p.powi(&epsilon, 4), &p.sub(&p.i(1), &epsilon)),
                        )]
                    })
                    .collect())
            })?;
            assert_eq!(fits[0].verified_digits, Some(20));
            assert!(fits[0].validation_samples > 0);
            assert_eq!(*calls.borrow(), expected_calls);
            let p = Precision::decimal(100)?;
            for power in -4..=2 {
                assert!(p.close(&fits[0].coefficients[&power], &p.i(1), 20));
            }
        }
        Ok(())
    }

    #[test]
    fn narrower_margin_verifies_the_full_four_loop_pole_with_independent_grids() -> Result<()> {
        let options = FlowOptions {
            epsilon_fit: EpsilonFitDesign::Wide,
            interpolation_margin_digits: 32,
            ..Default::default()
        };
        let profiles = std::cell::RefCell::new(Vec::new());
        let fits = fit_samples_refined(1, 4, 0, &options, |samples, refined, _| {
            let working_digits = refined.digits + refined.guard_digits;
            profiles.borrow_mut().push((samples.len(), working_digits));
            let p = Precision::decimal(working_digits)?;
            Ok(samples
                .iter()
                .map(|sample| {
                    let epsilon = p.rational(sample);
                    let regular = p.sub(&p.i(1), &p.scale(&epsilon, 7, 1));
                    vec![p.div(&p.i(1), &p.mul(&p.powi(&epsilon, 8), &regular))]
                })
                .collect())
        })?;
        // The second grid follows its own profile, which already adds 24
        // digits to the first fit's.
        assert_eq!(profiles.into_inner(), [(16, 92), (16, 116)]);
        let fit = &fits[0];
        assert_eq!(fit.verified_digits, Some(20));
        assert_eq!(fit.validation_samples, 16);
        assert_eq!(fit.samples, 16);
        let p = Precision::decimal(100)?;
        for power in -8..=0 {
            let expected = p.i(7_i64.pow((power + 8) as u32));
            assert!(p.close(&fit.coefficients[&power], &expected, 20));
        }
        Ok(())
    }

    #[test]
    fn balanced_laurent_fits_retain_zeros_and_tiny_relative_coefficients() -> Result<()> {
        let options = FlowOptions {
            digits: 20,
            guard_digits: 24,
            ..Default::default()
        };
        let fits = fit_samples_refined_leading(1, -2, 2, &options, |samples, refined, _| {
            let p = Precision::decimal(refined.digits + refined.guard_digits)?;
            let scale = p.parse("1e-30", "0")?;
            Ok(samples
                .iter()
                .map(|sample| {
                    let epsilon = p.rational(sample);
                    vec![p.mul(&scale, &p.add(&p.powi(&epsilon, -2), &p.powi(&epsilon, 2)))]
                })
                .collect())
        })?;
        let p = Precision::decimal(100)?;
        for power in -2_i32..=2 {
            let expected = if power.abs() == 2 {
                p.parse("1e-30", "0")?
            } else {
                p.zero()
            };
            assert!(
                p.norm(&p.sub(&fits[0].coefficients[&power], &expected))
                    < p.real(1) * p.parse("1e-45", "0")?.re
            );
        }
        Ok(())
    }

    #[test]
    fn compact_four_loop_grids_verify_twenty_digits_with_sixteen_and_sixteen_nodes() -> Result<()> {
        // Two four-loop-like targets: complex eighth-order poles, regulator
        // singularities at 0.13 and -0.17 (measured four-loop systems have
        // their nearest one between 0.13 and 0.17) and growing coefficients.
        let options = FlowOptions {
            epsilon_fit: EpsilonFitDesign::Wide,
            interpolation_margin_digits: 32,
            ..Default::default()
        };
        let fits = fit_samples_refined(2, 4, 0, &options, |samples, refined, _| {
            let p = Precision::decimal(refined.digits + refined.guard_digits)?;
            Ok(samples
                .iter()
                .map(|sample| {
                    let epsilon = p.rational(sample);
                    let pole = p.powi(&epsilon, 8);
                    let near = p.sub(&p.i(1), &p.scale(&epsilon, 100, 13));
                    let far = p.add(&p.i(1), &p.scale(&epsilon, 100, 17));
                    vec![
                        p.div(&p.complex(3, 4), &p.mul(&pole, &near)),
                        p.div(
                            &p.add(&p.i(1), &p.scale(&epsilon, 2, 1)),
                            &p.mul(&pole, &p.mul(&near, &far)),
                        ),
                    ]
                })
                .collect())
        })?;
        let p = Precision::decimal(100)?;
        let near = |n: i32| p.powi(&p.rational(&Rational::from((100, 13))), i64::from(n));
        let far = |n: i32| p.powi(&p.rational(&Rational::from((-100, 17))), i64::from(n));
        for power in -8..=0 {
            let n = power + 8;
            let first = p.mul(&p.complex(3, 4), &near(n));
            // (1 + 2 epsilon) sum_a near^a sum_b far^b.
            let convolution = |m: i32| {
                (0..=m).fold(p.zero(), |sum, a| {
                    p.add(&sum, &p.mul(&near(a), &far(m - a)))
                })
            };
            let second = if n == 0 {
                convolution(0)
            } else {
                p.add(&convolution(n), &p.scale(&convolution(n - 1), 2, 1))
            };
            for (fit, expected) in fits.iter().zip([first, second]) {
                assert!(
                    p.close(&fit.coefficients[&power], &expected, 20),
                    "epsilon^{power}: {} != {expected}",
                    fit.coefficients[&power]
                );
            }
        }
        for fit in &fits {
            assert_eq!(fit.verified_digits, Some(20));
            assert_eq!((fit.validation_samples, fit.samples), (16, 16));
            assert_eq!(fit.refinements, 1);
        }
        Ok(())
    }

    #[test]
    fn compact_fits_never_admit_a_regulator_pole_between_or_on_nodes() -> Result<()> {
        let first = epsilon::EpsilonFitProfile::with_interpolation_margin(20, 40, -8, 0, 0, 32)?;
        // First-grid nodes are +-m / 160000 for m = 1..=8.
        assert_eq!(first.radius, Rational::from((1, 20000)));
        let between = Rational::from((3, 320000));
        let on = Rational::from((2, 160000));
        assert!(!first.samples.contains(&between) && first.samples.contains(&on));
        for (pole, attempts, verified) in [
            (between.clone(), 3, false),
            (on.clone(), 3, false),
            // Once the disk excludes the pole, more refinements reconstruct
            // the regular expansion around zero.
            (between, 4, true),
        ] {
            let options = FlowOptions {
                epsilon_fit: EpsilonFitDesign::Wide,
                interpolation_margin_digits: 32,
                max_precision_attempts: attempts,
                ..Default::default()
            };
            let outcome = fit_samples_refined(1, 4, 0, &options, |samples, refined, _| {
                let p = Precision::decimal(refined.digits + refined.guard_digits)?;
                Ok(samples
                    .iter()
                    .map(|sample| {
                        // Exact regular factor: zero on a node at the pole.
                        let regular = p.rational(&(Rational::one() - &(sample / &pole)));
                        vec![p.div(&p.i(1), &p.mul(&p.powi(&p.rational(sample), 8), &regular))]
                    })
                    .collect())
            });
            if !verified {
                assert!(
                    matches!(outcome, Err(Error::Accuracy(_))),
                    "pole {pole}: {outcome:?}"
                );
                continue;
            }
            let fits = outcome?;
            let p = Precision::decimal(100)?;
            for power in -8..=0 {
                let expected = p.powi(
                    &p.rational(&(Rational::one() / &pole)),
                    i64::from(power + 8),
                );
                assert!(p.close(&fits[0].coefficients[&power], &expected, 20));
            }
            assert_eq!(fits[0].refinements, 4);
        }
        Ok(())
    }

    #[test]
    fn balanced_fit_does_not_admit_a_regulator_pole_inside_the_sample_disk() -> Result<()> {
        let options = FlowOptions {
            epsilon_fit: EpsilonFitDesign::Wide,
            digits: 20,
            guard_digits: 24,
            ..Default::default()
        };
        let outcome = fit_samples_refined_leading(1, 0, 0, &options, |samples, refined, _| {
            let p = Precision::decimal(refined.digits + refined.guard_digits)?;
            Ok(samples
                .iter()
                .map(|sample| {
                    let epsilon = p.rational(sample);
                    vec![p.div(&p.i(1), &p.sub(&p.i(1), &p.scale(&epsilon, 100_000, 1)))]
                })
                .collect())
        });
        assert!(matches!(outcome, Err(Error::Accuracy(_))));
        Ok(())
    }

    #[test]
    fn laurent_refinement_rebuilds_samples_after_a_precision_hint() -> Result<()> {
        let calls = std::cell::RefCell::new(Vec::new());
        let minimum = Precision::decimal(140)?.bits;
        let fits = fit_samples_refined_leading(
            1,
            0,
            0,
            &FlowOptions {
                epsilon_fit: EpsilonFitDesign::Wide,
                ..Default::default()
            },
            |samples, o, _| {
                let p = Precision::decimal(o.digits + o.guard_digits)?;
                calls.borrow_mut().push((p.bits, samples[0].clone()));
                if p.bits < minimum {
                    return Err(Error::InsufficientPrecision {
                        minimum_bits: minimum,
                        context: "boundary reconstruction needs additional precision".into(),
                    });
                }
                Ok(samples.iter().map(|_| vec![p.i(1)]).collect())
            },
        )?;
        let calls = calls.into_inner();
        assert_eq!(calls.len(), 3);
        assert!(calls[0].0 < minimum);
        assert!(calls[1].0 >= minimum && calls[2].0 > calls[1].0);
        assert_ne!(calls[0].1, calls[1].1);
        assert_ne!(calls[1].1, calls[2].1);
        assert_eq!(fits[0].verified_digits, Some(20));
        assert_eq!(fits[0].refinements, 2);
        assert!(Precision::decimal(160)?.close(
            &fits[0].coefficients[&0],
            &Precision::decimal(160)?.i(1),
            20
        ));
        Ok(())
    }

    #[test]
    fn fit_attempts_follow_a_rising_profile_and_raise_after_precision_hints() -> Result<()> {
        // A profile that rises governs; one that does not is overtaken by
        // 32 digits on top of the previous attempt.
        assert_eq!(fit_attempt_digits(92, None)?, 92);
        assert_eq!(fit_attempt_digits(116, Some(92))?, 116);
        assert_eq!(fit_attempt_digits(116, Some(116))?, 148);
        assert_eq!(fit_attempt_digits(116, Some(131))?, 163);
        let options = FlowOptions {
            epsilon_fit: EpsilonFitDesign::Wide,
            interpolation_margin_digits: 32,
            ..Default::default()
        };
        let profile = |attempt| {
            epsilon::EpsilonFitProfile::with_interpolation_margin(20, 40, -8, 0, attempt, 32)
                .map(|profile| profile.working_digits)
        };
        // The first grid asks for more digits than either profile has.
        let minimum = Precision::decimal(130)?.bits;
        let digits = std::cell::RefCell::new(Vec::new());
        let fits = fit_samples_refined(1, 4, 0, &options, |samples, refined, _| {
            let working_digits = refined.digits + refined.guard_digits;
            digits.borrow_mut().push(working_digits);
            let p = Precision::decimal(working_digits)?;
            if p.bits < minimum {
                return Err(Error::InsufficientPrecision {
                    minimum_bits: minimum,
                    context: "test boundary".into(),
                });
            }
            Ok(samples
                .iter()
                .map(|sample| {
                    let epsilon = p.rational(sample);
                    vec![p.div(&p.i(1), &p.powi(&epsilon, 8))]
                })
                .collect())
        })?;
        let digits = digits.into_inner();
        assert_eq!(digits.len(), 3);
        assert_eq!(digits[0], profile(0)?);
        // The hint overrides the second profile; the check grid then needs
        // strictly more digits than the hinted grid, by profile or by +32.
        assert_eq!(
            digits[1],
            Precision::refinement_digits(digits[0], minimum)?.max(profile(1)?)
        );
        assert!(digits[1] > profile(1)?);
        assert_eq!(digits[2], fit_attempt_digits(profile(2)?, Some(digits[1]))?);
        assert!(digits[2] > digits[1]);
        assert_eq!(fits[0].refinements, 2);
        assert_eq!(fits[0].verified_digits, Some(20));
        Ok(())
    }

    #[test]
    fn fit_refinement_checks_relative_accuracy_for_small_coefficients() {
        for guard_digits in [40, 0] {
            let options = FlowOptions {
                guard_digits,
                ..Default::default()
            };
            let fits = fit_samples_refined(1, 1, 0, &options, |samples, options, _| {
                let p = Precision::decimal(options.digits + options.guard_digits)?;
                Ok(samples
                    .iter()
                    .map(|eps| {
                        let x = p.rational(eps);
                        vec![p.scale(
                            &p.add(&p.div(&p.i(1), &x), &p.div(&p.i(1), &p.sub(&p.i(1), &x))),
                            1,
                            1_000_000,
                        )]
                    })
                    .collect())
            })
            .unwrap();
            let p = Precision::decimal(80).unwrap();
            let expected = p.scale(&p.i(1), 1, 1_000_000);
            assert_eq!(fits[0].verified_digits, Some(20));
            for power in [-1, 0] {
                assert!(
                    p.norm(&p.sub(&fits[0].coefficients[&power], &expected))
                        < p.tolerance(20) * p.norm(&expected)
                );
                assert!(fits[0].comparison_errors[&power] < p.tolerance(20) * p.norm(&expected));
            }
        }
    }

    type Threads = std::collections::HashSet<std::thread::ThreadId>;

    /// Per fit attempt: the sample pool's threads, if any, and the threads that
    /// evaluated its samples on the ordinary or the sampled-recovery grid.
    fn attempt_threads(workers: usize, sampled: bool) -> Result<Vec<(Option<Threads>, Threads)>> {
        let options = FlowOptions {
            workers,
            ..Default::default()
        };
        let attempts = std::sync::Mutex::new(Vec::new());
        fit_samples_with_attempt(
            1,
            0,
            0,
            None,
            &options,
            |samples, refined, attempt, pool| {
                let p = Precision::decimal(refined.digits + refined.guard_digits)?;
                let members = pool.pool().map(|pool| {
                    pool.broadcast(|_| std::thread::current().id())
                        .into_iter()
                        .collect::<Threads>()
                });
                let ran = std::sync::Mutex::new(Threads::new());
                let evaluate = |_: (usize, &Rational)| {
                    ran.lock().unwrap().insert(std::thread::current().id());
                    Ok(vec![p.i(1)])
                };
                let values = if sampled {
                    // The initial grid exceeds the pool, so it is fed through par_bridge.
                    assert!(attempt > 0 || samples.len() > workers);
                    let grid = RecoveryGrid::new(&options, 0, 0, GridSlot::Wide(attempt));
                    grid.evaluate_samples(samples, pool, &RunContext::default(), evaluate)
                } else {
                    pool.map(samples, evaluate)
                }?;
                attempts
                    .lock()
                    .unwrap()
                    .push((members, ran.into_inner().unwrap()));
                Ok(values)
            },
        )?;
        Ok(attempts.into_inner().unwrap())
    }

    #[test]
    fn fit_attempts_share_one_sample_pool() -> Result<()> {
        let caller = std::thread::current().id();
        for sampled in [false, true] {
            let attempts = attempt_threads(3, sampled)?;
            assert!(attempts.len() >= 2);
            let members = attempts[0].0.clone().expect("parallel fits own a pool");
            assert_eq!(members.len(), 3);
            assert!(!members.contains(&caller));
            for (pool, ran) in &attempts {
                // A fresh pool per grid would spawn threads with new ids.
                assert_eq!(pool.as_ref(), Some(&members));
                assert!(!ran.is_empty() && ran.is_subset(&members));
            }
        }
        Ok(())
    }

    #[test]
    fn single_worker_fits_run_on_the_caller_without_a_pool() -> Result<()> {
        assert!(SampleWorkers::new(1)?.pool().is_none());
        let caller = Threads::from([std::thread::current().id()]);
        for sampled in [false, true] {
            let attempts = attempt_threads(1, sampled)?;
            assert!(attempts.len() >= 2);
            for (pool, ran) in attempts {
                assert!(pool.is_none());
                assert_eq!(ran, caller);
            }
        }
        Ok(())
    }

    #[test]
    fn sample_workers_have_deep_stacks_and_names() -> Result<()> {
        fn touch_stack(depth: usize) -> usize {
            let buf = std::hint::black_box([depth as u8; 4096]);
            if depth == 0 {
                usize::from(buf[0])
            } else {
                usize::from(buf[0]).wrapping_add(touch_stack(depth - 1))
            }
        }
        let workers = SampleWorkers::new(2)?;
        let samples = vec![Rational::from((1, 10)), Rational::from((2, 10))];
        // 1,024 frames * 4 KiB = 4 MiB > Linux's default 2 MiB thread stack.
        let results = workers.map(&samples, |_| {
            let name = std::thread::current()
                .name()
                .unwrap_or("")
                .to_string();
            assert!(name.starts_with("rustflow-sample-"), "unexpected worker name: {name}");
            Ok(touch_stack(1024))
        })?;
        assert_eq!(results.len(), 2);
        Ok(())
    }
}
