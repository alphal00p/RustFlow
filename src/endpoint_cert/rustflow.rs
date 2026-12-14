//! The endpoint gate inside RustFlow's physical-endpoint projection
//! (`frobenius::project_limit`, and through it every caller that turns
//! endpoint constants into a finite part).
//!
//! [`CertMode::Off`] keeps the legacy behaviour bit for bit. [`CertMode::Report`]
//! runs the checker next to the legacy rule and only counts its decisions
//! ([`statistics`]). [`CertMode::Enforce`] replaces the legacy relative
//! tolerance with the three-outcome decision of [`super::decision::certify`]:
//!
//! | decision | result |
//! |---|---|
//! | `CertifiedZero` | `Ok(finite part)` |
//! | `CertifiedDivergent` | `Err(Error::CertifiedDivergence)` (terminal) |
//! | `ConflictFailClosed` | `Err(Error::EndpointConflict)` (terminal) |
//! | `Indeterminate` | `Err(Error::EndpointWithheld)` (terminal) |
//!
//! What this gate establishes from exact data: the column exponents (exact
//! rationals, linear in the regulator), the column log degrees and series
//! prefixes, and the valuation of the target weights. From them the reference
//! checker builds the complete expected inventory (every column traversed,
//! whatever its numerical constant; regulator-dependent powers kept, not
//! dropped; short prefixes refused; log degrees added with `checked_add`).
//! The target weights are folded into the columns
//! (`Y_j = sum_i w_i X_ji`, one unit weight term at the smallest weight
//! valuation), so the unknowns are exactly the column constants.
//!
//! What it does not have yet: exact series coefficients (`ExactColumnData`),
//! the joint boundary system, and producers for the boundary, solve,
//! truncation, transport and matching radii. Every missing radius is
//! `Mag::infinite()`, never zero, so the decision for a real projection is
//! `Indeterminate` (an unresolved divergent mode or an unbounded finite part)
//! and enforcement withholds the value. A precision retry cannot produce the
//! missing data, so `Indeterminate` is not turned into a precision request
//! here; [`super::decision::RetryPolicy`] is wired once budget producers exist.

use super::ball::{Ball, CBall};
use super::decision::{
    CertificationInput, EndpointDecision, ErrorBudget, FiniteEvidence, IndeterminateReason,
    ModeEvidence, NormKind, Tolerance, certify,
};
use super::inventory::{
    ColumnExponent, ColumnSpec, ExpansionSpec, ExpectedInventory, InventoryKey, RegulatedExponent,
    WeightTerm,
};
use super::rational::{BigRat, GaussRat};
use crate::frobenius::FrobeniusBasis;
use crate::{ComplexFloat as C, Error, Result};
use std::collections::BTreeMap;
use std::sync::Mutex;
use std::sync::atomic::{AtomicU8, AtomicU32, Ordering};
use symbolica::prelude::*;

/// Environment variable selecting the process-wide default mode:
/// `off` (default), `report` or `enforce`. Any other value enforces.
pub const MODE_VARIABLE: &str = "RUSTFLOW_ENDPOINT_CERT";

/// How the endpoint projection uses the certificate.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CertMode {
    /// Legacy relative-tolerance rule only.
    Off,
    /// Legacy result; the certificate is computed and counted.
    Report,
    /// The certificate decides; legacy acceptance is never used.
    Enforce,
}

const UNSET: u8 = u8::MAX;
static MODE: AtomicU8 = AtomicU8::new(UNSET);
static DIGITS: AtomicU32 = AtomicU32::new(14);
static STATISTICS: Mutex<GateStatistics> = Mutex::new(GateStatistics::new());

fn encode(mode: CertMode) -> u8 {
    match mode {
        CertMode::Off => 0,
        CertMode::Report => 1,
        CertMode::Enforce => 2,
    }
}

/// Parse a mode name; anything unrecognized enforces (fail closed).
pub fn parse_mode(text: &str) -> CertMode {
    match text.trim() {
        "" | "off" => CertMode::Off,
        "report" => CertMode::Report,
        _ => CertMode::Enforce,
    }
}

/// The process-wide mode (first use reads [`MODE_VARIABLE`]).
pub fn mode() -> CertMode {
    let mut current = MODE.load(Ordering::Acquire);
    if current == UNSET {
        let from_env = std::env::var(MODE_VARIABLE)
            .map(|v| parse_mode(&v))
            .unwrap_or(CertMode::Off);
        let _ = MODE.compare_exchange(UNSET, encode(from_env), Ordering::AcqRel, Ordering::Acquire);
        current = MODE.load(Ordering::Acquire);
    }
    match current {
        0 => CertMode::Off,
        1 => CertMode::Report,
        _ => CertMode::Enforce,
    }
}

/// Set the process-wide mode (overrides [`MODE_VARIABLE`]).
pub fn set_mode(mode: CertMode) {
    MODE.store(encode(mode), Ordering::Release);
}

/// Decimal digits of the exact finite-part tolerance `10^-digits`.
pub fn set_tolerance_digits(digits: u32) {
    DIGITS.store(digits, Ordering::Release);
}

pub fn tolerance_digits() -> u32 {
    DIGITS.load(Ordering::Acquire)
}

/// Counts of the decisions taken since the process started.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct GateStatistics {
    pub projections: u64,
    /// Targets whose weights are all exactly zero (exactly zero, no modes).
    pub exact_zero_targets: u64,
    pub certified_zero: u64,
    pub certified_divergent: u64,
    pub indeterminate: u64,
    pub conflict: u64,
    /// Decision label and reason kind -> count.
    pub reasons: BTreeMap<String, u64>,
    /// The first few decisions, described.
    pub examples: Vec<String>,
}

impl GateStatistics {
    const fn new() -> Self {
        Self {
            projections: 0,
            exact_zero_targets: 0,
            certified_zero: 0,
            certified_divergent: 0,
            indeterminate: 0,
            conflict: 0,
            reasons: BTreeMap::new(),
            examples: Vec::new(),
        }
    }
}

const EXAMPLES: usize = 8;

/// A snapshot of the process-wide statistics.
pub fn statistics() -> GateStatistics {
    STATISTICS.lock().map(|s| s.clone()).unwrap_or_default()
}

fn record_exact_zero_target() {
    if let Ok(mut s) = STATISTICS.lock() {
        s.projections += 1;
        s.exact_zero_targets += 1;
    }
}

fn record(decision: &EndpointDecision) {
    if let Ok(mut s) = STATISTICS.lock() {
        s.projections += 1;
        match decision {
            EndpointDecision::CertifiedZero { .. } => s.certified_zero += 1,
            EndpointDecision::CertifiedDivergent { .. } => s.certified_divergent += 1,
            EndpointDecision::Indeterminate { .. } => s.indeterminate += 1,
            EndpointDecision::ConflictFailClosed { .. } => s.conflict += 1,
        }
        *s.reasons.entry(reason_kind(decision)).or_default() += 1;
        if s.examples.len() < EXAMPLES {
            s.examples.push(describe(decision));
        }
    }
}

/// `Label (ReasonVariant)`.
pub fn reason_kind(decision: &EndpointDecision) -> String {
    let detail = match decision {
        EndpointDecision::CertifiedZero { .. } => return "CertifiedZero".into(),
        EndpointDecision::CertifiedDivergent { proof, .. } => format!("{proof:?}"),
        EndpointDecision::Indeterminate { reason, .. } => format!("{reason:?}"),
        EndpointDecision::ConflictFailClosed { reason, .. } => format!("{reason:?}"),
    };
    let variant = detail
        .split(|c: char| !c.is_alphanumeric())
        .next()
        .unwrap_or_default();
    format!("{} ({variant})", decision.label())
}

fn keys_text(keys: &[InventoryKey]) -> String {
    let mut text = keys
        .iter()
        .take(6)
        .map(|k| k.to_string())
        .collect::<Vec<_>>()
        .join(", ");
    if keys.len() > 6 {
        text.push_str(&format!(", ... ({} keys)", keys.len()));
    }
    text
}

fn reason_text(reason: &IndeterminateReason) -> String {
    match reason {
        IndeterminateReason::DivergentModesUnresolved { keys } => format!(
            "divergent modes without an exact zero witness or a bounded enclosure excluding zero: {}",
            keys_text(keys)
        ),
        IndeterminateReason::FinitePartOverBudget { eps } => {
            format!("finite part at eps^{eps} exceeds the exact tolerance")
        }
        IndeterminateReason::FinitePartUnbounded { eps } => {
            format!("finite part at eps^{eps} has an unbounded radius (error budget not produced)")
        }
        IndeterminateReason::UnsupportedRegulatorPower { summands } => format!(
            "{summands} regulator-dependent summands without a specified physical branch selection"
        ),
        IndeterminateReason::InventoryUnavailable { why } => {
            format!("no exact inventory: {why}")
        }
    }
}

/// One-line description of a decision.
pub fn describe(decision: &EndpointDecision) -> String {
    match decision {
        EndpointDecision::CertifiedZero { .. } => "CertifiedZero".into(),
        EndpointDecision::CertifiedDivergent { key, proof, .. } => {
            format!("CertifiedDivergent at {key}: {proof:?}")
        }
        EndpointDecision::Indeterminate { reason, .. } => {
            format!("Indeterminate: {}", reason_text(reason))
        }
        EndpointDecision::ConflictFailClosed { key, reason } => match key {
            Some(key) => format!("ConflictFailClosed at {key}: {reason:?}"),
            None => format!("ConflictFailClosed: {reason:?}"),
        },
    }
}

/// Map a decision to the projection's result. Only `CertifiedZero` releases.
pub fn release(decision: &EndpointDecision, finite: C) -> Result<C> {
    match decision {
        EndpointDecision::CertifiedZero { .. } => Ok(finite),
        EndpointDecision::CertifiedDivergent { key, proof, .. } => {
            Err(Error::CertifiedDivergence {
                key: key.to_string(),
                proof: format!("{proof:?}"),
            })
        }
        EndpointDecision::ConflictFailClosed { key, reason } => Err(Error::EndpointConflict {
            key: key.as_ref().map(|k| k.to_string()),
            reason: format!("{reason:?}"),
        }),
        EndpointDecision::Indeterminate { reason, .. } => Err(Error::EndpointWithheld {
            cause: if reason.is_retryable() {
                "Indeterminate; exact data and error budgets are not produced, so a retry \
                 cannot change it"
                    .into()
            } else {
                "Indeterminate; not retryable".into()
            },
            reason: reason_text(reason),
        }),
    }
}

fn big_rat(q: &Rational) -> std::result::Result<BigRat, String> {
    BigRat::parse(&q.to_string()).map_err(|e| format!("rational {q}: {e:?}"))
}

fn ball(x: &Float, bits: u32) -> std::result::Result<Ball, String> {
    Ball::from_rat(&big_rat(&x.to_rational())?, bits).map_err(|e| format!("{e:?}"))
}

/// The midpoint box of a computed value; its radii are accounted in an
/// [`ErrorBudget`], which here is [`ErrorBudget::unknown`].
fn cball(x: &C, bits: u32) -> std::result::Result<CBall, String> {
    Ok(CBall {
        re: ball(&x.re, bits)?,
        im: ball(&x.im, bits)?,
    })
}

/// Exact column exponent `constant + eps_coeff * epsilon`.
fn column_exponent(exponent: &Atom, epsilon: Symbol) -> ColumnExponent {
    fn rational(a: &Atom) -> Option<(Rational, Rational)> {
        if let AtomView::Num(n) = a.as_view() {
            match n.get_coeff_view().to_owned() {
                symbolica::coefficient::Coefficient::Complex(c) => Some((c.re, c.im)),
                _ => None,
            }
        } else {
            None
        }
    }
    let symbolic = || ColumnExponent::Symbolic(exponent.to_string());
    let slope = exponent.derivative(epsilon);
    if !slope.derivative(epsilon).is_zero() {
        return symbolic();
    }
    let constant = (exponent.clone() - slope.clone() * Atom::var(epsilon)).expand();
    let (Some((c_re, c_im)), Some((s_re, s_im))) = (rational(&constant), rational(&slope.expand()))
    else {
        return symbolic();
    };
    if !s_im.is_zero() {
        return symbolic();
    }
    let (Ok(c_re), Ok(c_im), Ok(s_re)) = (big_rat(&c_re), big_rat(&c_im), big_rat(&s_re)) else {
        return symbolic();
    };
    if !c_im.is_zero() {
        return ColumnExponent::Complex { re: c_re, im: c_im };
    }
    ColumnExponent::Exact(RegulatedExponent {
        constant: c_re,
        eps_coeff: s_re,
    })
}

/// The exact specification of one projection: the weights folded into the
/// columns, one sample (all epsilon ranges `(0, 0)`).
pub fn expansion_spec(
    basis: &FrobeniusBasis,
    weights: &[Atom],
    epsilon: Symbol,
    eta: Symbol,
) -> std::result::Result<Option<ExpansionSpec>, String> {
    let mut lowest = None::<i64>;
    for weight in weights {
        if !weight.is_zero() {
            let v = crate::frobenius::valuation(weight, eta).map_err(|e| e.to_string())?;
            lowest = Some(lowest.map_or(v, |l| l.min(v)));
        }
    }
    let Some(power) = lowest else {
        return Ok(None);
    };
    let mut columns = Vec::with_capacity(basis.columns.len());
    for (j, column) in basis.columns.iter().enumerate() {
        let series_order = column
            .coefficients
            .len()
            .checked_sub(1)
            .ok_or_else(|| format!("column {j} has no series coefficients"))?;
        let max_log = column
            .coefficients
            .iter()
            .map(|logs| logs.len().saturating_sub(1))
            .max()
            .unwrap_or(0);
        columns.push(ColumnSpec {
            id: format!("c{j}"),
            exponent: column_exponent(&column.exponent, epsilon),
            max_log: u32::try_from(max_log).map_err(|_| "log degree".to_string())?,
            series_order: u32::try_from(series_order).map_err(|_| "series order".to_string())?,
            series_eps: (0, 0),
            constant_eps: (0, 0),
        });
    }
    Ok(Some(ExpansionSpec {
        basis_id: format!("rustflow-frobenius:{}-columns", basis.columns.len()),
        target_id: format!("weights:{}", weights.len()),
        sample_id: "epsilon-sample".into(),
        chart: "eta".into(),
        branch: "principal".into(),
        normalization: "native".into(),
        columns,
        weights: vec![WeightTerm {
            power,
            log: 0,
            eps_order: 0,
            coeff: GaussRat::one(),
        }],
        target_eps: (0, 0),
    }))
}

/// Certify one projection from its exact specification and the computed
/// mode values `terms[(exponent, log)]` (midpoints; budgets unknown).
pub fn certify_terms(
    spec: &ExpansionSpec,
    terms: &BTreeMap<(Rational, usize), C>,
    bits: u32,
    digits: u32,
) -> EndpointDecision {
    let inventory = match ExpectedInventory::build(spec) {
        Ok(inventory) => inventory,
        Err(e) => return EndpointDecision::inventory_unavailable(&e.to_string()),
    };
    let mut values = BTreeMap::new();
    for ((exponent, log), value) in terms {
        let key = match big_rat(exponent) {
            Ok(q) => (q, *log),
            Err(e) => return EndpointDecision::inventory_unavailable(&e),
        };
        values.insert(key, value);
    }
    let value = |exponent: &BigRat, log: u32| -> std::result::Result<CBall, String> {
        match values.get(&(exponent.clone(), log as usize)) {
            Some(v) => cball(v, bits),
            None => Ok(CBall::zero()),
        }
    };
    let mut modes = Vec::new();
    for (key, summands) in inventory.divergent() {
        let v = match value(&key.mode.exponent, key.mode.log) {
            Ok(v) => v,
            Err(e) => return EndpointDecision::inventory_unavailable(&e),
        };
        modes.push(ModeEvidence {
            key: key.clone(),
            inventory_id: inventory.id().to_string(),
            key_digest: inventory.key_digest(key).unwrap_or_default(),
            summands: summands.len(),
            system_id: None,
            value: v,
            budget: ErrorBudget::unknown(),
            witness: None,
        });
    }
    let mut finite = Vec::new();
    for (eps, summands) in inventory.finite() {
        let v = match value(&BigRat::zero(), 0) {
            Ok(v) => v,
            Err(e) => return EndpointDecision::inventory_unavailable(&e),
        };
        finite.push(FiniteEvidence {
            eps: *eps,
            inventory_id: inventory.id().to_string(),
            key_digest: inventory.finite_digest(*eps).unwrap_or_default(),
            summands: summands.len(),
            value: v,
            budget: ErrorBudget::unknown(),
        });
    }
    let tolerance = match Tolerance::pow10_neg(digits, NormKind::Modulus) {
        Ok(t) => t,
        Err(e) => return EndpointDecision::inventory_unavailable(&format!("tolerance: {e:?}")),
    };
    certify(&CertificationInput {
        inventory: &inventory,
        exact: None,
        system: None,
        modes,
        finite,
        tolerance,
    })
}

/// The gate as `project_limit` calls it. `None` keeps the legacy path.
pub(crate) fn gate(
    basis: &FrobeniusBasis,
    weights: &[Atom],
    epsilon: Symbol,
    eta: Symbol,
    terms: &BTreeMap<(Rational, usize), C>,
) -> Option<Result<C>> {
    let mode = mode();
    if mode == CertMode::Off {
        return None;
    }
    let p = basis.precision;
    let decision = match expansion_spec(basis, weights, epsilon, eta) {
        Ok(Some(spec)) => certify_terms(&spec, terms, p.bits, tolerance_digits()),
        Ok(None) => {
            // Every weight is exactly zero: the target is exactly zero.
            record_exact_zero_target();
            return (mode == CertMode::Enforce).then(|| Ok(p.zero()));
        }
        Err(why) => EndpointDecision::inventory_unavailable(&why),
    };
    record(&decision);
    if mode == CertMode::Enforce {
        let finite = terms
            .get(&(Rational::zero(), 0))
            .cloned()
            .unwrap_or_else(|| p.zero());
        Some(release(&decision, finite))
    } else {
        None
    }
}
