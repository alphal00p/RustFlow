//! The endpoint gate inside RustFlow's physical-endpoint projection
//! (`frobenius::project_limit`, and through it every caller that turns
//! endpoint constants into a finite part).
//!
//! Each flow carries an immutable [`EndpointPolicy`] in
//! [`crate::FlowOptions::endpoint`]: there is no process-wide mode, tolerance
//! or statistics. [`CertMode::Off`] keeps the legacy behaviour bit for bit.
//! [`CertMode::Report`] decides first, records the decision in the flow's own
//! [`GateStatisticsSink`], then returns the legacy result unchanged.
//! [`CertMode::Enforce`] never runs the legacy rule; only the three-outcome
//! decision of [`super::decision::certify`] can release a value:
//!
//! | decision | result |
//! |---|---|
//! | `CertifiedZero` | `Ok(finite midpoint)` |
//! | `CertifiedDivergent` | `Err(Error::CertifiedDivergence)` (terminal) |
//! | `ConflictFailClosed` | `Err(Error::EndpointConflict)` (terminal) |
//! | `Indeterminate` | `Err(Error::EndpointWithheld)` (terminal) |
//!
//! Under `report` and `enforce` the decision is taken *before* the legacy
//! projection: no legacy early return (short prefix, complex or symbolic
//! exponent) and no legacy accumulation precedes it.
//!
//! What this gate establishes from exact data: the column exponents (exact
//! rationals, linear in the regulator; an exponent that is only known at the
//! flow's regulator sample is `SampledOnly` and refused), the column log
//! degrees and series prefixes, and the target weights specialized exactly at
//! the regulator sample. The weights are folded into the columns,
//! `Y_j(eta) = sum_i w_i(eta) X_ji(eta) = eta^v sum_k y_jk eta^k` with `v` the
//! smallest exact weight valuation, so the unknowns are exactly the column
//! constants and every prefix `0..=K_j` of `Y_j` is determined by the prefix
//! `0..=K_j` of `X_j`. The mode values are evaluated with per-operation boxes
//! over the inventory's own summand list ([`super::projection::evaluate`]):
//! the exact weight coefficients and the computed series and constants enter
//! as boxes, and a summand without a box is an error, never a zero.
//!
//! What it does not have yet: exact series coefficients (`ExactColumnData`),
//! the joint boundary system, and producers for the column, boundary, solve,
//! truncation, transport and matching radii. Every missing radius is
//! `Mag::infinite()`, never zero, so the decision for a real projection is
//! `Indeterminate` and enforcement withholds the value. A precision retry
//! cannot produce the missing data, so `Indeterminate` is not turned into a
//! precision request here.
//!
//! # Coverage (review OBJ-B7)
//!
//! Gated, each with the policy of its own flow: the auxiliary-mass target
//! and boundary projections (`engine.rs`, including the spectral arm, which
//! shares `evaluate_with`), the FT bubble and recursive FT endpoints
//! (`ft.rs`), the linear-flow endpoint (`linear.rs`), and, through an
//! explicit or environment policy without flow digits,
//! `FrobeniusBasis::physical_limit` and
//! `algebraic::frobenius::coefficient_limits`.
//!
//! Not gated (they do not call `frobenius::project_limit`; values from them
//! carry no endpoint certificate in any mode): the algebraic-kernel flow
//! `pflow`; `physical_transport`'s `evaluate_*endpoint` entry points and
//! their `transport_cache` endpoint entries; the constrained algebraic
//! endpoint map (`algebraic/frobenius/constrained.rs`); the asymptotic
//! `finite_projection` behind `singular_endpoint::EndpointConstraints`; and
//! `dispersive` endpoints.

use super::ball::{Ball, CBall};
use super::decision::{
    CertificationInput, EndpointDecision, ErrorBudget, IndeterminateReason, NormKind, Tolerance,
    certify,
};
use super::inventory::{
    CoeffIndex, ColumnExponent, ColumnSpec, ExpansionSpec, ExpectedInventory, InventoryKey,
    RegulatedExponent, WeightTerm,
};
use super::projection::ColumnBoxes;
use super::rational::{BigRat, GaussRat};
use crate::frobenius::FrobeniusBasis;
use crate::{ComplexFloat as C, Error, Precision, Result};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::{Arc, Mutex};
use symbolica::prelude::*;

/// Environment variable read by [`EndpointPolicy::from_environment`] (and so
/// by `FlowOptions::default()`): `off` (or unset), `report` or `enforce`. Any
/// other value enforces (fail closed).
pub const MODE_VARIABLE: &str = "RUSTFLOW_ENDPOINT_CERT";

/// Provenance of the certificate semantics: the reference checker contract
/// and this gate's revision. Part of every cache key written under a
/// `report` or `enforce` policy, so entries written by older gates, or
/// before per-flow policies existed, never satisfy a current request.
pub const CERTIFICATE_PROVENANCE: &str = "endpoint-cert-contract-v3/rustflow-gate-2";

/// How the endpoint projection uses the certificate.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum CertMode {
    /// Legacy relative-tolerance rule only.
    #[default]
    Off,
    /// Legacy result; the certificate is computed first and recorded.
    Report,
    /// The certificate decides; legacy acceptance is never used.
    Enforce,
}

impl CertMode {
    pub fn name(self) -> &'static str {
        match self {
            Self::Off => "off",
            Self::Report => "report",
            Self::Enforce => "enforce",
        }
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

/// Counts of the decisions of one flow (and its boundary sub-flows).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct GateStatistics {
    pub projections: u64,
    pub certified_zero: u64,
    pub certified_divergent: u64,
    pub indeterminate: u64,
    pub conflict: u64,
    /// Decision label and reason kind -> count.
    pub reasons: BTreeMap<String, u64>,
    /// Projection site (`target`, `recursive boundary depth d`, ...) -> count.
    pub sites: BTreeMap<String, u64>,
    /// Exact tolerances `10^-d` the decisions were taken against.
    pub tolerance_digits: BTreeSet<u32>,
    /// The first few decisions, described with their site.
    pub examples: Vec<String>,
}

const EXAMPLES: usize = 8;

/// A flow's own decision counter. Clones share the counter (a flow, its
/// retries and its boundary sub-flows); a new sink starts from zero.
#[derive(Clone, Default)]
pub struct GateStatisticsSink(Arc<Mutex<GateStatistics>>);

impl GateStatisticsSink {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn snapshot(&self) -> GateStatistics {
        self.0.lock().map(|s| s.clone()).unwrap_or_default()
    }
    fn record(&self, decision: &EndpointDecision, site: &str, digits: Option<u32>) {
        if let Ok(mut s) = self.0.lock() {
            s.projections += 1;
            match decision {
                EndpointDecision::CertifiedZero { .. } => s.certified_zero += 1,
                EndpointDecision::CertifiedDivergent { .. } => s.certified_divergent += 1,
                EndpointDecision::Indeterminate { .. } => s.indeterminate += 1,
                EndpointDecision::ConflictFailClosed { .. } => s.conflict += 1,
            }
            *s.reasons.entry(reason_kind(decision)).or_default() += 1;
            *s.sites.entry(site.to_string()).or_default() += 1;
            if let Some(d) = digits {
                s.tolerance_digits.insert(d);
            }
            if s.examples.len() < EXAMPLES {
                s.examples.push(format!("{site}: {}", describe(decision)));
            }
        }
    }
    /// Whether two sinks are the same counter.
    pub fn same(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.0, &other.0)
    }
}

impl std::fmt::Debug for GateStatisticsSink {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("GateStatisticsSink")
    }
}

/// The immutable endpoint-certification policy of one flow.
///
/// It is part of [`crate::FlowOptions`] and is read only from there: two
/// flows with different policies, digits or tolerances can run at the same
/// time in one process. Its [`Self::cache_tag`] keys every sample checkpoint
/// and value memo written under `report` or `enforce`; under `off` the keys
/// are exactly those of earlier releases, so off-mode checkpoints stay valid.
#[derive(Clone, Default)]
pub struct EndpointPolicy {
    pub mode: CertMode,
    /// Digits `d` of the exact finite-part tolerance `10^-d`. `None` uses the
    /// flow's requested accuracy `FlowOptions::digits`.
    pub tolerance_digits: Option<u32>,
    /// The flow's decision counter (shared by clones of the options).
    pub statistics: GateStatisticsSink,
    /// Recursion depth of the flow that owns these options: 0 for the
    /// requested targets, `d > 0` for a recursive boundary sub-flow. Used to
    /// say where a decision was taken; not part of any cache key.
    pub depth: u32,
}

impl EndpointPolicy {
    /// A policy with its own fresh statistics.
    pub fn new(mode: CertMode) -> Self {
        Self {
            mode,
            ..Self::default()
        }
    }
    pub fn with_tolerance_digits(mut self, digits: u32) -> Self {
        self.tolerance_digits = Some(digits);
        self
    }
    /// The policy named by [`MODE_VARIABLE`] (unset: off), fresh statistics.
    pub fn from_environment() -> Self {
        Self::new(
            std::env::var(MODE_VARIABLE)
                .map(|v| parse_mode(&v))
                .unwrap_or(CertMode::Off),
        )
    }
    /// Digits of the exact tolerance for a flow requesting `flow_digits`.
    pub fn effective_tolerance_digits(&self, flow_digits: u32) -> u32 {
        self.tolerance_digits.unwrap_or(flow_digits)
    }
    /// `None` under `off` (cache keys unchanged from earlier releases).
    /// Otherwise the mode, the exact tolerance, its norm and the certificate
    /// provenance, which every report/enforce cache key must contain.
    pub fn cache_tag(&self, flow_digits: u32) -> Option<String> {
        (self.mode != CertMode::Off).then(|| {
            format!(
                "{CERTIFICATE_PROVENANCE}:{}:tolerance=1e-{}:norm=modulus",
                self.mode.name(),
                self.effective_tolerance_digits(flow_digits)
            )
        })
    }
    /// The same policy for a recursive boundary sub-flow.
    pub(crate) fn child(&self) -> Self {
        Self {
            depth: self.depth.saturating_add(1),
            ..self.clone()
        }
    }
    pub fn site(&self) -> String {
        if self.depth == 0 {
            "target".into()
        } else {
            format!("recursive boundary depth {}", self.depth)
        }
    }
}

impl std::fmt::Debug for EndpointPolicy {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("EndpointPolicy")
            .field("mode", &self.mode)
            .field("tolerance_digits", &self.tolerance_digits)
            .finish_non_exhaustive()
    }
}

impl PartialEq for EndpointPolicy {
    /// Policies are equal when they certify the same way; the statistics
    /// sink and the depth do not change any decision.
    fn eq(&self, other: &Self) -> bool {
        self.mode == other.mode && self.tolerance_digits == other.tolerance_digits
    }
}

/// How the column exponents of a basis are known.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ExponentProvenance {
    /// Exact functions of the regulator symbol.
    Exact,
    /// Known only at this rational regulator sample (a flow prepared by
    /// `PreparedFlow::new_at_epsilon`, whose regulator dependence was
    /// inferred from that one sample): refused as `SampledOnly`.
    SampledAt(Rational),
}

/// Everything one projection needs to know about its certification.
#[derive(Clone, Debug)]
pub struct EndpointGate {
    pub policy: EndpointPolicy,
    /// The flow's requested digits; `None` when the caller has no flow
    /// options (then only an explicit `tolerance_digits` gives a tolerance).
    pub flow_digits: Option<u32>,
    /// The exact regulator sample at which the weights are specialized;
    /// `None` when the projection has no regulator sample.
    pub epsilon_sample: Option<Rational>,
    pub exponents: ExponentProvenance,
    /// Where the projection happens (for reports and errors).
    pub site: String,
}

impl EndpointGate {
    /// The gate of a projection inside a flow with these options.
    pub fn for_flow(options: &crate::FlowOptions) -> Self {
        Self {
            policy: options.endpoint.clone(),
            flow_digits: Some(options.digits),
            epsilon_sample: None,
            exponents: ExponentProvenance::Exact,
            site: options.endpoint.site(),
        }
    }
    /// The gate of a projection without flow options.
    pub fn standalone(policy: EndpointPolicy, site: &str) -> Self {
        Self {
            policy,
            flow_digits: None,
            epsilon_sample: None,
            exponents: ExponentProvenance::Exact,
            site: site.into(),
        }
    }
    /// The legacy rule only.
    pub fn off() -> Self {
        Self::standalone(EndpointPolicy::new(CertMode::Off), "legacy")
    }
    pub fn at_sample(mut self, epsilon: &Rational) -> Self {
        self.epsilon_sample = Some(epsilon.clone());
        self
    }
    pub fn with_exponents(mut self, exponents: ExponentProvenance) -> Self {
        self.exponents = exponents;
        self
    }
    pub fn with_site(mut self, site: impl Into<String>) -> Self {
        self.site = site.into();
        self
    }
    pub fn mode(&self) -> CertMode {
        self.policy.mode
    }
    pub fn tolerance_digits(&self) -> Option<u32> {
        self.policy.tolerance_digits.or(self.flow_digits)
    }
    pub fn statistics(&self) -> &GateStatisticsSink {
        &self.policy.statistics
    }
    /// Decide one projection and record the decision in the flow's sink.
    pub(crate) fn decide(
        &self,
        basis: &FrobeniusBasis,
        constants: &[C],
        weights: &[Atom],
        epsilon: Symbol,
        eta: Symbol,
    ) -> EndpointDecision {
        let decision = decide(self, basis, constants, weights, epsilon, eta);
        self.policy
            .statistics
            .record(&decision, &self.site, self.tolerance_digits());
        decision
    }
    /// Map a decision to the projection's result. Only `CertifiedZero`
    /// releases, and only its own finite-part enclosure's midpoint.
    pub(crate) fn release(&self, decision: &EndpointDecision, p: Precision) -> Result<C> {
        release_at(decision, p, &self.site)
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
        IndeterminateReason::FinitePartUnbounded { eps } => format!(
            "finite part at eps^{eps} has an unbounded radius (column, boundary, solve, \
             truncation, transport and matching error bounds are not produced)"
        ),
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
pub fn release(decision: &EndpointDecision, p: Precision) -> Result<C> {
    release_at(decision, p, "projection")
}

fn release_at(decision: &EndpointDecision, p: Precision, site: &str) -> Result<C> {
    match decision {
        EndpointDecision::CertifiedZero { finite_parts, .. } => {
            let finite = finite_parts
                .get(&0)
                .ok_or_else(|| Error::EndpointConflict {
                    key: None,
                    reason: format!("{site}: CertifiedZero without an eps^0 finite part"),
                })?;
            midpoint(finite, p).map_err(|why| Error::EndpointConflict {
                key: None,
                reason: format!("{site}: finite-part midpoint: {why}"),
            })
        }
        EndpointDecision::CertifiedDivergent { key, proof, .. } => {
            Err(Error::CertifiedDivergence {
                key: format!("{key} ({site})"),
                proof: format!("{proof:?}"),
            })
        }
        EndpointDecision::ConflictFailClosed { key, reason } => Err(Error::EndpointConflict {
            key: key.as_ref().map(|k| format!("{k} ({site})")),
            reason: format!("{reason:?}"),
        }),
        EndpointDecision::Indeterminate { reason, .. } => Err(Error::EndpointWithheld {
            cause: format!(
                "Indeterminate at the {site} projection; {}",
                if reason.is_retryable() {
                    "exact data and error budgets are not produced, so a retry cannot change it"
                } else {
                    "not retryable"
                }
            ),
            reason: reason_text(reason),
        }),
    }
}

fn big_rat(q: &Rational) -> std::result::Result<BigRat, String> {
    BigRat::parse(&q.to_string()).map_err(|e| format!("rational {q}: {e:?}"))
}

fn rational_of(q: &BigRat) -> std::result::Result<Rational, String> {
    let text = q.to_string();
    let (n, d) = text.split_once('/').unwrap_or((&text, "1"));
    let n = n
        .parse::<symbolica::domains::integer::Integer>()
        .map_err(|_| format!("numerator of {text}"))?;
    let d = d
        .parse::<symbolica::domains::integer::Integer>()
        .map_err(|_| format!("denominator of {text}"))?;
    Ok(Rational::from((n, d)))
}

fn midpoint(b: &CBall, p: Precision) -> std::result::Result<C, String> {
    let re = rational_of(&b.re.mid.to_rat().map_err(|e| format!("{e:?}"))?)?;
    let im = rational_of(&b.im.mid.to_rat().map_err(|e| format!("{e:?}"))?)?;
    let re = p.rational(&re).re;
    let im = p.rational(&im).re;
    Ok(C::new(re, im))
}

/// Box of a computed floating-point value: its midpoint, exactly. Its error
/// is not known here and is accounted as unbounded in the [`ErrorBudget`].
fn float_box(x: &C, bits: u32) -> std::result::Result<CBall, String> {
    let ball = |f: &Float| -> std::result::Result<Ball, String> {
        Ball::from_rat(&big_rat(&f.to_rational())?, bits).map_err(|e| format!("{e:?}"))
    };
    Ok(CBall {
        re: ball(&x.re)?,
        im: ball(&x.im)?,
    })
}

fn gauss_of(a: &Atom) -> Option<GaussRat> {
    if let AtomView::Num(n) = a.as_view()
        && let symbolica::coefficient::Coefficient::Complex(c) = n.get_coeff_view().to_owned()
    {
        return Some(GaussRat::new(big_rat(&c.re).ok()?, big_rat(&c.im).ok()?));
    }
    None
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

/// The exponent a sampled flow knows: its value at the sample only.
fn sampled_exponent(exponent: &Atom, epsilon: Symbol, sample: &Rational) -> ColumnExponent {
    let rule = BTreeMap::from([(Atom::var(epsilon), Atom::num(sample.clone()))]);
    let value = crate::family::substitute(exponent, &rule).expand();
    match gauss_of(&value) {
        Some(v) if v.im.is_zero() => ColumnExponent::SampledOnly(v.re),
        Some(v) => ColumnExponent::Complex { re: v.re, im: v.im },
        None => ColumnExponent::Symbolic(exponent.to_string()),
    }
}

/// One target weight, specialized exactly at the regulator sample: a
/// rational function of `eta` alone with exact Gaussian-rational
/// coefficients, or a reason why it is not one.
fn specialize_weight(
    weight: &Atom,
    epsilon: Symbol,
    eta: Symbol,
    sample: Option<&Rational>,
) -> std::result::Result<Atom, String> {
    let has = |a: &Atom, s: Symbol| {
        a.get_all_indeterminates(true)
            .iter()
            .any(|v| matches!(v, AtomView::Var(x) if x.get_symbol() == s))
    };
    let specialized = if has(weight, epsilon) {
        let sample = sample.ok_or_else(|| {
            "a target weight depends on the regulator and the projection has no exact \
             regulator sample"
                .to_string()
        })?;
        // Specialize numerator and denominator separately: a denominator
        // that vanishes at the sample is refused, never divided by.
        let rational: RationalPolynomial<IntegerRing, u16> = weight
            .try_to_rational_polynomial(&Q, &Z, None)
            .map_err(|e| format!("target weight is not an exact rational function: {e}"))?;
        let rule = BTreeMap::from([(Atom::var(epsilon), Atom::num(sample.clone()))]);
        let numerator =
            crate::family::substitute(&rational.numerator.to_expression(), &rule).expand();
        let denominator =
            crate::family::substitute(&rational.denominator.to_expression(), &rule).expand();
        if denominator.is_zero() {
            return Err(format!(
                "a target weight denominator vanishes at the regulator sample {sample}"
            ));
        }
        (numerator / denominator).together().cancel()
    } else {
        weight.clone()
    };
    if specialized
        .get_all_indeterminates(true)
        .iter()
        .any(|v| !matches!(v, AtomView::Var(x) if x.get_symbol() == eta))
    {
        return Err(format!(
            "a specialized target weight depends on symbols other than the endpoint variable: \
             {specialized}"
        ));
    }
    Ok(specialized)
}

/// Exact Laurent coefficients `(power, coefficient)` of a specialized weight
/// for powers `<= through`.
fn weight_series(
    weight: &Atom,
    eta: Symbol,
    through: i64,
) -> std::result::Result<Vec<(i64, GaussRat)>, String> {
    let expansion = weight
        .series(eta, 0, through + 1)
        .map_err(|e| format!("target weight series: {e}"))?;
    let mut out = Vec::new();
    for (power, coefficient) in expansion.terms() {
        let power = power
            .to_string()
            .parse::<i64>()
            .map_err(|_| "noninteger target weight power".to_string())?;
        if power > through {
            continue;
        }
        let c = gauss_of(&coefficient).ok_or_else(|| {
            format!("target weight coefficient is not an exact number: {coefficient}")
        })?;
        if !(c.re.is_zero() && c.im.is_zero()) {
            out.push((power, c));
        }
    }
    Ok(out)
}

const MAX_FOLDED_TERMS: i64 = 10_000;

/// The exact specification of one projection and the specialized weights.
pub fn expansion_spec(
    gate: &EndpointGate,
    basis: &FrobeniusBasis,
    weights: &[Atom],
    epsilon: Symbol,
    eta: Symbol,
) -> std::result::Result<(ExpansionSpec, Vec<Atom>), String> {
    let mut specialized = Vec::with_capacity(weights.len());
    let mut lowest = None::<i64>;
    for weight in weights {
        let w = specialize_weight(weight, epsilon, eta, gate.epsilon_sample.as_ref())?;
        if !w.is_zero() {
            let v = crate::frobenius::valuation(&w, eta).map_err(|e| e.to_string())?;
            lowest = Some(lowest.map_or(v, |l| l.min(v)));
        }
        specialized.push(w);
    }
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
        let exponent = match &gate.exponents {
            ExponentProvenance::Exact => column_exponent(&column.exponent, epsilon),
            ExponentProvenance::SampledAt(sample) => {
                sampled_exponent(&column.exponent, epsilon, sample)
            }
        };
        columns.push(ColumnSpec {
            id: format!("c{j}"),
            exponent,
            max_log: u32::try_from(max_log).map_err(|_| "log degree".to_string())?,
            series_order: u32::try_from(series_order).map_err(|_| "series order".to_string())?,
            series_eps: (0, 0),
            constant_eps: (0, 0),
        });
    }
    let basis_id = format!(
        "rustflow-frobenius:{}",
        blake3::hash(
            format!(
                "{}|{:?}|{}",
                basis.precision.bits,
                basis
                    .columns
                    .iter()
                    .map(|c| (c.exponent.to_string(), c.coefficients.len()))
                    .collect::<Vec<_>>(),
                columns.len()
            )
            .as_bytes()
        )
        .to_hex()
    );
    let target_id = format!(
        "weights:{}",
        blake3::hash(
            specialized
                .iter()
                .map(|w| w.to_string())
                .collect::<Vec<_>>()
                .join("|")
                .as_bytes()
        )
        .to_hex()
    );
    Ok((
        ExpansionSpec {
            basis_id,
            target_id,
            sample_id: gate
                .epsilon_sample
                .as_ref()
                .map_or_else(|| "no-regulator-sample".into(), |e| format!("epsilon={e}")),
            chart: "eta".into(),
            branch: "principal".into(),
            normalization: "native".into(),
            columns,
            // The folded weight: one unit term at the smallest exact
            // valuation. No nonzero weight leaves the inventory empty, which
            // the reference checker refuses (`EmptyTarget`).
            weights: lowest
                .map(|power| WeightTerm {
                    power,
                    log: 0,
                    eps_order: 0,
                    coeff: GaussRat::one(),
                })
                .into_iter()
                .collect(),
            target_eps: (0, 0),
        },
        specialized,
    ))
}

/// Boxes of the folded column coefficients `y_jkl` required by the
/// inventory: per-operation directed rounding over the exact weight
/// coefficients and the computed series coefficients.
fn folded_boxes(
    inventory: &ExpectedInventory,
    basis: &FrobeniusBasis,
    weights: &[Atom],
    eta: Symbol,
    bits: u32,
) -> std::result::Result<ColumnBoxes, String> {
    let lowest = inventory.spec().weights[0].power;
    let mut needed = BTreeSet::<CoeffIndex>::new();
    for summands in inventory.divergent().values() {
        needed.extend(summands.iter().map(|s| s.coeff.clone()));
    }
    for summands in inventory.finite().values() {
        needed.extend(summands.iter().map(|s| s.coeff.clone()));
    }
    let through_k = i64::from(needed.iter().map(|c| c.k).max().unwrap_or(0));
    if through_k > MAX_FOLDED_TERMS {
        return Err(format!(
            "folded series needs {through_k} > {MAX_FOLDED_TERMS} terms"
        ));
    }
    let through = lowest
        .checked_add(through_k)
        .ok_or_else(|| "weight power range".to_string())?;
    let series = weights
        .iter()
        .map(|w| {
            if w.is_zero() {
                Ok(vec![])
            } else {
                weight_series(w, eta, through)
            }
        })
        .collect::<std::result::Result<Vec<_>, _>>()?;
    let mut boxes = BTreeMap::new();
    for index in needed {
        let column = &basis.columns[index.column];
        let mut acc = CBall::zero();
        for (i, terms) in series.iter().enumerate() {
            for (power, coefficient) in terms {
                let shift = power - lowest;
                let Some(source) = i64::from(index.k).checked_sub(shift) else {
                    continue;
                };
                if source < 0 {
                    continue;
                }
                let x = column
                    .coefficients
                    .get(source as usize)
                    .and_then(|logs| logs.get(index.log as usize))
                    .and_then(|row| row.get(i))
                    .ok_or_else(|| format!("no series coefficient for {index:?}, component {i}"))?;
                let w = CBall::from_gauss(coefficient, bits).map_err(|e| format!("{e:?}"))?;
                let term = w
                    .mul(&float_box(x, bits)?, bits)
                    .map_err(|e| format!("{e:?}"))?;
                acc = acc.add(&term, bits).map_err(|e| format!("{e:?}"))?;
            }
        }
        boxes.insert(index, acc);
    }
    Ok(ColumnBoxes {
        basis_id: inventory.spec().basis_id.clone(),
        sample_id: inventory.spec().sample_id.clone(),
        boxes,
    })
}

fn decide(
    gate: &EndpointGate,
    basis: &FrobeniusBasis,
    constants: &[C],
    weights: &[Atom],
    epsilon: Symbol,
    eta: Symbol,
) -> EndpointDecision {
    let Some(digits) = gate.tolerance_digits() else {
        return EndpointDecision::inventory_unavailable(
            "no exact tolerance: the projection has neither flow digits nor an explicit \
             tolerance_digits",
        );
    };
    let tolerance = match Tolerance::pow10_neg(digits, NormKind::Modulus) {
        Ok(t) => t,
        Err(e) => return EndpointDecision::inventory_unavailable(&format!("tolerance: {e:?}")),
    };
    let (spec, specialized) = match expansion_spec(gate, basis, weights, epsilon, eta) {
        Ok(x) => x,
        Err(why) => return EndpointDecision::inventory_unavailable(&why),
    };
    let inventory = match ExpectedInventory::build(&spec) {
        Ok(inventory) => inventory,
        Err(e) => return EndpointDecision::inventory_unavailable(&format!("{e:?}")),
    };
    let bits = basis.precision.bits;
    let columns = match folded_boxes(&inventory, basis, &specialized, eta, bits) {
        Ok(c) => c,
        Err(why) => return EndpointDecision::inventory_unavailable(&why),
    };
    // The constants' own (solve, boundary, transport) errors are not
    // produced: they are part of the unknown budget below.
    let constants = match constants
        .iter()
        .map(|c| float_box(c, bits))
        .collect::<std::result::Result<Vec<_>, _>>()
    {
        Ok(c) => c,
        Err(why) => return EndpointDecision::inventory_unavailable(&why),
    };
    // Unknowns are (column, constant epsilon order); one order per column.
    let constants = inventory
        .unknowns()
        .iter()
        .map(|(id, _)| {
            id.strip_prefix('c')
                .and_then(|j| j.parse::<usize>().ok())
                .and_then(|j| constants.get(j).cloned())
        })
        .collect::<Option<Vec<_>>>();
    let Some(constants) = constants else {
        return EndpointDecision::inventory_unavailable("unknown labels do not name columns");
    };
    let (modes, finite) = match super::projection::evaluate(
        &inventory,
        &columns,
        &constants,
        &BTreeMap::new(),
        &ErrorBudget::unknown(),
        &ErrorBudget::unknown(),
        None,
        bits,
    ) {
        Ok(x) => x,
        Err(e) => return EndpointDecision::inventory_unavailable(&format!("projection: {e:?}")),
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
