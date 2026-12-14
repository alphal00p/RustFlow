//! The endpoint decision: three outcomes plus fail-closed, over ONE complete
//! inventory, ONE joint boundary system and bound evidence.
//!
//! Per divergent key:
//!
//! | exact evidence                     | enclosure contains 0 | enclosure excludes 0 |
//! |------------------------------------|----------------------|----------------------|
//! | verified witness (`d = 0` exactly) | zero                 | **fail closed**      |
//! | exact nonzero value `v`            | divergent if `v` in enclosure, else **fail closed** | same |
//! | none / not in row span / unresolved| indeterminate        | divergent            |
//! | invalid witness / bad system / bad binding | **fail closed** | **fail closed**  |
//!
//! Precedence: fail closed, then unsupported regulator-dependent powers
//! (withhold, never retried), then divergence, then indeterminate. Release
//! needs every divergent key to be a verified zero and every finite part to
//! meet the exact tolerance in the specified norm (`must_fix #3`).

use crate::endpoint_cert::arith::{AResult, ArithError};
use crate::endpoint_cert::ball::{CBall, Mag};
use crate::endpoint_cert::exact::{BindingError, ExactColumnData};
use crate::endpoint_cert::inventory::{ExpectedInventory, InventoryKey};
use crate::endpoint_cert::rational::{BigRat, GaussRat};
use crate::endpoint_cert::witness::{JointBoundarySystem, Membership, WitnessError};
use std::collections::{BTreeMap, BTreeSet};

/// Separately accounted error radii *not already inside the boxes* (absolute
/// modulus bounds, rounded upward). A component that is not produced is
/// unbounded, never zero.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ErrorBudget {
    pub boundary: Mag,
    pub solve: Mag,
    pub truncation: Mag,
    pub transport: Mag,
    pub matching: Mag,
}
impl ErrorBudget {
    /// Every component is already inside the boxes (verified producers only).
    pub fn inside_boxes() -> Self {
        Self {
            boundary: Mag::zero(),
            solve: Mag::zero(),
            truncation: Mag::zero(),
            transport: Mag::zero(),
            matching: Mag::zero(),
        }
    }
    /// Components that were not computed are unbounded, never zero.
    pub fn unknown() -> Self {
        Self {
            boundary: Mag::infinite(),
            solve: Mag::infinite(),
            truncation: Mag::infinite(),
            transport: Mag::infinite(),
            matching: Mag::infinite(),
        }
    }
    pub fn total(&self) -> AResult<Mag> {
        self.boundary
            .add(&self.solve)?
            .add(&self.truncation)?
            .add(&self.transport)?
            .add(&self.matching)
    }
}

/// Which norm the finite-part tolerance constrains.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NormKind {
    /// `|z - z_mid| <= tol` for the complex modulus (default, rigorous:
    /// `r_re^2 + r_im^2 <= tol^2` checked exactly).
    Modulus,
    /// `max(|re - re_mid|, |im - im_mid|) <= tol`.
    ComponentMax,
}

/// Exact, finite, positive absolute tolerance. Never a rounded-up dyadic.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Tolerance {
    abs: BigRat,
    norm: NormKind,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum FiniteCheck {
    Within,
    /// The upward radius in the specified norm exceeds the exact tolerance.
    Over,
    /// Some radius is unbounded: never within any tolerance.
    Unbounded,
}

impl Tolerance {
    pub fn new(abs: BigRat, norm: NormKind) -> Result<Self, ArithError> {
        if abs.signum() <= 0 {
            return Err(ArithError::Limit {
                what: "tolerance",
                value: abs.to_string(),
                limit: "> 0".into(),
            });
        }
        Ok(Self { abs, norm })
    }
    /// Exactly `10^-digits` (rational, not rounded).
    pub fn pow10_neg(digits: u32, norm: NormKind) -> AResult<Self> {
        Self::new(BigRat::pow10(-i64::from(digits))?, norm)
    }
    pub fn abs(&self) -> &BigRat {
        &self.abs
    }
    pub fn norm(&self) -> NormKind {
        self.norm
    }
    /// Compare the upward radii of `value` inflated by `extra` exactly.
    pub fn check(&self, value: &CBall, extra: &Mag) -> AResult<FiniteCheck> {
        let re = value.re.rad.add(extra)?;
        let im = value.im.rad.add(extra)?;
        let (Some(re), Some(im)) = (re.to_rat()?, im.to_rat()?) else {
            return Ok(FiniteCheck::Unbounded);
        };
        let within = match self.norm {
            NormKind::Modulus => &(&re * &re) + &(&im * &im) <= &self.abs * &self.abs,
            NormKind::ComponentMax => re <= self.abs && im <= self.abs,
        };
        Ok(if within {
            FiniteCheck::Within
        } else {
            FiniteCheck::Over
        })
    }
}

/// Evidence for one divergent key, bound to the inventory and the system.
#[derive(Clone, Debug)]
pub struct ModeEvidence {
    pub key: InventoryKey,
    pub inventory_id: String,
    pub key_digest: String,
    pub summands: usize,
    pub system_id: Option<String>,
    pub value: CBall,
    pub budget: ErrorBudget,
    /// A producer witness, verified independently; `None` lets the checker search.
    pub witness: Option<Vec<GaussRat>>,
}

/// Evidence for the finite part at one target epsilon order.
#[derive(Clone, Debug)]
pub struct FiniteEvidence {
    pub eps: i64,
    pub inventory_id: String,
    pub key_digest: String,
    pub summands: usize,
    pub value: CBall,
    pub budget: ErrorBudget,
}

/// Everything one certification needs, bound together.
#[derive(Clone, Debug)]
pub struct CertificationInput<'a> {
    pub inventory: &'a ExpectedInventory,
    pub exact: Option<&'a ExactColumnData>,
    pub system: Option<&'a JointBoundarySystem>,
    pub modes: Vec<ModeEvidence>,
    pub finite: Vec<FiniteEvidence>,
    pub tolerance: Tolerance,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ModeVerdict {
    WitnessZero { y: Vec<GaussRat> },
    ExactNonzero { value: GaussRat },
    EnclosureExcludesZero,
    Unresolved { why: String },
}

#[derive(Clone, Debug)]
pub struct ModeReport {
    pub key: InventoryKey,
    pub verdict: ModeVerdict,
    pub enclosure: CBall,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum FailClosedReason {
    /// The producer's witness does not verify exactly.
    InvalidWitness(WitnessError),
    /// A witness was supplied but no exact data exist to check it.
    WitnessWithoutExactData,
    /// The joint boundary system is inconsistent, circular or unreviewed.
    BoundaryRejected(WitnessError),
    /// The system is bound to a different basis, sample or unknown labelling.
    SystemBinding(&'static str),
    /// Exact column data do not match the inventory.
    Binding(BindingError),
    /// A verified exact zero, but the numerical enclosure excludes zero.
    WitnessEnclosureConflict,
    /// An exactly determined value lies outside the numerical enclosure.
    ExactValueEnclosureConflict {
        value: GaussRat,
    },
    /// An inventory key has no evidence.
    MissingKey,
    /// Evidence for a key that is not in the inventory.
    ExtraKey,
    DuplicateMode,
    /// Evidence computed from another inventory or summand list.
    StaleEvidence {
        what: &'static str,
    },
    /// Evidence bound to a different boundary system than the one supplied.
    MismatchedSystem {
        expected: Option<String>,
        found: Option<String>,
    },
    /// Evidence summed over fewer (or more) summands than the inventory lists.
    ShortEvidence {
        expected: usize,
        found: usize,
    },
    MissingFinitePart {
        eps: i64,
    },
    Arith(ArithError),
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum DivergenceProof {
    EnclosureExcludesZero,
    ExactNonzero { value: GaussRat },
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum IndeterminateReason {
    DivergentModesUnresolved {
        keys: Vec<InventoryKey>,
    },
    FinitePartOverBudget {
        eps: i64,
    },
    FinitePartUnbounded {
        eps: i64,
    },
    /// Regulator-dependent powers without a specified physical branch selection.
    UnsupportedRegulatorPower {
        summands: usize,
    },
    /// No exact inventory exists for this projection (e.g. a replayed log).
    InventoryUnavailable {
        why: String,
    },
}
impl IndeterminateReason {
    /// Whether a fresh evaluation from original inputs at higher settings
    /// could change the outcome. Unsupported powers and missing inventories
    /// are withheld at once.
    pub fn is_retryable(&self) -> bool {
        !matches!(
            self,
            Self::UnsupportedRegulatorPower { .. } | Self::InventoryUnavailable { .. }
        )
    }
}

#[derive(Clone, Debug)]
pub enum EndpointDecision {
    CertifiedZero {
        finite_parts: BTreeMap<i64, CBall>,
        reports: Vec<ModeReport>,
    },
    CertifiedDivergent {
        key: InventoryKey,
        proof: DivergenceProof,
        reports: Vec<ModeReport>,
    },
    Indeterminate {
        reason: IndeterminateReason,
        reports: Vec<ModeReport>,
    },
    ConflictFailClosed {
        key: Option<InventoryKey>,
        reason: FailClosedReason,
    },
}
impl EndpointDecision {
    pub fn label(&self) -> &'static str {
        match self {
            Self::CertifiedZero { .. } => "CertifiedZero",
            Self::CertifiedDivergent { .. } => "CertifiedDivergent",
            Self::Indeterminate { .. } => "Indeterminate",
            Self::ConflictFailClosed { .. } => "ConflictFailClosed",
        }
    }
    pub fn is_certified_zero(&self) -> bool {
        matches!(self, Self::CertifiedZero { .. })
    }
    pub fn inventory_unavailable(why: &str) -> Self {
        Self::Indeterminate {
            reason: IndeterminateReason::InventoryUnavailable { why: why.into() },
            reports: vec![],
        }
    }
    fn fail(key: Option<&InventoryKey>, reason: FailClosedReason) -> Self {
        Self::ConflictFailClosed {
            key: key.cloned(),
            reason,
        }
    }
}

fn is_boundary_fault(e: &WitnessError) -> bool {
    matches!(
        e,
        WitnessError::InconsistentBoundary { .. }
            | WitnessError::CircularPremise { .. }
            | WitnessError::EmptyBinding { .. }
            | WitnessError::MissingProvenance { .. }
            | WitnessError::UnreviewedDerivation { .. }
            | WitnessError::DerivationBasisMismatch { .. }
    )
}

enum Classified {
    Verdict(ModeVerdict),
    Fail(FailClosedReason),
}

fn classify(
    ev: &ModeEvidence,
    enclosure: &CBall,
    inv: &ExpectedInventory,
    exact: Option<&ExactColumnData>,
    system: &JointBoundarySystem,
) -> AResult<Classified> {
    let excludes = enclosure.excludes_zero();
    let membership = match exact {
        None => {
            if ev.witness.is_some() {
                return Ok(Classified::Fail(FailClosedReason::WitnessWithoutExactData));
            }
            None
        }
        Some(x) => {
            let mode = match x.affine_form(inv, &ev.key) {
                Ok(m) => m,
                Err(e) => return Ok(Classified::Fail(FailClosedReason::Binding(e))),
            };
            let outcome = match &ev.witness {
                Some(y) => system
                    .verify_witness(&mode, y)
                    .map(|()| Membership::Zero { y: y.clone() }),
                None => system.membership(&mode),
            };
            match outcome {
                Ok(m) => Some(m),
                Err(e) if is_boundary_fault(&e) => {
                    return Ok(Classified::Fail(FailClosedReason::BoundaryRejected(e)));
                }
                Err(e) => return Ok(Classified::Fail(FailClosedReason::InvalidWitness(e))),
            }
        }
    };
    Ok(match membership {
        Some(Membership::Zero { y }) => {
            if excludes {
                Classified::Fail(FailClosedReason::WitnessEnclosureConflict)
            } else {
                Classified::Verdict(ModeVerdict::WitnessZero { y })
            }
        }
        Some(Membership::ExactNonzero { value, .. }) => {
            if enclosure.contains_gauss(&value)? {
                Classified::Verdict(ModeVerdict::ExactNonzero { value })
            } else {
                Classified::Fail(FailClosedReason::ExactValueEnclosureConflict { value })
            }
        }
        _ if excludes => Classified::Verdict(ModeVerdict::EnclosureExcludesZero),
        None => Classified::Verdict(ModeVerdict::Unresolved {
            why: "no exact column data supplied".into(),
        }),
        Some(Membership::NotInRowSpan) => Classified::Verdict(ModeVerdict::Unresolved {
            why: "w is not in the row space of A".into(),
        }),
        Some(Membership::Unresolved { inputs }) => Classified::Verdict(ModeVerdict::Unresolved {
            why: format!(
                "transcendental inputs without exact identities: {}",
                inputs.join(", ")
            ),
        }),
    })
}

/// Check identities and coverage of all evidence against the inventory and system.
fn check_binding(
    input: &CertificationInput<'_>,
    system_id: &Option<String>,
) -> Result<(), Box<EndpointDecision>> {
    let inv = input.inventory;
    let mut seen = BTreeSet::new();
    for ev in &input.modes {
        let k = Some(&ev.key);
        if ev.inventory_id != inv.id() {
            return Err(Box::new(EndpointDecision::fail(
                k,
                FailClosedReason::StaleEvidence {
                    what: "inventory id",
                },
            )));
        }
        let Some(expected) = inv.divergent().get(&ev.key) else {
            return Err(Box::new(EndpointDecision::fail(
                k,
                FailClosedReason::ExtraKey,
            )));
        };
        if !seen.insert(ev.key.clone()) {
            return Err(Box::new(EndpointDecision::fail(
                k,
                FailClosedReason::DuplicateMode,
            )));
        }
        if ev.summands != expected.len() {
            return Err(Box::new(EndpointDecision::fail(
                k,
                FailClosedReason::ShortEvidence {
                    expected: expected.len(),
                    found: ev.summands,
                },
            )));
        }
        if inv.key_digest(&ev.key).as_deref() != Some(ev.key_digest.as_str()) {
            return Err(Box::new(EndpointDecision::fail(
                k,
                FailClosedReason::StaleEvidence {
                    what: "summand digest",
                },
            )));
        }
        if &ev.system_id != system_id {
            return Err(Box::new(EndpointDecision::fail(
                k,
                FailClosedReason::MismatchedSystem {
                    expected: system_id.clone(),
                    found: ev.system_id.clone(),
                },
            )));
        }
    }
    if let Some(missing) = inv.divergent().keys().find(|k| !seen.contains(*k)) {
        return Err(Box::new(EndpointDecision::fail(
            Some(missing),
            FailClosedReason::MissingKey,
        )));
    }
    let mut seen_f = BTreeSet::new();
    for f in &input.finite {
        if f.inventory_id != inv.id() {
            return Err(Box::new(EndpointDecision::fail(
                None,
                FailClosedReason::StaleEvidence {
                    what: "finite inventory id",
                },
            )));
        }
        let Some(expected) = inv.finite().get(&f.eps) else {
            return Err(Box::new(EndpointDecision::fail(
                None,
                FailClosedReason::ExtraKey,
            )));
        };
        if !seen_f.insert(f.eps) {
            return Err(Box::new(EndpointDecision::fail(
                None,
                FailClosedReason::DuplicateMode,
            )));
        }
        if f.summands != expected.len() {
            return Err(Box::new(EndpointDecision::fail(
                None,
                FailClosedReason::ShortEvidence {
                    expected: expected.len(),
                    found: f.summands,
                },
            )));
        }
        if inv.finite_digest(f.eps).as_deref() != Some(f.key_digest.as_str()) {
            return Err(Box::new(EndpointDecision::fail(
                None,
                FailClosedReason::StaleEvidence {
                    what: "finite digest",
                },
            )));
        }
    }
    if let Some(eps) = inv.finite().keys().find(|e| !seen_f.contains(*e)) {
        return Err(Box::new(EndpointDecision::fail(
            None,
            FailClosedReason::MissingFinitePart { eps: *eps },
        )));
    }
    Ok(())
}

/// Decide one endpoint projection.
pub fn certify(input: &CertificationInput<'_>) -> EndpointDecision {
    match certify_inner(input) {
        Ok(d) => d,
        Err(e) => EndpointDecision::fail(None, FailClosedReason::Arith(e)),
    }
}

fn certify_inner(input: &CertificationInput<'_>) -> AResult<EndpointDecision> {
    let inv = input.inventory;
    let spec = inv.spec();
    if let Some(x) = input.exact {
        if let Err(e) = x.check_against(inv) {
            return Ok(EndpointDecision::fail(None, FailClosedReason::Binding(e)));
        }
    }
    // The single joint system: binding and joint validation of ALL original
    // conditions, even if the inventory has no divergent key.
    let empty = JointBoundarySystem::empty(&spec.basis_id, &spec.sample_id, inv.unknowns());
    let (system, system_id) = match input.system {
        Some(s) => {
            if s.basis_id != spec.basis_id {
                return Ok(EndpointDecision::fail(
                    None,
                    FailClosedReason::SystemBinding("basis id"),
                ));
            }
            if s.sample_id != spec.sample_id {
                return Ok(EndpointDecision::fail(
                    None,
                    FailClosedReason::SystemBinding("sample id"),
                ));
            }
            if s.unknowns != inv.unknowns() {
                return Ok(EndpointDecision::fail(
                    None,
                    FailClosedReason::SystemBinding("unknown labels"),
                ));
            }
            if let Err(e) = s.validate() {
                return Ok(EndpointDecision::fail(
                    None,
                    FailClosedReason::BoundaryRejected(e),
                ));
            }
            (s, Some(s.id()))
        }
        None => (&empty, None),
    };
    if let Err(d) = check_binding(input, &system_id) {
        return Ok(*d);
    }
    let mut reports = Vec::new();
    let mut divergent: Option<(InventoryKey, DivergenceProof)> = None;
    let mut unresolved = Vec::new();
    let mut modes: Vec<&ModeEvidence> = input.modes.iter().collect();
    modes.sort_by(|a, b| a.key.cmp(&b.key));
    for ev in modes {
        let enclosure = ev.value.inflate(&ev.budget.total()?)?;
        let verdict = match classify(ev, &enclosure, inv, input.exact, system)? {
            Classified::Fail(reason) => return Ok(EndpointDecision::fail(Some(&ev.key), reason)),
            Classified::Verdict(v) => v,
        };
        match &verdict {
            ModeVerdict::EnclosureExcludesZero if divergent.is_none() => {
                divergent = Some((ev.key.clone(), DivergenceProof::EnclosureExcludesZero));
            }
            ModeVerdict::ExactNonzero { value } if divergent.is_none() => {
                divergent = Some((
                    ev.key.clone(),
                    DivergenceProof::ExactNonzero {
                        value: value.clone(),
                    },
                ));
            }
            ModeVerdict::Unresolved { .. } => unresolved.push(ev.key.clone()),
            _ => {}
        }
        reports.push(ModeReport {
            key: ev.key.clone(),
            verdict,
            enclosure,
        });
    }
    // Finite parts: exact consistency first (a conflict fails closed).
    let mut finite_parts = BTreeMap::new();
    let mut finite: Vec<&FiniteEvidence> = input.finite.iter().collect();
    finite.sort_by_key(|f| f.eps);
    for f in &finite {
        let enclosure = f.value.inflate(&f.budget.total()?)?;
        if let Some(x) = input.exact {
            let form = match x.finite_form(inv, f.eps) {
                Ok(m) => m,
                Err(e) => return Ok(EndpointDecision::fail(None, FailClosedReason::Binding(e))),
            };
            let value = match system.membership(&form) {
                Ok(Membership::Zero { .. }) => Some(GaussRat::zero()),
                Ok(Membership::ExactNonzero { value, .. }) => Some(value),
                Ok(_) => None,
                Err(e) => {
                    return Ok(EndpointDecision::fail(
                        None,
                        FailClosedReason::BoundaryRejected(e),
                    ));
                }
            };
            if let Some(value) = value {
                if !enclosure.contains_gauss(&value)? {
                    return Ok(EndpointDecision::fail(
                        None,
                        FailClosedReason::ExactValueEnclosureConflict { value },
                    ));
                }
            }
        }
        finite_parts.insert(f.eps, enclosure);
    }
    if !inv.regulator_dependent().is_empty() {
        return Ok(EndpointDecision::Indeterminate {
            reason: IndeterminateReason::UnsupportedRegulatorPower {
                summands: inv.regulator_dependent().len(),
            },
            reports,
        });
    }
    if let Some((key, proof)) = divergent {
        return Ok(EndpointDecision::CertifiedDivergent {
            key,
            proof,
            reports,
        });
    }
    if !unresolved.is_empty() {
        return Ok(EndpointDecision::Indeterminate {
            reason: IndeterminateReason::DivergentModesUnresolved { keys: unresolved },
            reports,
        });
    }
    for f in finite {
        match input.tolerance.check(&f.value, &f.budget.total()?)? {
            FiniteCheck::Within => {}
            FiniteCheck::Over => {
                return Ok(EndpointDecision::Indeterminate {
                    reason: IndeterminateReason::FinitePartOverBudget { eps: f.eps },
                    reports,
                });
            }
            FiniteCheck::Unbounded => {
                return Ok(EndpointDecision::Indeterminate {
                    reason: IndeterminateReason::FinitePartUnbounded { eps: f.eps },
                    reports,
                });
            }
        }
    }
    Ok(EndpointDecision::CertifiedZero {
        finite_parts,
        reports,
    })
}

/// Settings of one evaluation, from original inputs.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RetrySettings {
    pub attempt: u32,
    pub working_bits: u32,
    pub boundary_digits: u32,
    pub series_order: u32,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WithholdCause {
    /// Every scheduled attempt was used while indeterminate.
    CapExhausted,
    /// The indeterminate reason cannot change under higher settings.
    NotRetryable,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum NextAction {
    Release,
    /// Terminal: never retried on another grid or precision.
    RejectDivergent,
    /// Terminal: never retried.
    FailClosed,
    /// A fresh precision request: recompute from original inputs with these settings.
    Retry(RetrySettings),
    Withhold {
        attempts: u32,
        cause: WithholdCause,
    },
}

/// Immutable retry schedule, fixed at construction from the *initial*
/// options. Guard digits only budget how far precision may be raised; they
/// never widen an acceptance threshold. The total number of evaluations is
/// bounded by `max_attempts + 1`.
#[derive(Clone, Debug)]
pub struct RetryPolicy {
    schedule: Vec<RetrySettings>,
    cap_bits: u32,
}

/// `ceil(g * log2(10))` from above with the exact rational `33219280949 / 10^10 > log2 10`.
fn guard_bits(guard_digits: u32) -> AResult<u32> {
    let num = u128::from(guard_digits) * 33_219_280_949;
    let bits = num.div_ceil(10_000_000_000);
    u32::try_from(bits).map_err(|_| ArithError::Overflow("guard bits"))
}

impl RetryPolicy {
    pub const MAX_ATTEMPTS: u32 = 32;

    pub fn new(
        guard_digits: u32,
        initial_bits: u32,
        initial_boundary_digits: u32,
        initial_series_order: u32,
        max_attempts: u32,
        series_order_step: u32,
    ) -> AResult<Self> {
        if initial_bits < 2 {
            return Err(ArithError::Precision("initial bits below 2"));
        }
        if max_attempts > Self::MAX_ATTEMPTS {
            return Err(ArithError::Limit {
                what: "retry attempts",
                value: max_attempts.to_string(),
                limit: Self::MAX_ATTEMPTS.to_string(),
            });
        }
        let ov = |w| ArithError::Overflow(w);
        let cap_bits = initial_bits
            .checked_add(guard_bits(guard_digits)?)
            .ok_or(ov("cap bits"))?;
        let span = u64::from(cap_bits - initial_bits);
        let mut schedule = vec![RetrySettings {
            attempt: 0,
            working_bits: initial_bits,
            boundary_digits: initial_boundary_digits,
            series_order: initial_series_order,
        }];
        for a in 1..=max_attempts {
            let bits = u64::from(initial_bits) + span * u64::from(a) / u64::from(max_attempts);
            let digits = u64::from(initial_boundary_digits)
                + u64::from(guard_digits) * u64::from(a) / u64::from(max_attempts);
            let order =
                u64::from(initial_series_order) + u64::from(series_order_step) * u64::from(a);
            schedule.push(RetrySettings {
                attempt: a,
                working_bits: u32::try_from(bits).map_err(|_| ov("retry bits"))?,
                boundary_digits: u32::try_from(digits).map_err(|_| ov("retry digits"))?,
                series_order: u32::try_from(order).map_err(|_| ov("retry order"))?,
            });
        }
        Ok(Self { schedule, cap_bits })
    }
    pub fn cap_bits(&self) -> u32 {
        self.cap_bits
    }
    pub fn max_attempts(&self) -> u32 {
        (self.schedule.len() - 1) as u32
    }
    pub fn initial(&self) -> RetrySettings {
        self.schedule[0]
    }
    /// Settings of retry `attempt` (1-based), or `None` past the cap.
    pub fn settings(&self, attempt: u32) -> Option<RetrySettings> {
        if attempt == 0 {
            None
        } else {
            self.schedule.get(attempt as usize).copied()
        }
    }
    /// Next action after `attempts_done` retries produced `decision`.
    pub fn next(&self, decision: &EndpointDecision, attempts_done: u32) -> NextAction {
        match decision {
            EndpointDecision::CertifiedZero { .. } => NextAction::Release,
            EndpointDecision::CertifiedDivergent { .. } => NextAction::RejectDivergent,
            EndpointDecision::ConflictFailClosed { .. } => NextAction::FailClosed,
            EndpointDecision::Indeterminate { reason, .. } if !reason.is_retryable() => {
                NextAction::Withhold {
                    attempts: attempts_done,
                    cause: WithholdCause::NotRetryable,
                }
            }
            EndpointDecision::Indeterminate { .. } => {
                match attempts_done.checked_add(1).and_then(|a| self.settings(a)) {
                    Some(s) => NextAction::Retry(s),
                    None => NextAction::Withhold {
                        attempts: attempts_done,
                        cause: WithholdCause::CapExhausted,
                    },
                }
            }
        }
    }
    /// Drive `evaluate(settings)` (each call recomputes from original inputs)
    /// until a final action. Returns the action and the trail.
    pub fn run<F>(&self, mut evaluate: F) -> (NextAction, Vec<(RetrySettings, &'static str)>)
    where
        F: FnMut(&RetrySettings) -> EndpointDecision,
    {
        let mut trail = Vec::new();
        let mut settings = self.initial();
        for _ in 0..self.schedule.len() {
            let d = evaluate(&settings);
            trail.push((settings, d.label()));
            match self.next(&d, settings.attempt) {
                NextAction::Retry(s) => settings = s,
                action => return (action, trail),
            }
        }
        unreachable!("the schedule bounds the number of evaluations")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn guard_bits_is_an_upper_bound_of_log2_10() {
        assert_eq!(guard_bits(24).unwrap(), 80); // 24 * 3.3219... = 79.73
        assert_eq!(guard_bits(100).unwrap(), 333);
        assert_eq!(guard_bits(0).unwrap(), 0);
        for g in 1..2000u32 {
            assert!(f64::from(guard_bits(g).unwrap()) >= f64::from(g) * std::f64::consts::LOG2_10);
        }
    }

    #[test]
    fn retry_arithmetic_overflow_is_controlled() {
        assert!(RetryPolicy::new(u32::MAX, u32::MAX - 1, 0, 0, 3, 16).is_err());
        assert!(RetryPolicy::new(0, 128, 0, u32::MAX, 3, 16).is_err());
        assert!(RetryPolicy::new(0, 128, 0, 0, 33, 16).is_err());
        assert!(RetryPolicy::new(0, 1, 0, 0, 3, 16).is_err());
    }
}
