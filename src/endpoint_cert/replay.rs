//! Replay of logged `project_limit` failures under the v2 contract.
//!
//! A logged failure gives the mode, the printed residual and printed largest
//! single contribution (`{:.3e}`), the working bits and the header settings.
//! v2 diagnosis (`must_fix #5`, replay correction):
//!
//! * **Proof evidence.** No config carries an exact basis, target weights or
//!   boundary identities, so no expected inventory can be built. The decision
//!   is `Indeterminate (InventoryUnavailable)` and the action is `Withhold`
//!   at once: a precision retry cannot create the missing exact data. No
//!   reruns occurred.
//! * **What the logs cannot show.** Printed residual = printed largest term
//!   only rules out strong suppression relative to that maximum at display
//!   precision. Three terms `S, -S, S` print exactly the same pair, so the
//!   logs do not rule out cancellation, do not establish `w != 0`, do not
//!   identify a dominant constant, do not bound the term count and do not give
//!   a complex box.
//! * **Conditional scalar thresholds.** `conditional_scalar_threshold_digits`
//!   is the smallest `D` with `printed residual +- half print unit +- 10^-D`
//!   excluding zero. It is conditional on negligible additional (conversion,
//!   norm, upstream) errors and is never an achieved precision or a retry
//!   prescription.
//! * **Effective settings.** The bank5 driver runs dual fit (config key
//!   `dual_fit` or `--dual-fit`); `fit.rs` overrides guard and series order
//!   with profiles (54 digits, order 64) and (65, 76). The logged bits equal
//!   `Precision::decimal(54 + arithmetic_guard)`. The header values
//!   (`digits + guard = 38`, `series_order`) are header assumptions only.
//! * **Hypothetical controls** use a synthetic one-column inventory with
//!   `w = 1` and an identity `c = 0` that exists in no config. They are
//!   reported separately and are never evidence.

use crate::endpoint_cert::ball::{Ball, CBall, Mag};
use crate::endpoint_cert::canonical::ModeKey;
use crate::endpoint_cert::decision::{
    CertificationInput, EndpointDecision, ErrorBudget, FiniteEvidence, ModeEvidence, NextAction,
    NormKind, RetryPolicy, Tolerance, certify,
};
use crate::endpoint_cert::exact::ExactColumnData;
use crate::endpoint_cert::inventory::{
    CoeffIndex, ColumnExponent, ColumnSpec, ExpansionSpec, ExpectedInventory, InventoryKey,
    RegulatedExponent, WeightTerm,
};
use crate::endpoint_cert::json::Json;
use crate::endpoint_cert::rational::{BigRat, GaussRat};
use crate::endpoint_cert::witness::{BoundaryRow, Derivation, JointBoundarySystem, RowKind};

/// `Precision::decimal(digits).bits` of RustFlow `numeric.rs` 102-107 at the pinned commit.
pub fn decimal_bits(digits: u32) -> u32 {
    digits * 3322 / 1000 + u32::from(digits * 3322 % 1000 != 0) + 16
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LogDiagnostics {
    /// The printed residual and printed largest term are the same text.
    pub printed_residual_equals_printed_largest: bool,
    /// Always false: `S, -S, S` prints the same pair.
    pub cancellation_ruled_out_by_logs: bool,
    /// Always false: no exact rows are logged.
    pub nonzero_w_established_by_logs: bool,
    pub term_count_bounded_by_logs: bool,
    pub complex_box_established_by_logs: bool,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct EffectiveSettings {
    pub dual_fit: bool,
    /// `(digits, series order)` of the fit profiles.
    pub profiles: Vec<(u32, u32)>,
    pub logged_bits_match_first_profile: bool,
    pub second_profile_bits: u32,
    /// Header `digits + guard_digits`: an assumption, not the effective setting.
    pub header_digits_plus_guard: u32,
}

#[derive(Debug)]
pub struct HypotheticalControls {
    pub label: &'static str,
    /// Synthetic `w = 1`, no identity, unknown budgets.
    pub unknown_budget: EndpointDecision,
    /// Synthetic identity `c = 0` with only the half print unit as radius.
    pub identity_print_radius_only: EndpointDecision,
    /// Synthetic identity `c = 0` with a conditional `10^-(digits+guard)` budget.
    pub identity_conditional_budget: EndpointDecision,
}

#[derive(Debug)]
pub struct RunReplay {
    pub run: String,
    pub key: ModeKey,
    pub diagnostics: LogDiagnostics,
    /// The logged tolerance equals `10^-floor(bits/5)` and the old rule rejects.
    pub old_rule_reproduced: bool,
    /// Decision on proof evidence only.
    pub proof_decision: EndpointDecision,
    pub first_action: NextAction,
    pub conditional_scalar_threshold_digits: u32,
    pub effective: EffectiveSettings,
    pub hypothetical: HypotheticalControls,
}

fn rat(j: &Json, path: &str) -> BigRat {
    let s = j
        .at(path)
        .as_str()
        .unwrap_or_else(|| panic!("{path} not a string"));
    BigRat::parse(s).unwrap_or_else(|e| panic!("{path}: cannot parse {s}: {e}"))
}
fn half(j: &Json, path: &str) -> BigRat {
    BigRat::half_unit_of_decimal(j.at(path).as_str().unwrap()).unwrap()
}
fn num(j: &Json, path: &str) -> u32 {
    let v = j
        .at(path)
        .as_u64()
        .unwrap_or_else(|| panic!("{path} not an integer"));
    u32::try_from(v).unwrap_or_else(|_| panic!("{path} out of range"))
}

const HYPOTHETICAL: &str = "HYPOTHETICAL control: synthetic w = 1 and identity c = 0, absent from every config; never evidence";

fn hypothetical_inventory(key: &ModeKey) -> ExpectedInventory {
    let order = u32::try_from(
        (-&key.exponent)
            .floor()
            .to_string()
            .parse::<i64>()
            .unwrap()
            .max(0),
    )
    .unwrap();
    let spec = ExpansionSpec {
        basis_id: "hypothetical-basis".into(),
        target_id: "hypothetical-target".into(),
        sample_id: "hypothetical-sample".into(),
        chart: "eta".into(),
        branch: "hypothetical".into(),
        normalization: "unit".into(),
        columns: vec![ColumnSpec {
            id: "hypothetical-dominant".into(),
            exponent: ColumnExponent::Exact(RegulatedExponent {
                constant: key.exponent.clone(),
                eps_coeff: BigRat::zero(),
            }),
            max_log: key.log,
            series_order: order,
            series_eps: (0, 0),
            constant_eps: (0, 0),
        }],
        weights: vec![WeightTerm {
            power: 0,
            log: 0,
            eps_order: 0,
            coeff: GaussRat::one(),
        }],
        target_eps: (0, 0),
    };
    ExpectedInventory::build(&spec).expect("hypothetical inventory")
}

fn hypothetical_decision(
    inv: &ExpectedInventory,
    key: &ModeKey,
    residual: &Ball,
    budget: &ErrorBudget,
    with_identity: bool,
) -> EndpointDecision {
    let mut exact = ExactColumnData {
        basis_id: "hypothetical-basis".into(),
        sample_id: "hypothetical-sample".into(),
        ..Default::default()
    };
    let col = &inv.spec().columns[0];
    for k in 0..=col.series_order {
        for l in 0..=col.max_log {
            let v = if k == 0 && l == key.log {
                GaussRat::one()
            } else {
                GaussRat::zero()
            };
            exact.coeffs.insert(
                CoeffIndex {
                    column: 0,
                    k,
                    log: l,
                    eps: 0,
                },
                v,
            );
        }
    }
    let system = JointBoundarySystem {
        rows: vec![BoundaryRow {
            a: vec![GaussRat::one()],
            h: GaussRat::zero(),
            kind: RowKind::ExactBoundaryValue,
            derivation: Derivation {
                source_ref: HYPOTHETICAL.into(),
                basis_id: "hypothetical-basis".into(),
                derivation_sha256: "0".repeat(64),
                producer: "hypothetical-control".into(),
                reviewer: "hypothetical-control-check".into(),
            },
        }],
        ..JointBoundarySystem::empty("hypothetical-basis", "hypothetical-sample", inv.unknowns())
    };
    let system_ref = with_identity.then_some(&system);
    let system_id = system_ref.map(JointBoundarySystem::id);
    let target = InventoryKey {
        mode: key.clone(),
        eps: 0,
    };
    let modes = inv
        .divergent()
        .iter()
        .map(|(k, s)| ModeEvidence {
            key: k.clone(),
            inventory_id: inv.id().into(),
            key_digest: inv.key_digest(k).unwrap(),
            summands: s.len(),
            system_id: system_id.clone(),
            value: if *k == target {
                CBall::real(residual.clone())
            } else {
                CBall::zero()
            },
            budget: budget.clone(),
            witness: None,
        })
        .collect();
    let finite = vec![FiniteEvidence {
        eps: 0,
        inventory_id: inv.id().into(),
        key_digest: inv.finite_digest(0).unwrap(),
        summands: inv.finite()[&0].len(),
        value: CBall::zero(),
        budget: budget.clone(),
    }];
    certify(&CertificationInput {
        inventory: inv,
        exact: Some(&exact),
        system: system_ref,
        modes,
        finite,
        tolerance: Tolerance::pow10_neg(14, NormKind::Modulus).unwrap(),
    })
}

pub fn replay_run(run: &Json) -> RunReplay {
    let bits = num(run, "working_bits");
    let digits = num(run, "digits");
    let guard = num(run, "guard_digits");
    let ag = num(run, "arithmetic_guard_digits");
    let key = ModeKey::new(rat(run, "mode.exponent"), num(run, "mode.log"));
    assert!(key.is_divergent(), "replayed mode must be divergent");
    let coef_text = run.at("coefficient").as_str().unwrap();
    let scale_text = run.at("largest_cancelling_term").as_str().unwrap();
    let r = rat(run, "coefficient");
    let hr = half(run, "coefficient");
    let s = rat(run, "largest_cancelling_term");
    let hs = half(run, "largest_cancelling_term");
    let tol = rat(run, "tolerance");
    assert!(
        !run.at("exact_constraints_in_config").as_bool().unwrap(),
        "replay assumes no exact constraints"
    );

    let residual = Ball::from_rat_radius(&r, &hr, bits).unwrap();
    let r_low = &r - &hr;
    let s_up = &s + &hs;
    let old_tol = BigRat::pow10(-i64::from(bits / 5)).unwrap();
    let old_rule_reproduced = tol == old_tol && r_low > old_tol && s_up <= BigRat::one();

    let diagnostics = LogDiagnostics {
        printed_residual_equals_printed_largest: coef_text == scale_text,
        cancellation_ruled_out_by_logs: false,
        nonzero_w_established_by_logs: false,
        term_count_bounded_by_logs: false,
        complex_box_established_by_logs: false,
    };

    let proof_decision = EndpointDecision::inventory_unavailable(
        "no exact basis, target weights or boundary identities in the config; logs carry scalars only",
    );
    let policy =
        RetryPolicy::new(guard, bits, digits + guard, num(run, "series_order"), 3, 16).unwrap();
    let first_action = policy.next(&proof_decision, 0);

    let mut threshold = 0;
    for d in 1..=400u32 {
        if residual
            .inflate(&Mag::pow10_neg_up(d).unwrap())
            .unwrap()
            .excludes_zero()
        {
            threshold = d;
            break;
        }
    }

    let eff = run.at("effective");
    let profiles: Vec<(u32, u32)> = eff
        .at("profiles")
        .as_arr()
        .iter()
        .map(|p| (num(p, "digits"), num(p, "series_order")))
        .collect();
    let effective = EffectiveSettings {
        dual_fit: eff.at("dual_fit").as_bool().unwrap(),
        logged_bits_match_first_profile: decimal_bits(profiles[0].0 + ag) == bits,
        second_profile_bits: decimal_bits(profiles[1].0 + ag),
        profiles,
        header_digits_plus_guard: digits + guard,
    };

    let inv = hypothetical_inventory(&key);
    let declared = ErrorBudget {
        boundary: Mag::pow10_neg_up(digits + guard).unwrap(),
        ..ErrorBudget::inside_boxes()
    };
    let hypothetical = HypotheticalControls {
        label: HYPOTHETICAL,
        unknown_budget: hypothetical_decision(
            &inv,
            &key,
            &residual,
            &ErrorBudget::unknown(),
            false,
        ),
        identity_print_radius_only: hypothetical_decision(
            &inv,
            &key,
            &residual,
            &ErrorBudget::inside_boxes(),
            true,
        ),
        identity_conditional_budget: hypothetical_decision(&inv, &key, &residual, &declared, true),
    };

    RunReplay {
        run: run.at("run").as_str().unwrap().to_string(),
        key,
        diagnostics,
        old_rule_reproduced,
        proof_decision,
        first_action,
        conditional_scalar_threshold_digits: threshold,
        effective,
        hypothetical,
    }
}

/// Replay every run of a fixture document.
pub fn replay_fixture(doc: &Json) -> Vec<RunReplay> {
    doc.at("runs").as_arr().iter().map(replay_run).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn decimal_bits_matches_pinned_formula() {
        assert_eq!(decimal_bits(66), 236);
        assert_eq!(decimal_bits(102), 355);
        assert_eq!(decimal_bits(38), 143);
    }

    #[test]
    fn s_minus_s_s_has_the_same_printed_diagnostics_as_one_term() {
        // Logs print (|sum|, max |term|). For {S} and {S, -S, S} both are (S, S).
        let s = BigRat::parse("1.136e-43").unwrap();
        let diag = |terms: &[BigRat]| {
            let sum = terms.iter().fold(BigRat::zero(), |a, t| &a + t).abs();
            let max = terms.iter().map(BigRat::abs).max().unwrap();
            (sum, max)
        };
        assert_eq!(
            diag(std::slice::from_ref(&s)),
            diag(&[s.clone(), -&s, s.clone()])
        );
    }
}
