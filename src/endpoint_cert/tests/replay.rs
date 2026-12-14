//! Test 8 (v2): real-sector replay fixtures (M8266/M4034, M34b6 01101111, M7aef m205).
//!
//! Each fixture records the SHA-256 of its sources (log, status, config,
//! source milestone, driver sources and the v1 fixture) and is replayed.
//! Proof evidence and hypothetical controls are asserted separately.

use crate::endpoint_cert::decision::{IndeterminateReason, WithholdCause};
use crate::endpoint_cert::json::Json;
use crate::endpoint_cert::replay::{RunReplay, replay_fixture};
use crate::endpoint_cert::{EndpointDecision, FailClosedReason, NextAction};

/// The replay fixtures are embedded; their provenance paths (campaign
/// directories) are not part of this repository. The source hashes are kept.
fn load(name: &str) -> Json {
    let text = match name {
        "M8266_M4034_s01010111.json" => include_str!("../fixtures/M8266_M4034_s01010111.json"),
        "M34b6_01101111.json" => include_str!("../fixtures/M34b6_01101111.json"),
        "M7aef_m205.json" => include_str!("../fixtures/M7aef_m205.json"),
        other => panic!("unknown fixture {other}"),
    };
    Json::parse(text).unwrap()
}

fn is_sha256(s: &str) -> bool {
    s.len() == 64
        && s.bytes()
            .all(|b| b.is_ascii_hexdigit() && !b.is_ascii_uppercase())
}

/// Every source hash is recorded and the logged error line carries the
/// replayed numbers. (The source bytes themselves are checked by the
/// reference checker against the campaign files; they are not shipped here.)
fn check_provenance(doc: &Json) {
    assert!(is_sha256(
        doc.at("source_milestone").at("sha256").as_str().unwrap()
    ));
    for k in ["fit_rs", "main_rs"] {
        assert!(
            is_sha256(
                doc.at("driver_sources")
                    .at(k)
                    .at("sha256")
                    .as_str()
                    .unwrap()
            ),
            "{k}"
        );
    }
    assert_eq!(
        doc.at("driver_sources.fit_rs.sha256").as_str().unwrap(),
        "c06ceaccff73e557df934f88e13c17372b6111648a62e13d84f676f1e2aa821f"
    );
    assert!(is_sha256(
        doc.at("v1_fixture").at("sha256").as_str().unwrap()
    ));
    for run in doc.at("runs").as_arr() {
        let src = run.at("source");
        for hash in ["log_sha256", "status_sha256", "config_sha256"] {
            assert!(is_sha256(src.at(hash).as_str().unwrap()), "{hash}");
        }
        assert!(src.at("log_error_line").as_u64().unwrap() > 0);
        let text = run.at("error_text").as_str().unwrap();
        for k in ["coefficient", "largest_cancelling_term", "tolerance"] {
            assert!(
                text.contains(run.at(k).as_str().unwrap()),
                "{k} not in error text"
            );
        }
        assert!(text.contains(&format!(
            "{} bits",
            run.at("working_bits").as_u64().unwrap()
        )));
    }
}

fn action_label(a: &NextAction) -> &'static str {
    match a {
        NextAction::Release => "Release",
        NextAction::RejectDivergent => "RejectDivergent",
        NextAction::FailClosed => "FailClosed",
        NextAction::Retry(_) => "Retry",
        NextAction::Withhold { .. } => "Withhold",
    }
}

fn check_against_expected(doc: &Json, replays: &[RunReplay]) {
    for (run, r) in doc.at("runs").as_arr().iter().zip(replays) {
        let ctx = &r.run;
        let e = run.at("expected");
        let pe = e.at("proof_evidence");
        let b = |k: &str| pe.at(k).as_bool().unwrap();
        let s = |k: &str| pe.at(k).as_str().unwrap().to_string();
        // ---- proof evidence
        assert_eq!(r.proof_decision.label(), s("decision"), "{ctx}");
        assert!(matches!(
            r.proof_decision,
            EndpointDecision::Indeterminate {
                reason: IndeterminateReason::InventoryUnavailable { .. },
                ..
            }
        ));
        assert_eq!(action_label(&r.first_action), s("first_action"), "{ctx}");
        assert_eq!(
            r.first_action,
            NextAction::Withhold {
                attempts: 0,
                cause: WithholdCause::NotRetryable
            }
        );
        assert_eq!(r.old_rule_reproduced, b("old_rule_reproduced"), "{ctx}");
        assert_eq!(
            r.diagnostics.printed_residual_equals_printed_largest,
            b("printed_residual_equals_printed_largest"),
            "{ctx}"
        );
        assert_eq!(
            r.diagnostics.cancellation_ruled_out_by_logs,
            b("cancellation_ruled_out_by_logs")
        );
        assert_eq!(
            r.diagnostics.nonzero_w_established_by_logs,
            b("nonzero_w_established_by_logs")
        );
        assert!(
            !r.diagnostics.term_count_bounded_by_logs
                && !r.diagnostics.complex_box_established_by_logs
        );
        assert!(
            !r.proof_decision.is_certified_zero(),
            "nothing from a replay may be released"
        );
        // ---- conditional scalar thresholds (never achieved precision)
        assert_eq!(
            u64::from(r.conditional_scalar_threshold_digits),
            e.at("conditional_scalar_threshold_digits")
                .as_u64()
                .unwrap(),
            "{ctx}"
        );
        // ---- effective settings
        let eff = run.at("effective");
        assert!(r.effective.dual_fit, "{ctx}");
        assert_eq!(r.effective.profiles, vec![(54, 64), (65, 76)], "{ctx}");
        assert!(
            r.effective.logged_bits_match_first_profile,
            "{ctx}: logged bits from profile 1"
        );
        assert_eq!(
            u64::from(r.effective.second_profile_bits),
            eff.at("profile_bits").as_arr()[1].as_u64().unwrap()
        );
        assert_eq!(
            r.effective.header_digits_plus_guard, 38,
            "header assumption, not effective"
        );
        // ---- hypothetical controls (never evidence)
        let h = e.at("hypothetical_controls");
        assert!(r.hypothetical.label.starts_with("HYPOTHETICAL"));
        assert!(h.at("label").as_str().unwrap().starts_with("HYPOTHETICAL"));
        assert_eq!(
            r.hypothetical.unknown_budget.label(),
            h.at("unknown_budget").as_str().unwrap(),
            "{ctx}"
        );
        assert_eq!(
            r.hypothetical.identity_print_radius_only.label(),
            h.at("identity_print_radius_only").as_str().unwrap(),
            "{ctx}"
        );
        assert!(matches!(
            r.hypothetical.identity_print_radius_only,
            EndpointDecision::ConflictFailClosed {
                reason: FailClosedReason::WitnessEnclosureConflict,
                ..
            }
        ));
        assert_eq!(
            r.hypothetical.identity_conditional_budget.label(),
            h.at("identity_conditional_budget").as_str().unwrap(),
            "{ctx}"
        );
        eprintln!(
            "{ctx}: {} proof={} first={:?}; conditional threshold 1e-{}; bits {} = profile 1 (second profile {} bits); \
             hypothetical: {} / {} / {}",
            r.key,
            r.proof_decision.label(),
            r.first_action,
            r.conditional_scalar_threshold_digits,
            run.at("working_bits").as_u64().unwrap(),
            r.effective.second_profile_bits,
            r.hypothetical.unknown_budget.label(),
            r.hypothetical.identity_print_radius_only.label(),
            r.hypothetical.identity_conditional_budget.label(),
        );
    }
}

fn replay(name: &str, runs: usize) {
    let doc = load(name);
    assert_eq!(
        doc.at("schema").as_str().unwrap(),
        "endpoint-witness-replay/v2"
    );
    check_provenance(&doc);
    let replays = replay_fixture(&doc);
    assert_eq!(replays.len(), runs);
    check_against_expected(&doc, &replays);
}

#[test]
fn t8a_replay_m8266_m4034_s01010111() {
    replay("M8266_M4034_s01010111.json", 5);
}

#[test]
fn t8b_replay_m34b6_01101111() {
    replay("M34b6_01101111.json", 2);
}

#[test]
fn t8c_replay_m7aef_m205() {
    replay("M7aef_m205.json", 1);
}

#[test]
fn t8d_review_threshold_table_is_reproduced() {
    let mut all = Vec::new();
    for name in [
        "M8266_M4034_s01010111.json",
        "M34b6_01101111.json",
        "M7aef_m205.json",
    ] {
        all.extend(
            replay_fixture(&load(name))
                .iter()
                .map(|r| r.conditional_scalar_threshold_digits),
        );
    }
    assert_eq!(all, vec![44, 43, 43, 44, 44, 40, 41, 42]);
}
