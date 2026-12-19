use serde_json::{Value, json};
use std::{
    fs,
    path::{Path, PathBuf},
    process::Command,
};
use symbolica::prelude::*;
use symbolica_amflow::{ComplexFloat, Precision};

struct Temporary(PathBuf);
impl Temporary {
    fn new() -> Self {
        // The tests of this binary run on several threads of one process:
        // the process id and the clock alone gave two of them the same
        // directory, and with it the same `input.json`.
        static NEXT: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        let serial = NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let id = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let result = Self(
            std::env::temp_dir().join(format!("rustflow-cli-{}-{id}-{serial}", std::process::id())),
        );
        fs::create_dir_all(&result.0).unwrap();
        result
    }
    fn execute(&self, command: &str, card: &Value) -> std::process::Output {
        self.execute_in(command, card, |_| {})
    }
    /// [`Self::execute`] with the process set up by `environment`.
    fn execute_in(
        &self,
        command: &str,
        card: &Value,
        environment: impl FnOnce(&mut Command),
    ) -> std::process::Output {
        let path = self.0.join("input.json");
        fs::write(&path, serde_json::to_vec(card).unwrap()).unwrap();
        let mut process = Command::new(env!("CARGO_BIN_EXE_rustflow"));
        process.arg(command).arg(path);
        environment(&mut process);
        process.output().unwrap()
    }
    fn run(&self, command: &str, card: &Value) -> Value {
        let result = self.execute(command, card);
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        serde_json::from_slice(&result.stdout).unwrap()
    }
    fn reject(&self, card: &Value, message: &str) {
        let result = self.execute("transport", card);
        assert!(!result.status.success());
        assert!(
            String::from_utf8_lossy(&result.stderr).contains(message),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
    }
}
impl Drop for Temporary {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
fn number(value: &Value, p: Precision) -> ComplexFloat {
    p.parse(
        value["real"].as_str().unwrap(),
        value["imaginary"].as_str().unwrap(),
    )
    .unwrap()
}

#[test]
fn native_dot_graph_cli_matches_the_massless_bubble() {
    let tmp = Temporary::new();
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut card: Value =
        serde_json::from_str(include_str!("../examples/cli/massless-bubble.json")).unwrap();
    card["model"] = root
        .join("fixtures/hepkit/massless_phi3.json")
        .display()
        .to_string()
        .into();
    card["diagram"] = root
        .join("fixtures/hepkit/massless_bubble.dot")
        .display()
        .to_string()
        .into();
    let result = tmp.run("graph", &card);
    assert_eq!(result["verified_digits"], 20);
    let p = Precision::decimal(80).unwrap();
    let gamma = ComplexFloat::new(p.real(0).euler(), p.real(0));
    let finite = p.sub(&p.sub(&p.i(2), &gamma), &p.log(&p.i(2)));
    assert!(p.close(&number(&result["coefficients"]["-2"], p), &p.zero(), 20));
    assert!(p.close(&number(&result["coefficients"]["-1"], p), &p.i(1), 20));
    assert!(p.close(&number(&result["coefficients"]["0"], p), &finite, 20));
}

/// The graph card of `examples/cli/massless-bubble.json` with its fixture
/// paths resolved.
fn massless_bubble() -> Value {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut card: Value =
        serde_json::from_str(include_str!("../examples/cli/massless-bubble.json")).unwrap();
    card["model"] = root
        .join("fixtures/hepkit/massless_phi3.json")
        .display()
        .to_string()
        .into();
    card["diagram"] = root
        .join("fixtures/hepkit/massless_bubble.dot")
        .display()
        .to_string()
        .into();
    card
}

/// A card's `options.memory_budget` sets the budget of a sampled fit's heavy
/// phases and wins over `RUSTFLOW_MEMORY_BUDGET`, which still has to be a
/// size. The record names the budget and where it came from; no value
/// depends on it.
#[test]
fn a_card_sets_the_memory_budget_and_wins_over_the_variable() {
    const VARIABLE: &str = "RUSTFLOW_MEMORY_BUDGET";
    let tmp = Temporary::new();
    let mut card = massless_bubble();
    let execute = |card: &Value, variable: Option<&str>| {
        tmp.execute_in("graph", card, |process| {
            match variable {
                Some(value) => process.env(VARIABLE, value),
                None => process.env_remove(VARIABLE),
            };
        })
    };
    let run = |card: &Value, variable: Option<&str>| -> Value {
        let output = execute(card, variable);
        assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
        serde_json::from_slice(&output.stdout).unwrap()
    };
    let reference = run(&card, None);
    let default_budget = &reference["epsilon_fit"]["memory_budget"];
    assert_eq!(default_budget["source"], "default");
    let default_bytes = default_budget["bytes"].as_u64().expect("default budget bytes");
    assert!(
        (2u64 << 30..=20u64 << 30).contains(&default_bytes),
        "default memory budget {default_bytes} outside [2 GiB, 20 GiB]"
    );
    for (option, variable, bytes, source) in [
        (None, Some("off"), 0u64, "environment"),
        (None, Some("256M"), 256 << 20, "environment"),
        (Some(json!("64M")), None, 64 << 20, "request"),
        (Some(json!(1_048_576)), None, 1 << 20, "request"),
        (Some(json!(0)), Some("2G"), 0, "request"),
        (Some(json!("off")), Some("1K"), 0, "request"),
    ] {
        let options = card["options"].as_object_mut().unwrap();
        match &option {
            Some(value) => options.insert("memory_budget".into(), value.clone()),
            None => options.remove("memory_budget"),
        };
        let result = run(&card, variable);
        assert_eq!(
            result["epsilon_fit"]["memory_budget"],
            json!({"bytes": bytes, "source": source}),
            "{option:?} {variable:?}"
        );
        assert_eq!(result["coefficients"], reference["coefficients"]);
    }
    // A budget that is not a size is refused, in the card and in the
    // variable alike, also when the card sets one.
    for (option, variable, message) in [
        (json!("lots"), None, "options.memory_budget must be"),
        (json!("1.5G"), None, "options.memory_budget must be"),
        (json!(-1), None, "options.memory_budget must be"),
        (json!(true), None, "options.memory_budget must be"),
        (json!("64M"), Some("lots"), VARIABLE),
    ] {
        card["options"]["memory_budget"] = option.clone();
        let output = execute(&card, variable);
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(!output.status.success(), "{option} {variable:?}");
        assert!(stderr.contains(message), "{option} {variable:?}: {stderr}");
    }
}

/// `fit-plan` prints the first grid batch a graph fit evaluates, the batch
/// its record lists first, so that a driver can give the fit as many sample
/// workers as it evaluates samples at once.
#[test]
fn fit_plan_prints_the_first_batch_a_graph_fit_evaluates() {
    let tmp = Temporary::new();
    let card = massless_bubble();
    let plan_card = |loops: u32, options: &Value| {
        json!({"schema_version": 1, "loops": loops, "options": options})
    };
    for design in ["narrow:2", "narrow:1", "wide"] {
        let mut card = card.clone();
        card["options"]["epsilon_fit"] = json!(design);
        let record = tmp.run("graph", &card)["epsilon_fit"].clone();
        let plan = tmp.run("fit-plan", &plan_card(1, &card["options"]));
        let mut first = record["attempts"][0].clone();
        first.as_object_mut().unwrap().remove("outcome");
        assert_eq!(plan["operation"], "fit-plan");
        assert_eq!(plan["epsilon_fit"], design);
        assert_eq!(plan["pole_bound"], record["pole_bound"]);
        assert_eq!(plan["first_batch"], first, "{design}");
        let nodes = first["nodes"].as_array().unwrap();
        assert_eq!(plan["samples"], nodes.iter().map(|n| n.as_u64().unwrap()).sum::<u64>());
    }
    // The batches of four and five loops at 20 digits: a five-loop fit, or
    // a four-loop one whose weights carry an epsilon^-2 pole, evaluates 20
    // samples at once, not 16.
    for (loops, depth, design, samples, nodes) in [
        (4, 0, "narrow:2", 16, json!([8, 8])),
        (5, 0, "narrow:2", 20, json!([10, 10])),
        (4, 2, "narrow:2", 20, json!([10, 10])),
        (5, 0, "narrow:4", 24, json!([12, 12])),
        (5, 0, "wide", 20, json!([20])),
    ] {
        let mut request = plan_card(loops, &json!({"digits": 20, "epsilon_fit": design}));
        request["weight_pole_depth"] = json!(depth);
        let plan = tmp.run("fit-plan", &request);
        assert_eq!(plan["pole_bound"], -2 * loops as i64 - depth, "{request}");
        assert_eq!(plan["samples"], samples, "{request}");
        assert_eq!(plan["first_batch"]["nodes"], nodes, "{request}");
    }
    for (request, message) in [
        (json!({"schema_version": 1, "loops": 5, "orders": 3}), "unknown field"),
        (json!({"schema_version": 2, "loops": 5}), "unsupported steering schema"),
        (json!({"schema_version": 1, "loops": 2_000_000_000u32}), "out of range"),
        (json!({"schema_version": 1, "loops": 1, "last_epsilon_power": -3}), "precedes"),
    ] {
        let output = tmp.execute("fit-plan", &request);
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(!output.status.success(), "{request}");
        assert!(stderr.contains(message), "{request}: {stderr}");
    }
}

#[test]
fn graph_results_record_the_requested_epsilon_fit_and_what_it_did() {
    let tmp = Temporary::new();
    let mut card = massless_bubble();
    // The default design names itself, the one-loop bound epsilon^-2 and
    // its single accepted pair.
    let result = tmp.run("graph", &card);
    let record = &result["epsilon_fit"];
    assert_eq!(record["requested"], "narrow:2");
    assert_eq!(record["pole_bound"], -2);
    assert_eq!(record["requested_window"], json!([-2, 0]));
    assert_eq!(record["accepted_by"], "narrow");
    let attempts = record["attempts"].as_array().unwrap();
    assert_eq!(attempts.len(), 1, "{record}");
    assert_eq!(attempts[0]["design"], "narrow");
    assert_eq!(attempts[0]["window"], json!([-2, 0]));
    assert_eq!(attempts[0]["outcome"], "accepted");
    assert_eq!(attempts[0]["nodes"], json!([8, 8]));
    assert_eq!(result["fit_window"], json!([-2, 0]));
    // The bubble's simple pole lies inside narrow:1, whose window is the
    // request's; the wide design records its two attempts.
    for (design, window, accepted, count) in [
        ("narrow:1", json!([-1, 0]), "narrow", 1),
        ("wide", Value::Null, "wide", 2),
    ] {
        card["options"]["epsilon_fit"] = design.into();
        let result = tmp.run("graph", &card);
        let record = &result["epsilon_fit"];
        assert_eq!(record["requested"], design);
        assert_eq!(record["requested_window"], window);
        assert_eq!(record["accepted_by"], accepted);
        assert_eq!(
            record["attempts"].as_array().unwrap().len(),
            count,
            "{record}"
        );
        assert_eq!(result["fit_window"], window);
        let p = Precision::decimal(80).unwrap();
        assert!(p.close(&number(&result["coefficients"]["-1"], p), &p.i(1), 20));
    }
    // A depth outside 1..=64 is refused before any work.
    for design in ["narrow:0", "narrow:65", "narrow:-1", "deep"] {
        card["options"]["epsilon_fit"] = design.into();
        let output = tmp.execute("graph", &card);
        assert!(!output.status.success(), "{design}");
        assert!(
            String::from_utf8_lossy(&output.stderr).contains("epsilon_fit must be"),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
    }
}

#[test]
fn cli_reuses_a_growing_binary_bank_across_processes() {
    let tmp = Temporary::new();
    let mut card: Value =
        serde_json::from_str(include_str!("../examples/cli/physical-transport.json")).unwrap();
    card["cache_directory"] = "bank".into();
    let result = tmp.run("transport", &card);
    assert!(result.get("continuation").is_none());
    assert!(result.get("identity").is_none());
    assert_eq!(result["loaded_boundaries"], 0);
    assert!(result["retained_boundaries"].as_u64().unwrap() > 3);
    let points = result["results"].as_array().unwrap();
    assert!(points[0]["steps"].as_u64().unwrap() > 0);
    assert!(points[1]["steps"].as_u64().unwrap() > 0);
    assert_eq!(points[2]["steps"], 0);
    let coordinate = Atom::var(symbol!("feynkit_graph::s")).to_canonical_string();
    assert_eq!(points[1]["starting_point"][&coordinate], "4");
    let p = Precision::decimal(80).unwrap();
    for (point, s) in points.iter().zip([4, 5, 5]) {
        assert!(point["verified_digits"].as_u64().unwrap() >= 20);
        let log = p.log(&p.i(s));
        assert!(p.close(&number(&point["coefficients"][0][0], p), &p.i(1), 20));
        assert!(p.close(&number(&point["coefficients"][1][0], p), &log, 20));
        assert!(p.close(
            &number(&point["coefficients"][2][0], p),
            &p.scale(&p.mul(&log, &log), 1, 2),
            20
        ));
    }
    assert!(tmp.0.join("bank/physical-boundaries.bin").is_file());
    card.as_object_mut().unwrap().remove("seeds");
    let restarted = tmp.run("transport", &card);
    assert_eq!(
        restarted["loaded_boundaries"],
        result["retained_boundaries"]
    );
    for point in restarted["results"].as_array().unwrap() {
        assert_eq!(point["steps"], 0);
    }
}

fn prescribed_card() -> Value {
    let mut value: Value =
        serde_json::from_str(include_str!("../examples/cli/prescribed-transport.json")).unwrap();
    value["cache_directory"] = "bank".into();
    value
}
fn prescribed_coordinate() -> String {
    Atom::var(symbol!("rustflow_prescribed_cli::s")).to_canonical_string()
}
fn prescribed_root() -> String {
    Atom::var(symbol!("rustflow_prescribed_cli::r")).to_canonical_string()
}

#[test]
fn prescribed_root_cli_crosses_threshold_reuses_and_restarts_without_seeds() {
    let tmp = Temporary::new();
    let mut card = prescribed_card();
    let result = tmp.run("transport", &card);
    assert_eq!(result["continuation"]["kind"], "prescribed_affine");
    assert_eq!(
        result["continuation"]["prescriptions"][0]["polynomial"],
        prescribed_coordinate()
    );
    assert_eq!(result["continuation"]["prescriptions"][0]["side"], "-i0");
    assert_eq!(
        result["continuation"]["homotopy_admission"],
        "all_planner_routes_in_declared_domain"
    );
    let points = result["results"].as_array().unwrap();
    let p = Precision::decimal(80).unwrap();
    let expected = [
        [p.i(1), p.complex(-2, -2), p.complex(0, 4)],
        [p.i(1), p.complex(-2, -4), p.complex(-6, 8)],
        [p.i(1), p.complex(-2, -4), p.complex(-6, 8)],
    ];
    for (point, coefficients) in points.iter().zip(expected) {
        assert!(point["verified_digits"].as_u64().unwrap() >= 20);
        assert_eq!(point["root_germ"][prescribed_root()], "opposite");
        for (actual, wanted) in point["coefficients"]
            .as_array()
            .unwrap()
            .iter()
            .zip(coefficients)
        {
            assert!(p.close(&number(&actual[0], p), &wanted, 20));
        }
    }
    assert!(points[0]["steps"].as_u64().unwrap() > 0);
    assert!(points[1]["steps"].as_u64().unwrap() > 0);
    assert_eq!(points[1]["starting_point"][prescribed_coordinate()], "-1");
    assert_eq!(
        points[1]["starting_root_germ"][prescribed_root()],
        "opposite"
    );
    assert_eq!(points[2]["steps"], 0);
    assert!(result["retained_boundaries"].as_u64().unwrap() > 3);
    card.as_object_mut().unwrap().remove("seeds");
    let restart = tmp.run("transport", &card);
    assert_eq!(restart["identity"], result["identity"]);
    assert_eq!(restart["loaded_boundaries"], result["retained_boundaries"]);
    for point in restart["results"].as_array().unwrap() {
        assert_eq!(point["steps"], 0);
    }
}

fn rational_prescribed_card() -> Value {
    let mut card = prescribed_card();
    card.as_object_mut().unwrap().remove("roots");
    card["derivatives"] = json!({"s":[["eps/s"]]});
    card["seeds"][0]
        .as_object_mut()
        .unwrap()
        .remove("root_germ");
    card["destinations"] = json!([{"s":"-1"}]);
    card["branch_domain"] =
        "Log(s) on the explicitly prescribed route without extra winding".into();
    card
}

#[test]
fn prescribed_rational_and_rootless_canonical_cli_keep_native_representations() {
    let p = Precision::decimal(80).unwrap();
    let pi = p.real(0).pi();
    let logarithm = ComplexFloat::new(p.real(0), -pi);
    let mut identities = Vec::new();
    for canonical in [false, true] {
        let tmp = Temporary::new();
        let mut card = rational_prescribed_card();
        if canonical {
            card.as_object_mut().unwrap().remove("derivatives");
            card["canonical"] = json!({"variables":["s"],"letters":["s"],"matrices":[[["1"]]]});
        }
        let result = tmp.run("transport", &card);
        let point = &result["results"][0];
        for (row, expected) in point["coefficients"].as_array().unwrap().iter().zip([
            p.i(1),
            logarithm.clone(),
            p.scale(&p.mul(&logarithm, &logarithm), 1, 2),
        ]) {
            assert!(p.close(&number(&row[0], p), &expected, 20));
        }
        assert!(point.get("root_germ").is_none());
        if canonical {
            assert_eq!(result["representation"], "canonical");
        }
        identities.push(result["identity"].as_str().unwrap().to_string());
        card.as_object_mut().unwrap().remove("seeds");
        let restart = tmp.run("transport", &card);
        assert_eq!(restart["results"][0]["steps"], 0);
    }
    assert_ne!(identities[0], identities[1]);
}

#[test]
fn prescribed_rootful_canonical_cli_tracks_the_declared_sheet() {
    let tmp = Temporary::new();
    let mut card = prescribed_card();
    card.as_object_mut().unwrap().remove("derivatives");
    card["canonical"] = json!({"variables":["s"],"letters":["r"],"matrices":[[["1"]]]});
    card["destinations"] = json!([{"coordinates":{"s":"-1"},"root_germ":{"r":"opposite"}}]);
    let result = tmp.run("transport", &card);
    assert_eq!(result["representation"], "canonical");
    let point = &result["results"][0];
    assert_eq!(point["root_germ"][prescribed_root()], "opposite");
    let p = Precision::decimal(80).unwrap();
    let logarithm = p.scale(&ComplexFloat::new(p.real(0), -p.real(0).pi()), 1, 2);
    assert!(p.close(&number(&point["coefficients"][1][0], p), &logarithm, 20));
    assert!(p.close(
        &number(&point["coefficients"][2][0], p),
        &p.scale(&p.mul(&logarithm, &logarithm), 1, 2),
        20
    ));
}

#[test]
fn prescribed_cli_rejects_missing_admission_invalid_sides_and_nonphysical_polynomials() {
    for (field, message) in [
        ("homotopy_admission", "homotopy_admission"),
        ("unprescribed_side", "unprescribed_side"),
    ] {
        let tmp = Temporary::new();
        let mut card = prescribed_card();
        card["continuation"].as_object_mut().unwrap().remove(field);
        tmp.reject(&card, message);
        assert!(!tmp.0.join("bank/physical-boundaries.bin").exists());
    }
    for (value, message) in [
        (json!("guessed"), "unknown variant"),
        (json!(true), "invalid type"),
    ] {
        let tmp = Temporary::new();
        let mut card = prescribed_card();
        card["continuation"]["homotopy_admission"] = value;
        tmp.reject(&card, message);
    }
    for side in ["upper", "principal", ""] {
        let tmp = Temporary::new();
        let mut card = prescribed_card();
        card["continuation"]["prescriptions"][0]["side"] = side.into();
        tmp.reject(&card, "unknown variant");
    }
    for polynomial in ["eps", "r", "foreign", "sqrt(s)", "1/s"] {
        let tmp = Temporary::new();
        let mut card = prescribed_card();
        card["continuation"]["prescriptions"][0]["polynomial"] = polynomial.into();
        let output = tmp.execute("transport", &card);
        assert!(!output.status.success(), "accepted {polynomial}");
        assert!(!tmp.0.join("bank/physical-boundaries.bin").exists());
    }
    let tmp = Temporary::new();
    let mut card = prescribed_card();
    card["continuation"]["unknown_option"] = true.into();
    tmp.reject(&card, "unknown field");
}

#[test]
fn prescribed_cli_wrong_germ_does_not_mutate_a_completed_bank() {
    let tmp = Temporary::new();
    let mut card = prescribed_card();
    card["destinations"].as_array_mut().unwrap().truncate(1);
    let good = tmp.run("transport", &card);
    let bank = tmp.0.join("bank/physical-boundaries.bin");
    let before = fs::read(&bank).unwrap();
    card.as_object_mut().unwrap().remove("seeds");
    card["destinations"][0]["root_germ"]["r"] = "principal".into();
    tmp.reject(&card, "germ");
    assert_eq!(fs::read(&bank).unwrap(), before);
    card["destinations"][0]["root_germ"]["r"] = "opposite".into();
    let repeat = tmp.run("transport", &card);
    assert_eq!(repeat["retained_boundaries"], good["retained_boundaries"]);
    assert_eq!(repeat["results"][0]["steps"], 0);
}

#[test]
fn prescribed_cli_side_policy_changes_identity_and_cannot_reuse_another_sheet() {
    let tmp = Temporary::new();
    let mut card = rational_prescribed_card();
    let lower = tmp.run("transport", &card);
    let saved_seeds = card.as_object_mut().unwrap().remove("seeds").unwrap();
    let bank = tmp.0.join("bank/physical-boundaries.bin");
    let before = fs::read(&bank).unwrap();
    card["continuation"]["prescriptions"][0]["side"] = "+i0".into();
    card["continuation"]["unprescribed_side"] = "+i0".into();
    tmp.reject(&card, "compatible");
    assert_eq!(fs::read(&bank).unwrap(), before);
    card["seeds"] = saved_seeds;
    let upper = tmp.run("transport", &card);
    assert_ne!(upper["identity"], lower["identity"]);
    assert!(upper["results"][0]["steps"].as_u64().unwrap() > 0);
    let p = Precision::decimal(80).unwrap();
    let upper_log = number(&upper["results"][0]["coefficients"][1][0], p);
    let lower_log = number(&lower["results"][0]["coefficients"][1][0], p);
    assert!(p.close(&upper_log, &p.scale(&lower_log, -1, 1), 20));
    assert!(
        upper["retained_boundaries"].as_u64().unwrap()
            > lower["retained_boundaries"].as_u64().unwrap()
    );
}
