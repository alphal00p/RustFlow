//! Evaluate integrals of a two-loop family with four external momenta in the
//! full family or after sector compaction, for before/after comparisons.
//!
//! usage: sector_compaction full|compact|describe CONFIG.json > result.json
//!
//! CONFIG = {
//!   "gram": {"p1.p2": "a/b", "p1.t": .., "p1.tb": .., "p2.t": .., "p2.tb": .., "t.tb": ..},
//!   "lines": [{"coeff": [k, l, p1, p2, t, tb], "mass": "zero" | "top"}, ...],
//!   "physical_propagators": 8,
//!   "targets": [[1, 0, 1, ...], ...],
//!   "digits": 10, "guard_digits": 24, "series_order": 48, "last": 0,
//!   "mass_mode": "automatic", "workers": 1, "arithmetic_guard_digits": 0, "max_steps": 20000
//! }
//! with p1^2 = p2^2 = 0, t^2 = tb^2 = 1 and the top mass 1. Lines are
//! (k coeff[0] + l coeff[1] + sum external coeff[2..])^2 - m^2.
use serde_json::{Value, json};
use std::collections::BTreeMap;
use std::time::Instant;
use symbolica::prelude::*;
use symbolica_amflow::*;

fn err(text: impl Into<String>) -> Error {
    Error::InvalidInput(text.into())
}

fn rational(text: &str) -> Result<Atom> {
    Atom::parse(text, "sector_compaction", Default::default())
        .map_err(|e| err(format!("{text}: {e}")))
}

fn family(config: &Value) -> Result<(IntegralFamily, Vec<Integral>)> {
    let names = ["p1", "p2", "t", "tb"];
    let mut gram = vec![vec![Atom::new(); 4]; 4];
    gram[2][2] = Atom::num(1);
    gram[3][3] = Atom::num(1);
    for i in 0..4 {
        for j in i + 1..4 {
            let key = format!("{}.{}", names[i], names[j]);
            let value = config["gram"][&key]
                .as_str()
                .ok_or_else(|| err(format!("gram {key}")))?;
            gram[i][j] = rational(value)?;
            gram[j][i] = gram[i][j].clone();
        }
    }
    let mut propagators = Vec::new();
    for line in config["lines"].as_array().ok_or_else(|| err("lines"))? {
        let c = line["coeff"]
            .as_array()
            .ok_or_else(|| err("coeff"))?
            .iter()
            .map(|v| v.as_i64().ok_or_else(|| err("coeff entry")))
            .collect::<Result<Vec<_>>>()?;
        if c.len() != 6 {
            return Err(err("coeff needs six entries"));
        }
        let mass = match line["mass"].as_str() {
            Some("zero") => Atom::new(),
            Some("top") => Atom::num(1),
            other => return Err(err(format!("mass {other:?}"))),
        };
        propagators.push(Propagator::quadratic(&c[..2], &c[2..], mass, &gram)?);
    }
    let targets = config["targets"]
        .as_array()
        .ok_or_else(|| err("targets"))?
        .iter()
        .map(|t| {
            t.as_array()
                .ok_or_else(|| err("target"))?
                .iter()
                .map(|v| {
                    v.as_i64()
                        .and_then(|v| i16::try_from(v).ok())
                        .ok_or_else(|| err("target index"))
                })
                .collect::<Result<Vec<_>>>()
                .map(Integral)
        })
        .collect::<Result<Vec<_>>>()?;
    let family = IntegralFamily {
        name: config["family_name"]
            .as_str()
            .unwrap_or("sector_compaction")
            .into(),
        loops: vec!["k".into(), "l".into()],
        external: names.iter().map(|s| s.to_string()).collect(),
        external_gram: gram,
        propagators,
        physical_propagators: config["physical_propagators"].as_u64().unwrap_or(8) as usize,
        epsilon: symbol!("sector_compaction::eps"),
        dimension: 4,
    };
    Ok((family, targets))
}

fn main() -> Result<()> {
    let mut args = std::env::args().skip(1);
    let mode = args
        .next()
        .ok_or_else(|| err("usage: sector_compaction full|compact|describe CONFIG.json"))?;
    let path = args.next().ok_or_else(|| err("missing CONFIG.json"))?;
    let config: Value =
        serde_json::from_str(&std::fs::read_to_string(&path).map_err(|e| err(e.to_string()))?)
            .map_err(|e| err(e.to_string()))?;
    let (family, targets) = family(&config)?;
    let started = Instant::now();
    let compaction = SectorCompaction::new(&family, &targets)?;
    let compaction_seconds = started.elapsed().as_secs_f64();
    let summary = json!({
        "full_propagators": family.propagators.len(),
        "full_externals": family.external.len(),
        "compact_propagators": compaction.family.propagators.len(),
        "compact_externals": compaction.family.external.len(),
        "compact_physical_propagators": compaction.family.physical_propagators,
        "slots": compaction.slots,
        "compact_targets": targets.iter().map(|t| compaction.to_compact(t).map(|c| c.0)).collect::<Result<Vec<_>>>()?,
        "shift": compaction.shift.iter().map(|r| r.iter().map(|a| a.to_string()).collect::<Vec<_>>()).collect::<Vec<_>>(),
        "external_basis": compaction.external_basis.iter().map(|r| r.iter().map(|a| a.to_string()).collect::<Vec<_>>()).collect::<Vec<_>>(),
        "compact_gram": compaction.family.external_gram.iter().map(|r| r.iter().map(|a| a.to_string()).collect::<Vec<_>>()).collect::<Vec<_>>(),
        "seconds": compaction_seconds,
    });
    if mode == "describe" {
        println!(
            "{}",
            serde_json::to_string_pretty(&json!({"compaction": summary})).unwrap()
        );
        return Ok(());
    }
    let u = |k: &str, d: u64| config[k].as_u64().unwrap_or(d);
    let options = FlowOptions {
        digits: u("digits", 10) as u32,
        guard_digits: u("guard_digits", 24) as u32,
        series_order: u("series_order", 48) as usize,
        workers: u("workers", 1) as usize,
        sampled_reduction: false,
        max_steps: u("max_steps", 20000) as usize,
        arithmetic_guard_digits: u("arithmetic_guard_digits", 0) as u32,
        step_size_strategy: StepSizeStrategy::Bracketed,
        mass_mode: MassMode::from_selection(config["mass_mode"].as_str(), None)?,
        ..Default::default()
    };
    let last = config["last"].as_i64().unwrap_or(0) as i32;
    let backend = RustRedBackend::default();
    let context = RunContext::default();
    let point = KinematicPoint(BTreeMap::new());
    let started = Instant::now();
    let results = match mode.as_str() {
        "full" => solve_integrals(
            &family, &targets, &point, last, &options, &backend, &context,
        )?,
        "compact" => solve_integrals_compacted(
            &family, &targets, &point, last, &options, &backend, &context,
        )?,
        other => return Err(err(format!("unknown mode {other}"))),
    };
    let out = targets
        .iter()
        .zip(&results)
        .map(|(t, r)| {
            json!({
                "target": t.0,
                "coefficients": r.coefficients.iter().map(|(n, c)| (n.to_string(), json!([c.re.to_string(), c.im.to_string()]))).collect::<BTreeMap<_, _>>(),
                "verified_digits": r.verified_digits,
                "working_bits": r.working_bits,
                "samples": r.samples,
            })
        })
        .collect::<Vec<_>>();
    println!(
        "{}",
        serde_json::to_string_pretty(&json!({
            "mode": mode,
            "digits": options.digits,
            "last": last,
            "workers": options.workers,
            "seconds": started.elapsed().as_secs_f64(),
            "compaction": summary,
            "results": out,
        }))
        .unwrap()
    );
    Ok(())
}
