//! rustflow_bank_v2: universal RustFlow (AMF) + RustRed (reduction) + Symbolica/MPFR master and graph banks.
//!
//! usage: rustflow_bank_v2 CONFIG.json [--out RESULT.json] [--max-steps N] [--digits D] [--guard-digits G]
//!                         [--order LAST] [--series-order S] [--workers W] [--sampled-reduction true|false]
//!                         [--sample-cache DIR] [--no-system-cache] [--trace]
//!
//! CONFIG is the md553_le6 schema (one chart):
//!   {"gram": {"p1.p2": q, "p1.t": q, "p1.tb": q, "p2.t": q, "p2.tb": q, "t.tb": q},
//!    "lines": [{"coeff": [k, l, p1, p2, t, tb], "mass": "zero"|"top"}, ...], "physical_propagators": 8,
//!    "family_name": "FamHeavy",
//!    "targets": [[a_1..a_n], ...]                         // plain integrals (master banks), or
//!    "rows": [{"name": "D184", "table": "family_*.json"}], // exporter tables sum_a C_a(eps) I_a (q*I coefficients)
//!    "scale": {"D184": "-1"}, "last": 3, "digits": 40, "guard_digits": 40, "workers": 8, "series_order": 80,
//!    "max_steps": 20000, "sampled_reduction": false, "sample_cache_directory": "dir"}
//! Command-line options override the config.  Relative config paths resolve against the config's directory,
//! command-line paths against the working directory.
//!
//! Differences from md553_le6 (RustFlow 8e5cb6c, unchanged library):
//! * FlowOptions.max_steps is exposed; the default here is 20000 (RustFlow's library default 1000 exhausts the
//!   Taylor continuation budget on sectors with a massless s-channel line near the eta contour).
//! * Plain targets are evaluated through solve_integral_projections with one identity row per target (the same
//!   Preparation, fit and Laurent bound as solve_integrals: projection valuation 0, unit normalisation), because
//!   only the projection path checkpoints completed finite-epsilon samples.  This makes --sample-cache work for
//!   sampled_reduction = false as well as true.
//! * --sample-cache DIR sets sample_cache_directory = DIR/samples (completed epsilon samples, keyed by family,
//!   targets, backend, options, epsilon and precision; restart data only, never validation) and, unless
//!   --no-system-cache, cache_directory = DIR/systems (the exact RustRed-reduced eta differential system with
//!   symbolic epsilon), so an interrupted sector resumes without repeating the reduction or completed samples.
//! * The result is written atomically (temporary file + rename) when --out is given.
use serde_json::{Value, json};
use std::{collections::BTreeMap, path::PathBuf, sync::Arc, time::Instant};
use symbolica::prelude::*;
use symbolica_amflow::*;

fn err(text: impl Into<String>) -> Error {
    Error::InvalidInput(text.into())
}

fn exact(text: &str) -> Result<Atom> {
    Atom::parse(text.trim(), "rfbank2", Default::default()).map_err(|e| err(format!("{text}: {e}")))
}

/// "q*I" -> q ; "0" -> 0.  Any real part is rejected.
fn imaginary_part(text: &str) -> Result<Atom> {
    let t = text.trim();
    if t == "0" {
        return Ok(Atom::num(0));
    }
    let q = t
        .strip_suffix("*I")
        .ok_or_else(|| err(format!("coefficient is not purely imaginary: {t}")))?;
    let digits = q.strip_prefix('-').unwrap_or(q);
    let mut parts = digits.splitn(2, '/');
    let bare = |s: Option<&str>| s.is_some_and(|s| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit()));
    let (n, d) = (parts.next(), parts.next());
    if !bare(n) || (d.is_some() && !bare(d)) {
        return Err(err(format!("coefficient is not a bare imaginary rational: {t}")));
    }
    exact(q)
}

#[derive(Default)]
struct Cli {
    config: String,
    out: Option<String>,
    max_steps: Option<usize>,
    digits: Option<u32>,
    guard_digits: Option<u32>,
    last: Option<i32>,
    series_order: Option<usize>,
    workers: Option<usize>,
    sampled: Option<bool>,
    cache: Option<PathBuf>,
    no_system_cache: bool,
    trace: bool,
}

fn parse_cli() -> Result<Cli> {
    let mut cli = Cli::default();
    let mut args = std::env::args().skip(1);
    let usage = "usage: rustflow_bank_v2 CONFIG.json [--out F] [--max-steps N] [--digits D] [--guard-digits G] \
                 [--order LAST] [--series-order S] [--workers W] [--sampled-reduction true|false] \
                 [--sample-cache DIR] [--no-system-cache] [--trace]";
    while let Some(a) = args.next() {
        let mut value = |name: &str| args.next().ok_or_else(|| err(format!("{name} needs a value; {usage}")));
        let num = |name: &str, v: String| -> Result<u64> { v.parse().map_err(|_| err(format!("{name}: bad number {v}"))) };
        match a.as_str() {
            "--out" => cli.out = Some(value("--out")?),
            "--max-steps" => cli.max_steps = Some(num("--max-steps", value("--max-steps")?)? as usize),
            "--digits" => cli.digits = Some(num("--digits", value("--digits")?)? as u32),
            "--guard-digits" => cli.guard_digits = Some(num("--guard-digits", value("--guard-digits")?)? as u32),
            "--order" | "--last" => {
                let v = value("--order")?;
                cli.last = Some(v.parse().map_err(|_| err(format!("--order: bad integer {v}")))?)
            }
            "--series-order" => cli.series_order = Some(num("--series-order", value("--series-order")?)? as usize),
            "--workers" => cli.workers = Some(num("--workers", value("--workers")?)? as usize),
            "--sampled-reduction" => {
                cli.sampled = Some(match value("--sampled-reduction")?.as_str() {
                    "true" => true,
                    "false" => false,
                    v => return Err(err(format!("--sampled-reduction true|false, got {v}"))),
                })
            }
            "--sample-cache" => cli.cache = Some(PathBuf::from(value("--sample-cache")?)),
            "--no-system-cache" => cli.no_system_cache = true,
            "--trace" => cli.trace = true,
            "-h" | "--help" => {
                println!("{usage}");
                std::process::exit(0);
            }
            s if s.starts_with("--") => return Err(err(format!("unknown option {s}; {usage}"))),
            s if cli.config.is_empty() => cli.config = s.to_string(),
            s => return Err(err(format!("unexpected argument {s}; {usage}"))),
        }
    }
    if cli.config.is_empty() {
        return Err(err(usage));
    }
    Ok(cli)
}

fn main() -> Result<()> {
    let cli = parse_cli()?;
    let path = &cli.config;
    let base = std::path::Path::new(path).parent().unwrap().to_path_buf();
    let config: Value = serde_json::from_str(&std::fs::read_to_string(path).map_err(|e| err(format!("{path}: {e}")))?)
        .map_err(|e| err(e.to_string()))?;
    let started = Instant::now();
    let eps = symbol!("md553::eps");
    let names = ["p1", "p2", "t", "tb"];
    let mut gram = vec![vec![Atom::num(0); 4]; 4];
    gram[2][2] = Atom::num(1);
    gram[3][3] = Atom::num(1);
    for i in 0..4 {
        for j in (i + 1)..4 {
            let key = format!("{}.{}", names[i], names[j]);
            let v = config["gram"][&key].as_str().ok_or_else(|| err(format!("gram {key}")))?;
            gram[i][j] = exact(v)?;
            gram[j][i] = exact(v)?;
        }
    }
    let rows = config["rows"].as_array().cloned().unwrap_or_default();
    let mut lines: Option<Value> = None;
    let mut combos = Vec::new();
    let mut row_names = Vec::new();
    let mut row_terms = Vec::new();
    for row in &rows {
        let name = row["name"].as_str().ok_or_else(|| err("row name"))?.to_string();
        let file = base.join(row["table"].as_str().ok_or_else(|| err("row table"))?);
        let table: Value = serde_json::from_str(
            &std::fs::read_to_string(&file).map_err(|e| err(format!("{}: {e}", file.display())))?,
        )
        .map_err(|e| err(e.to_string()))?;
        match &lines {
            None => lines = Some(table["lines"].clone()),
            Some(l) if *l != table["lines"] => return Err(err(format!("{name}: chart lines differ from the first row"))),
            _ => {}
        }
        let scale = match config["scale"][&name].as_str() {
            Some(s) => exact(s)?,
            None => Atom::num(1),
        };
        let mut combo: BTreeMap<Integral, Atom> = BTreeMap::new();
        for req in table["requests"].as_array().ok_or_else(|| err("requests"))? {
            let index: Vec<i16> =
                req[0].as_array().ok_or_else(|| err("index"))?.iter().map(|v| v.as_i64().unwrap() as i16).collect();
            let mut c = Atom::num(0);
            for (j, cj) in req[1].as_array().ok_or_else(|| err("coefficient"))?.iter().enumerate() {
                c += imaginary_part(cj.as_str().ok_or_else(|| err("coefficient string"))?)?
                    * Atom::var(eps).pow(Atom::num(j as i64));
            }
            let entry = combo.entry(Integral(index)).or_insert_with(|| Atom::num(0));
            *entry = (entry.clone() + c * &scale).expand();
        }
        combo.retain(|_, v| !v.is_zero());
        row_terms.push(combo.len());
        row_names.push(name);
        combos.push(combo);
    }
    let lines = match lines {
        Some(l) => l,
        None => config["lines"].clone(),
    };
    let mut propagators = Vec::new();
    for line in lines.as_array().ok_or_else(|| err("lines"))? {
        let c: Vec<i64> = line["coeff"].as_array().unwrap().iter().map(|v| v.as_i64().unwrap()).collect();
        let m2 = match line["mass"].as_str() {
            Some("zero") => Atom::num(0),
            Some("top") => Atom::num(1),
            other => return Err(err(format!("mass {other:?}"))),
        };
        propagators.push(Propagator::quadratic(&c[..2], &c[2..], m2, &gram)?);
    }
    let family = IntegralFamily {
        name: config["family_name"].as_str().unwrap_or("rustflow_bank_v2").into(),
        loops: vec!["k".into(), "l".into()],
        external: names.iter().map(|s| s.to_string()).collect(),
        propagators,
        external_gram: gram,
        physical_propagators: config["physical_propagators"].as_u64().unwrap_or(8) as usize,
        epsilon: eps,
        dimension: 4,
    };
    let u = |k: &str, d: u64| config[k].as_u64().unwrap_or(d);
    let cache_root: Option<PathBuf> =
        cli.cache.clone().or_else(|| config["sample_cache_directory"].as_str().map(|s| base.join(s)));
    let options = FlowOptions {
        digits: cli.digits.unwrap_or(u("digits", 48) as u32),
        guard_digits: cli.guard_digits.unwrap_or(u("guard_digits", 40) as u32),
        series_order: cli.series_order.unwrap_or(u("series_order", 80) as usize),
        workers: cli.workers.unwrap_or(u("workers", 1) as usize),
        max_steps: cli.max_steps.unwrap_or(u("max_steps", 20000) as usize),
        sample_cache_directory: cache_root.as_ref().map(|d| d.join("samples")),
        cache_directory: if cli.no_system_cache { None } else { cache_root.as_ref().map(|d| d.join("systems")) },
        sampled_reduction: cli.sampled.unwrap_or(config["sampled_reduction"].as_bool().unwrap_or(true)),
        ..Default::default()
    };
    let last = cli.last.unwrap_or(config["last"].as_i64().unwrap_or(0) as i32);
    let trace = cli.trace || config["trace"].as_bool().unwrap_or(false);
    let context = RunContext {
        progress: Some(Arc::new(move |event| {
            if trace || matches!(event, Progress::Sample { .. } | Progress::Prepared { .. }) {
                eprintln!("{:.3}s {event:?}", started.elapsed().as_secs_f64());
            }
        })),
        ..Default::default()
    };
    eprintln!(
        "rustflow_bank_v2: digits {} guard {} max_steps {} workers {} sampled_reduction {} last {} cache {:?}",
        options.digits, options.guard_digits, options.max_steps, options.workers, options.sampled_reduction, last,
        cache_root
    );
    let backend = RustRedBackend::default();
    let point = KinematicPoint(BTreeMap::new());
    let (mode, labels, results) = if let Some(targets) = config["targets"].as_array() {
        let targets: Vec<Integral> = targets
            .iter()
            .map(|t| Integral(t.as_array().unwrap().iter().map(|v| v.as_i64().unwrap() as i16).collect()))
            .collect();
        let labels = targets.iter().map(|t| format!("{:?}", t.0)).collect::<Vec<_>>();
        // identity projections: one row per target (checkpointed samples)
        let identity: Vec<BTreeMap<Integral, Atom>> =
            targets.iter().map(|t| BTreeMap::from([(t.clone(), Atom::num(1))])).collect();
        let groups = vec![(family.clone(), identity)];
        ("targets", labels, solve_integral_projections(&groups, &point, last, &options, &backend, &context)?)
    } else {
        let groups = vec![(family.clone(), combos)];
        ("rows", row_names.clone(), solve_integral_projections(&groups, &point, last, &options, &backend, &context)?)
    };
    let mut out = Vec::new();
    for (label, r) in labels.iter().zip(&results) {
        let coeffs: BTreeMap<String, Value> = r
            .coefficients
            .iter()
            .map(|(n, c)| (n.to_string(), json!([c.re.to_string(), c.im.to_string()])))
            .collect();
        let errors: BTreeMap<String, String> =
            r.comparison_errors.iter().map(|(n, e)| (n.to_string(), e.to_string())).collect();
        out.push(json!({"label": label, "value_over_I": coeffs, "comparison_errors": errors,
            "verified_digits": r.verified_digits, "working_bits": r.working_bits, "samples": r.samples,
            "validation_samples": r.validation_samples, "refinements": r.refinements}));
    }
    let text = serde_json::to_string_pretty(&json!({
        "tool": "rustflow_bank_v2 (RustFlow 8e5cb6c symbolica-amflow, solve_integral_projections; RustRed reduction; Symbolica exact algebra; MPFR)",
        "convention": if mode == "targets" {
            "targets: value_over_I = I_a(eps) itself (identity projection), RustFlow native measure; D = 4 - 2 eps"
        } else {
            "rows: value_over_I = S / I with S = sum_a C_a(eps) I_a(eps); I_a in RustFlow's native measure; D = 4 - 2 eps"
        },
        "mode": mode,
        "rows_terms": row_names.iter().zip(&row_terms).map(|(n, t)| json!([n, t])).collect::<Vec<_>>(),
        "digits": options.digits, "guard_digits": options.guard_digits, "max_steps": options.max_steps,
        "series_order": options.series_order, "sampled_reduction": options.sampled_reduction,
        "sample_cache": cache_root.as_ref().map(|d| d.display().to_string()),
        "last": last, "workers": options.workers,
        "seconds": started.elapsed().as_secs_f64(), "results": out,
    }))
    .unwrap();
    match &cli.out {
        Some(o) => {
            let tmp = format!("{o}.tmp.{}", std::process::id());
            std::fs::write(&tmp, text.as_bytes()).map_err(|e| err(format!("{tmp}: {e}")))?;
            std::fs::rename(&tmp, o).map_err(|e| err(format!("{o}: {e}")))?;
        }
        None => println!("{text}"),
    }
    Ok(())
}
