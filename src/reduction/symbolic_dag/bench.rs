//! Offline benchmark of shared-graph builds from a request dump ([`super::dump`]).
//!
//! `RUSTFLOW_DAG_BENCH=<label>.jsonl cargo test --release --lib -- --ignored
//! bench_dumped_requests --nocapture` replays the dumped requests of one
//! family in time order through a fresh table with `RUSTFLOW_DAG_BENCH_WORKERS`
//! (default 16) fit workers: the requesting thread plus an idle pool of the
//! others, which help the searches as blocked sample workers would. By default
//! each distinct target set is requested once, at the first fiber that asked
//! for it (`RUSTFLOW_DAG_BENCH_ALL=1` replays every request). Each fiber has
//! its own session memo, as a sample's flow has. Progress events are printed
//! with time stamps, like a profiled solver log.
use super::*;
use std::io::BufRead;

fn unhex(text: &str) -> Vec<u8> {
    (0..text.len())
        .step_by(2)
        .map(|i| u8::from_str_radix(&text[i..i + 2], 16).unwrap())
        .collect()
}

fn atom(value: &serde_json::Value) -> Atom {
    let bytes = unhex(value.as_str().unwrap());
    Atom::import(&mut bytes.as_slice(), None).unwrap()
}

fn strings(value: &serde_json::Value) -> Vec<String> {
    value
        .as_array()
        .unwrap()
        .iter()
        .map(|s| s.as_str().unwrap().to_owned())
        .collect()
}

pub(super) fn family_from_json(value: &serde_json::Value) -> IntegralFamily {
    let epsilon = atom(&value["epsilon"]);
    IntegralFamily {
        name: value["name"].as_str().unwrap().to_owned(),
        loops: strings(&value["loops"]),
        external: strings(&value["external"]),
        external_gram: value["external_gram"]
            .as_array()
            .unwrap()
            .iter()
            .map(|row| row.as_array().unwrap().iter().map(atom).collect())
            .collect(),
        propagators: value["propagators"]
            .as_array()
            .unwrap()
            .iter()
            .map(|p| crate::Propagator {
                constant: atom(&p["constant"]),
                scalar_products: p["scalar_products"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(atom)
                    .collect(),
            })
            .collect(),
        physical_propagators: value["physical_propagators"].as_u64().unwrap() as usize,
        epsilon: match epsilon.as_view() {
            AtomView::Var(v) => v.get_symbol(),
            _ => panic!("the regulator is not a symbol"),
        },
        dimension: value["dimension"].as_i64().unwrap(),
    }
}

fn backend_from_json(
    value: &serde_json::Value,
) -> (RustRedBackend, crate::native::ExactSubstitution) {
    let backend = RustRedBackend {
        max_depth: value["max_depth"].as_u64().unwrap() as u32,
        max_targets: value["max_targets"].as_u64().unwrap() as usize,
        include_lorentz: value["include_lorentz"].as_bool().unwrap(),
        max_exact_frontier: value["max_exact_frontier"].as_u64().unwrap() as usize,
        max_backward_frontier: value["max_backward_frontier"].as_u64().unwrap() as usize,
        max_sector_batch: value["max_sector_batch"].as_u64().unwrap() as usize,
        native_workers: value["native_workers"].as_u64().unwrap() as usize,
        factorized: value["factorized"].as_bool().unwrap(),
        bubble_subloops: value["bubble_subloops"].as_bool().unwrap(),
        parametric_rules: value["parametric_rules"].as_bool().unwrap(),
        symmetry_rules: value["symmetry_rules"].as_bool().unwrap(),
        ..Default::default()
    };
    let text = value["substitution"].as_str().unwrap();
    let substitution = if text == "Adaptive" {
        crate::native::ExactSubstitution::Adaptive
    } else {
        let limit = text
            .trim_start_matches("TerminalLimit(")
            .trim_end_matches(')')
            .parse()
            .unwrap();
        crate::native::ExactSubstitution::TerminalLimit(limit)
    };
    (backend, substitution)
}

fn rational(value: &serde_json::Value) -> Rational {
    let atom = atom(value);
    if let AtomView::Num(num) = atom.as_view()
        && let Coefficient::Complex(value) = num.get_coeff_view().to_owned()
    {
        return value.re;
    }
    panic!("the regulator fiber is not a rational number")
}

fn env_usize(name: &str, default: usize) -> usize {
    std::env::var(name)
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(default)
}

#[test]
#[ignore = "benchmark: set RUSTFLOW_DAG_BENCH to a request dump"]
fn bench_dumped_requests() {
    let path = std::env::var("RUSTFLOW_DAG_BENCH").expect("RUSTFLOW_DAG_BENCH");
    let workers = env_usize("RUSTFLOW_DAG_BENCH_WORKERS", 16).max(1);
    let limit = env_usize("RUSTFLOW_DAG_BENCH_LIMIT", usize::MAX);
    let all = std::env::var_os("RUSTFLOW_DAG_BENCH_ALL").is_some();
    let mut lines = std::io::BufReader::new(std::fs::File::open(&path).unwrap())
        .lines()
        .map(|l| serde_json::from_str::<serde_json::Value>(&l.unwrap()).unwrap())
        .collect::<Vec<_>>();
    lines.sort_by(|a, b| {
        a["t"]
            .as_f64()
            .unwrap()
            .total_cmp(&b["t"].as_f64().unwrap())
    });
    let family = family_from_json(&lines[0]["family"]);
    let (inner, substitution) = backend_from_json(&lines[0]["backend"]);
    let dags = Arc::new(SymbolicDags::with_helpers(
        workers.clamp(1, 4),
        4 << 30,
        workers - 1,
    ));
    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads((workers - 1).max(1))
            .build()
            .unwrap(),
    );
    dags.attach_pool(&pool);
    let start = std::time::Instant::now();
    let progress: Arc<dyn Fn(Progress) + Send + Sync> = Arc::new(move |event| {
        eprintln!(
            "@{:.6} {:?} {event:?}",
            start.elapsed().as_secs_f64(),
            std::thread::current().id()
        )
    });
    let base = RunContext {
        progress: Some(progress),
        ..Default::default()
    }
    .with_symbolic_dags(&dags);
    let mut memos = BTreeMap::<String, Arc<crate::native::RayMemo>>::new();
    let mut seen = BTreeSet::new();
    let mut requests = 0;
    for (index, line) in lines.iter().enumerate() {
        let epsilon_text = line["epsilon"].as_str().unwrap().to_owned();
        let targets = line["targets"]
            .as_array()
            .unwrap()
            .iter()
            .map(|t| {
                Integral(
                    t.as_array()
                        .unwrap()
                        .iter()
                        .map(|n| n.as_i64().unwrap() as i16)
                        .collect(),
                )
            })
            .collect::<Vec<_>>();
        if !all && !seen.insert(request_key(&targets)) {
            continue;
        }
        if requests == limit {
            break;
        }
        requests += 1;
        let epsilon = rational(&line["epsilon_atom"]);
        let memo = memos.entry(epsilon_text.clone()).or_default().clone();
        let context = base.with_native_ray_memo(&memo);
        let profile = NativeDagProfile {
            backend: &inner,
            substitution,
        };
        let shared = DagBackend::new(&inner, profile, epsilon, dags.clone());
        let before = dags.stats();
        let started = std::time::Instant::now();
        let outcome = shared.reduce(&family, &targets, &context);
        let after = dags.stats();
        eprintln!(
            "REQUEST {index} at {:.3}: epsilon={epsilon_text} targets={} -> {} in {:.3} s; builds +{} extensions +{}",
            started.duration_since(start).as_secs_f64(),
            targets.len(),
            match &outcome {
                Ok(r) => format!("{} leaves", r.residuals.len()),
                Err(e) => format!("error {e}"),
            },
            started.elapsed().as_secs_f64(),
            after.builds - before.builds,
            after.extensions - before.extensions,
        );
    }
    eprintln!(
        "BENCH total {:.3} s, {requests} requests, stats {:?}",
        start.elapsed().as_secs_f64(),
        dags.stats()
    );
}
