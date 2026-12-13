//! Offline benchmark of exact Frobenius preparations (test builds only).
//!
//! A fit caches every sample's reduced system as `system-<key>.json` in its
//! symbolic cache directory (`symbolic_cache`, `scratch/reductions` in the
//! campaign's jobs). Each holds the exact matrix `M(eta)` at one regulator
//! sample, the matrix `PreparedFlow` prepares at zero and at infinity.
//!
//! `RUSTFLOW_FROBENIUS_BENCH=<file or directory> cargo test --release --lib
//! -- --ignored bench_cached_frobenius_preparations --nocapture` prepares
//! each cached system of at least `RUSTFLOW_FROBENIUS_BENCH_MIN` masters
//! (default 20; at most `RUSTFLOW_FROBENIUS_BENCH_LIMIT` systems, largest
//! first) at the ends named in `RUSTFLOW_FROBENIUS_BENCH_ENDS` (default
//! `zero,infinity`), printing the time of every stage, the resident-set
//! growth and a digest of the prepared object: a digest equal across
//! revisions means identical preparations. `RUSTFLOW_FROBENIUS_BENCH_POLICY`
//! selects the normalization: `shear` (the default: blocks, a diagonal
//! shearing of the off-diagonal poles), `sylvester` (blocks, unipotent
//! off-diagonal gauges) or `whole` (whole-matrix balances).
use super::*;
use std::sync::Arc;
use std::time::Instant;

fn status_kib(field: &str) -> Option<u64> {
    std::fs::read_to_string("/proc/self/status")
        .ok()?
        .lines()
        .find_map(|line| line.strip_prefix(field))
        .and_then(|rest| rest.trim().trim_end_matches("kB").trim().parse().ok())
}

/// The cached systems under `path` with their keys, largest file first.
fn cached_systems(path: &std::path::Path) -> Vec<(std::path::PathBuf, String)> {
    let files = if path.is_dir() {
        std::fs::read_dir(path)
            .unwrap()
            .filter_map(|entry| Some(entry.ok()?.path()))
            .collect::<Vec<_>>()
    } else {
        vec![path.to_path_buf()]
    };
    let mut systems = files
        .into_iter()
        .filter_map(|file| {
            let name = file.file_name()?.to_str()?.to_owned();
            let key = name.strip_prefix("system-")?.strip_suffix(".json")?.to_owned();
            let size = std::fs::metadata(&file).ok()?.len();
            Some((size, file, key))
        })
        .collect::<Vec<_>>();
    systems.sort_by(|a, b| b.0.cmp(&a.0));
    systems.into_iter().map(|(_, file, key)| (file, key)).collect()
}

/// Load one cached system as `PreparedFlow` builds it.
pub(crate) fn load_cached_system(file: &std::path::Path, key: &str) -> Option<DifferentialSystem> {
    let (reduced, _) = crate::cache::read_system(file.parent()?, key).ok()??;
    Some(DifferentialSystem {
        variable: symbol!("symbolica_amflow::eta"),
        matrix: reduced.matrix,
    })
}

/// Prepare `system` at one end, returning the prepared object, the elapsed
/// seconds of each stage and the total.
pub(crate) fn timed_preparation(
    system: &DifferentialSystem,
    at_infinity: bool,
) -> (Result<PreparedFrobenius>, Vec<(String, f64)>, f64) {
    let stages = Arc::new(std::sync::Mutex::new(Vec::<(String, Instant)>::new()));
    let log = stages.clone();
    let context = RunContext {
        progress: Some(Arc::new(move |progress| {
            if let Progress::Stage { name } = progress {
                if std::env::var_os("RUSTFLOW_FROBENIUS_BENCH_LIVE").is_some() {
                    eprintln!("    live {:?} {name}", std::time::SystemTime::now());
                }
                log.lock().unwrap().push((name.clone(), Instant::now()));
            }
        })),
        ..Default::default()
    };
    let start = Instant::now();
    let prepared = if at_infinity {
        system
            .invert_variable(symbol!("symbolica_amflow::z"))
            .prepare_frobenius(&context)
    } else {
        system.prepare_frobenius(&context)
    };
    let end = Instant::now();
    let stages = stages.lock().unwrap().clone();
    // Each stage lasts until the next one starts; group the per-block and
    // per-eigenspace stages by their prefix.
    let mut grouped: Vec<(String, f64)> = Vec::new();
    for (index, (name, at)) in stages.iter().enumerate() {
        let until = stages.get(index + 1).map_or(end, |(_, next)| *next);
        let seconds = until.duration_since(*at).as_secs_f64();
        let label = name
            .split(" (")
            .next()
            .unwrap_or(name)
            .trim_end_matches(|c: char| c.is_ascii_digit() || c == '/' || c == ' ')
            .to_owned();
        match grouped.iter_mut().find(|(l, _)| *l == label) {
            Some((_, total)) => *total += seconds,
            None => grouped.push((label, seconds)),
        }
    }
    (prepared, grouped, end.duration_since(start).as_secs_f64())
}

pub(crate) fn preparation_digest(prepared: &PreparedFrobenius) -> String {
    let text = format!(
        "{:?}|{:?}|{:?}|{:?}|{:?}",
        prepared.normal, prepared.transformation, prepared.blocks, prepared.eigenspaces,
        prepared.nonzero_conditions
    );
    blake3::hash(text.as_bytes()).to_hex()[..16].to_owned()
}

#[test]
#[ignore = "offline benchmark; set RUSTFLOW_FROBENIUS_BENCH"]
fn bench_cached_frobenius_preparations() {
    let Some(path) = std::env::var_os("RUSTFLOW_FROBENIUS_BENCH") else {
        eprintln!("RUSTFLOW_FROBENIUS_BENCH is not set");
        return;
    };
    let minimum = std::env::var("RUSTFLOW_FROBENIUS_BENCH_MIN")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(20usize);
    let limit = std::env::var("RUSTFLOW_FROBENIUS_BENCH_LIMIT")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(usize::MAX);
    if std::env::var_os("RUSTFLOW_FROBENIUS_BENCH_ATOMS").is_some() {
        super::ATOM_EIGENSPACES.with(|flag| flag.set(true));
    }
    match std::env::var("RUSTFLOW_FROBENIUS_BENCH_POLICY").as_deref() {
        Ok("whole") => crate::normalize::WHOLE_MATRIX.with(|flag| flag.set(true)),
        Ok("sylvester") => crate::normalize::OFF_DIAGONAL
            .with(|flag| flag.set(crate::normalize::OffDiagonal::Sylvester)),
        _ => {}
    }
    let ends = std::env::var("RUSTFLOW_FROBENIUS_BENCH_ENDS")
        .unwrap_or_else(|_| "zero,infinity".into());
    let mut done = 0;
    for (file, key) in cached_systems(std::path::Path::new(&path)) {
        if done >= limit {
            break;
        }
        let Some(system) = load_cached_system(&file, &key) else {
            continue;
        };
        let n = system.matrix.len();
        if n < minimum {
            continue;
        }
        done += 1;
        for end in ends.split(',') {
            let at_infinity = end == "infinity";
            let before = status_kib("VmRSS:").unwrap_or(0);
            let (prepared, stages, total) = timed_preparation(&system, at_infinity);
            let hwm = status_kib("VmHWM:").unwrap_or(0);
            let digest = match &prepared {
                Ok(prepared) => format!(
                    "{} bytes(source,normal,transformation,chains)={:?} {}",
                    preparation_digest(prepared),
                    preparation_bytes(prepared),
                    preparation_shape(prepared)
                ),
                Err(error) => format!("error: {error}"),
            };
            println!(
                "{} n={n} end={end} total={total:.3}s rss_before={}MiB hwm={}MiB digest={digest}",
                &key[..12],
                before / 1024,
                hwm / 1024
            );
            for (stage, seconds) in stages {
                println!("    {seconds:9.3}s  {stage}");
            }
        }
    }
}

/// The blocks of the normal system (count and largest), the source's
/// blocks, the transformation's lowest and highest Laurent orders at zero
/// (a shearing's powers are its highest), and the exponents' span.
pub(crate) fn preparation_shape(prepared: &PreparedFrobenius) -> String {
    let largest = |blocks: &[Vec<usize>]| blocks.iter().map(Vec::len).max().unwrap_or(0);
    let source = prepared.source.blocks().unwrap_or_default();
    let orders = crate::normalize::fractions(&DifferentialSystem {
        variable: prepared.source.variable,
        matrix: prepared.transformation.clone(),
    })
    .map(|t| {
        let orders = t
            .iter()
            .flatten()
            .filter(|f| !f.is_zero())
            .map(crate::normalize::order_of);
        let (low, high) = orders.fold((i64::MAX, i64::MIN), |(l, h), o| (l.min(o), h.max(o)));
        format!("{low}..{high}")
    })
    .unwrap_or_else(|| "atoms".into());
    let exponents = prepared
        .eigenspaces
        .iter()
        .filter_map(|space| Rational::try_from(space.exponent.as_view()).ok())
        .map(|q| q.to_f64())
        .collect::<Vec<_>>();
    let span = exponents.iter().cloned().fold(f64::MIN, f64::max)
        - exponents.iter().cloned().fold(f64::MAX, f64::min);
    format!(
        "blocks(normal)={}x<={} blocks(source)={}x<={} transformation_orders={orders} exponent_span={span:.2}",
        prepared.blocks.len(),
        largest(&prepared.blocks),
        source.len(),
        largest(&source),
    )
}

fn atom_bytes(a: &Atom) -> usize {
    let mut bytes = Vec::new();
    a.as_view().export(&mut bytes).map_or(0, |_| bytes.len())
}

fn matrix_bytes(m: &[Vec<Atom>]) -> usize {
    m.iter().flatten().map(atom_bytes).sum()
}

/// Exported atom bytes of the preparation's parts: source, normal system,
/// transformation and Jordan chains.
pub(crate) fn preparation_bytes(prepared: &PreparedFrobenius) -> [usize; 4] {
    [
        matrix_bytes(&prepared.source.matrix),
        matrix_bytes(&prepared.normal.matrix),
        matrix_bytes(&prepared.transformation),
        prepared
            .eigenspaces
            .iter()
            .flat_map(|space| space.leading.iter().flatten().flatten())
            .map(atom_bytes)
            .sum(),
    ]
}
