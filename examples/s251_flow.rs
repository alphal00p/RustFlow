//! Auxiliary-mass-flow transport of a large external system with the algebraic kernel.
//!
//! The system is `dY/deta = A(eta, e) Y` with entries rational in `eta` and in the
//! dimensional regulator `e`, which every path holds fixed: `e` is a second variable
//! of the system with a zero derivative matrix, so that one exact preparation serves
//! every value of the regulator.
//!
//! ```text
//! s251_flow prepare SYSTEM CONNECTION [--workers N]
//! s251_flow run SYSTEM CONNECTION ROUTES EPS ROUTE EPS_KEY DIGITS GUARD ORDER OUTPUT [--loops N] [--soft ORDER]
//!     [--stop NAME] [--resume FILE] [--exact-boundary] [--dry] [--unprojected-endpoint]
//! s251_flow endpoint SYSTEM CONNECTION ROUTES EPS ROUTE EPS_KEY BITS ORDER STAGE CHECKPOINT OUTPUT
//!     [--max-pole-order M] [--partial]
//! ```
//!
//! The boundary carries the error of its rounding to the working precision and
//! of its stored 640-bit fixed point, and every transport inherits the errors
//! of the previous one; `--exact-boundary` declares it exact instead.
//!
//! `prepare` builds the [`PreparedAlgebraicConnection`], writes its bytes (keyed by
//! the SHA-256 of the system file) and reads them back. `run` transports the
//! boundary of one route through its checkpoints, around the monodromy loops at
//! the end point, projects the regular part with the Vandermonde system of the
//! loop eigenvalues `exp(2 pi i c e)` and, with `--soft`, continues the regular
//! part to the singular point `eta = 0` with [`AlgebraicKernel::laurent_endpoint`]:
//! the regular part keeps the solutions of integer exponents, among them poles at
//! `eta = 0`, and `I0` is the constant term of its Laurent expansion there (poles of
//! order at most `--max-pole-order`, default 4). Every line of the output is
//! JSON, with the bounds of the errors of the values (`errors`): those of the
//! transports, carried through the loops, the projection (with the first row
//! of the inverse Vandermonde matrix) and the series to `eta = 0`.
//! `--unprojected-endpoint` asks for the value at `eta = 0` of the solution
//! itself, which is singular there, instead of its regular part: a negative
//! control that must be refused.
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::collections::BTreeMap;
use std::time::Instant;
use symbolica::domains::float::{Complex, Float};
use symbolica::prelude::*;
use symbolica_amflow::algebraic::{
    AlgebraicKernel, AlgebraicKinematicSystem, ConnectionSignature, KernelRequest,
    PreparedAlgebraicConnection,
};
use symbolica_amflow::numeric::solve;
use symbolica_amflow::{ComplexFloat, FlowOptions, Precision, Result, RunContext};

type Point = BTreeMap<Symbol, Atom>;

fn atom(text: &str) -> Atom {
    Atom::parse(text, "s251_flow", Default::default())
        .unwrap_or_else(|error| panic!("{}: {error}", &text[..text.len().min(80)]))
}

fn symbol(text: &str) -> Symbol {
    match atom(text).as_view() {
        AtomView::Var(v) => v.get_symbol(),
        _ => panic!("not a symbol: {text}"),
    }
}

fn usage() -> libc::rusage {
    let mut usage = std::mem::MaybeUninit::<libc::rusage>::zeroed();
    unsafe {
        libc::getrusage(libc::RUSAGE_SELF, usage.as_mut_ptr());
        usage.assume_init()
    }
}

/// CPU seconds of this process, all threads.
fn cpu_seconds() -> f64 {
    let u = usage();
    let t = |v: libc::timeval| v.tv_sec as f64 + v.tv_usec as f64 * 1e-6;
    t(u.ru_utime) + t(u.ru_stime)
}

fn peak_kb() -> i64 {
    usage().ru_maxrss
}

struct Loaded {
    system: AlgebraicKinematicSystem,
    key: Vec<u8>,
    eta: Symbol,
    e: Symbol,
}

fn load(path: &str) -> Loaded {
    let bytes = std::fs::read(path).unwrap_or_else(|error| panic!("{path}: {error}"));
    let key = Sha256::digest(&bytes).to_vec();
    let document: Value = serde_json::from_slice(&bytes).expect("a JSON system");
    let n = document["dimension"].as_u64().unwrap() as usize;
    let eta = symbol("eta");
    let e = symbol("e");
    let mut matrix = vec![vec![Atom::new(); n]; n];
    for entry in document["entries"].as_array().unwrap() {
        let i = entry[0].as_u64().unwrap() as usize;
        let j = entry[1].as_u64().unwrap() as usize;
        let num = atom(entry[2].as_str().unwrap());
        let den = atom(entry[3].as_str().unwrap());
        matrix[i][j] = num / den;
    }
    let zero = vec![vec![Atom::new(); n]; n];
    Loaded {
        system: AlgebraicKinematicSystem {
            epsilon: symbol("eps"),
            derivatives: BTreeMap::from([(eta, matrix), (e, zero)]),
            roots: Vec::new(),
        },
        key,
        eta,
        e,
    }
}

fn signature(loaded: &Loaded) -> ConnectionSignature {
    loaded.system.connection_signature(0)
}

/// An exact rational `p/q` or `p/2^k`.
fn rational(text: &str) -> Atom {
    atom(text)
}

fn gaussian(re: &str, im: &str) -> Atom {
    rational(re) + rational(im) * atom("𝑖")
}

/// A fixed-point hexadecimal value `x / 2^640`.
fn hex_value(p: Precision, text: &str, shift: u32) -> Float {
    let (negative, digits) = match text.strip_prefix('-') {
        Some(rest) => (true, rest),
        None => (false, text),
    };
    let digits = digits.trim_start_matches("0x");
    let integer = rug::Integer::from_str_radix(digits, 16).expect("hexadecimal");
    let mut value = rug::Float::with_val(p.bits.max(integer.significant_bits() + 8), &integer);
    value >>= shift;
    if negative {
        value = -value;
    }
    Float::with_val(p.bits, &value)
}

fn hex_vector(p: Precision, values: &Value) -> Vec<ComplexFloat> {
    values
        .as_array()
        .unwrap()
        .iter()
        .map(|pair| {
            Complex::new(
                hex_value(p, pair[0].as_str().unwrap(), 640),
                hex_value(p, pair[1].as_str().unwrap(), 640),
            )
        })
        .collect()
}

fn decimal(value: &Float) -> String {
    value.as_raw().to_string_radix(10, None)
}

fn errors_json(errors: &[Float]) -> Value {
    errors.iter().map(|e| json!(e.to_f64())).collect()
}

fn vector_json(values: &[ComplexFloat]) -> Value {
    values
        .iter()
        .map(|v| json!([decimal(&v.re), decimal(&v.im)]))
        .collect()
}

/// Decimal digits of agreement, `-log10(|a - b| / max(|a|, |b|))`, 999 for equality.
fn digits(p: Precision, a: &[ComplexFloat], b: &[ComplexFloat]) -> Vec<f64> {
    a.iter()
        .zip(b)
        .map(|(x, y)| {
            let d = p.norm(&p.sub(x, y));
            let (nx, ny) = (p.norm(x), p.norm(y));
            let s = if nx.as_raw() > ny.as_raw() { nx } else { ny };
            if d.is_zero() {
                999.0
            } else if s.is_zero() {
                -999.0
            } else {
                -(d / s).as_raw().clone().log10().to_f64()
            }
        })
        .collect()
}

fn summary(values: &[f64]) -> Value {
    let mut sorted = values.to_vec();
    sorted.sort_by(f64::total_cmp);
    let worst = values
        .iter()
        .enumerate()
        .min_by(|a, b| a.1.total_cmp(b.1))
        .map(|(i, _)| i);
    json!({
        "min_digits": sorted.first(),
        "median_digits": sorted.get(sorted.len() / 2),
        "worst_master_local": worst,
        "masters_below_150": values.iter().filter(|&&d| d < 150.0).count(),
        "mask251_masters_digits": {"105": values[105], "106": values[106], "107": values[107], "108": values[108]},
    })
}

fn prepare(arguments: &[String]) -> Result<()> {
    let workers = arguments
        .iter()
        .position(|a| a == "--workers")
        .map_or(1, |i| arguments[i + 1].parse().unwrap());
    let context = RunContext::default();
    let (c0, w0) = (cpu_seconds(), Instant::now());
    let loaded = load(&arguments[0]);
    let (c1, w1) = (cpu_seconds(), Instant::now());
    let prepared = loaded.system.prepare_connection(0, workers, &context)?;
    let (c2, w2) = (cpu_seconds(), Instant::now());
    let bytes = prepared.to_bytes(&loaded.key)?;
    let (c3, w3) = (cpu_seconds(), Instant::now());
    std::fs::write(&arguments[1], &bytes).expect("write the connection");
    let read = std::fs::read(&arguments[1]).expect("read the connection");
    let (c4, w4) = (cpu_seconds(), Instant::now());
    let again = PreparedAlgebraicConnection::from_bytes(&read, &signature(&loaded), &loaded.key)?;
    let (c5, w5) = (cpu_seconds(), Instant::now());
    let kernel = AlgebraicKernel::from_prepared(&again);
    let (c6, w6) = (cpu_seconds(), Instant::now());
    let same = again.to_bytes(&loaded.key)? == bytes;
    println!(
        "{}",
        json!({
            "stage": "prepare",
            "workers": workers,
            "load_parse": {"cpu_s": c1 - c0, "wall_s": (w1 - w0).as_secs_f64()},
            "prepare_connection": {"cpu_s": c2 - c1, "wall_s": (w2 - w1).as_secs_f64()},
            "to_bytes": {"cpu_s": c3 - c2, "wall_s": (w3 - w2).as_secs_f64(), "bytes": bytes.len()},
            "from_bytes": {"cpu_s": c5 - c4, "wall_s": (w5 - w4).as_secs_f64()},
            "kernel_from_prepared": {"cpu_s": c6 - c5, "wall_s": (w6 - w5).as_secs_f64()},
            "reload_bytes_identical": same,
            "connection_sha256": format!("{:x}", Sha256::digest(&bytes)),
            "key_sha256_of_system_file": loaded.key.iter().map(|b| format!("{b:02x}")).collect::<String>(),
            "source_digest": PreparedAlgebraicConnection::SOURCE_DIGEST,
            "dimension": kernel.dimension(),
            "nonzero_entries": kernel.nonzero_entries(),
            "numerator_terms": kernel.numerator_terms(),
            "factors": kernel.factor_count(),
            "singular_polynomials": kernel.singular_polynomials(),
            "coupled_blocks": kernel.coupled_blocks(),
            "peak_rss_kb": peak_kb(),
        })
    );
    Ok(())
}

struct Transport<'a> {
    kernel: &'a AlgebraicKernel,
    options: FlowOptions,
    context: RunContext,
}

impl Transport<'_> {
    fn path(
        &self,
        start: &Point,
        via: &[Point],
        end: &Point,
        values: &[ComplexFloat],
        errors: &[Float],
    ) -> Result<(Vec<ComplexFloat>, Vec<Float>, Value)> {
        let coefficients = vec![values.to_vec()];
        let errors = vec![errors.to_vec()];
        let request = KernelRequest::new(start, end, None, &coefficients, &errors, 300)
            .with_complete_errors(true);
        let (c0, w0) = (cpu_seconds(), Instant::now());
        let (solution, times) = symbolica_amflow::stage_timing::collect(|| {
            self.kernel
                .transport_path(&request, via, &self.options, &self.context)
        });
        let solution = solution?;
        let stages: Value = times
            .stages()
            .filter(|(_, seconds, calls)| *seconds > 0.0 || *calls > 0)
            .map(|(stage, seconds, calls)| (format!("{stage:?}"), json!([seconds, calls])))
            .collect::<serde_json::Map<_, _>>()
            .into();
        let d = &solution.diagnostics;
        let worst = solution.errors[0]
            .iter()
            .zip(&solution.coefficients[0])
            .map(|(e, v)| {
                let scale = (v.re.as_raw().clone().abs().to_f64())
                    .max(v.im.as_raw().clone().abs().to_f64())
                    .max(1e-300);
                e.to_f64() / scale
            })
            .fold(0.0, f64::max);
        let record = json!({
            "cpu_s": cpu_seconds() - c0,
            "wall_s": w0.elapsed().as_secs_f64(),
            "charts": d.steps,
            "rejected": d.rejected_steps,
            "working_bits": d.working_bits,
            "budget_digits": d.budget_digits,
            "series_order": d.series_order,
            "precision_escalations": d.precision_escalations,
            "row_form_expansions": d.row_form_expansions,
            "row_form_fallbacks": d.row_form_fallbacks,
            "row_form_widened": d.row_form_widened,
            "inherited_error": d.inherited_error,
            "budget_relaxations": d.budget_relaxations,
            "amplification": d.amplification,
            "truncation_error": d.truncation_error,
            "rounding_error": d.rounding_error,
            "reported_worst_relative_error": worst,
            "verified_digits": solution.verified_digits,
            "stage_wall_s_calls": stages,
            "unattributed_wall_s": times.unattributed_seconds(),
        });
        let errors = solution.errors.into_iter().next().unwrap();
        Ok((
            solution.coefficients.into_iter().next().unwrap(),
            errors,
            record,
        ))
    }
}

fn run(arguments: &[String]) -> Result<()> {
    let flag = |name: &str| {
        arguments
            .iter()
            .position(|a| a == name)
            .map(|i| arguments[i + 1].clone())
    };
    let loops: Option<usize> = flag("--loops").map(|v| v.parse().unwrap());
    let soft: Option<usize> = flag("--soft").map(|v| v.parse().unwrap());
    let stop: Option<String> = flag("--stop");
    let dry = arguments.iter().any(|a| a == "--dry");
    let exact_boundary = arguments.iter().any(|a| a == "--exact-boundary");
    let unprojected = arguments.iter().any(|a| a == "--unprojected-endpoint");
    let max_pole_order: usize = flag("--max-pole-order").map_or(4, |v| v.parse().unwrap());
    // Lines of an earlier, interrupted run of the same request: completed checkpoints
    // and loops are taken from there (a torn last line is ignored).
    let resumed: Vec<Value> = flag("--resume")
        .and_then(|path| std::fs::read_to_string(path).ok())
        .map(|text| {
            text.lines()
                .filter_map(|line| serde_json::from_str::<Value>(line).ok())
                .filter(|v| v["values"].is_array())
                .collect()
        })
        .unwrap_or_default();
    let done = |name: &str| resumed.iter().rev().find(|v| v["name"] == name).cloned();
    let (system_path, connection_path, routes_path, eps_path) =
        (&arguments[0], &arguments[1], &arguments[2], &arguments[3]);
    let (route_name, eps_key) = (&arguments[4], &arguments[5]);
    let digits_requested: u32 = arguments[6].parse().unwrap();
    let guard: u32 = arguments[7].parse().unwrap();
    let order: usize = arguments[8].parse().unwrap();
    let output = &arguments[9];
    let mut out = std::fs::File::create(output).expect("output file");
    let mut emit = |value: Value| {
        use std::io::Write;
        println!("{value}");
        writeln!(out, "{value}").unwrap();
    };

    let (c0, w0) = (cpu_seconds(), Instant::now());
    // The signature and the key need the system's symbols and the hash of its file only.
    let system_bytes = std::fs::read(system_path).expect("system file");
    let key = Sha256::digest(&system_bytes).to_vec();
    drop(system_bytes);
    let eta = symbol("eta");
    let e = symbol("e");
    let signature = ConnectionSignature {
        epsilon: symbol("eps"),
        variables: vec![eta, e],
        roots: Vec::new(),
        dimension: 109,
        order: 0,
    };
    let bytes = std::fs::read(connection_path).expect("connection file");
    let prepared = PreparedAlgebraicConnection::from_bytes(&bytes, &signature, &key)?;
    let kernel = AlgebraicKernel::from_prepared(&prepared);
    emit(
        json!({"stage": "reload", "cpu_s": cpu_seconds() - c0, "wall_s": w0.elapsed().as_secs_f64(),
        "connection_sha256": format!("{:x}", Sha256::digest(&bytes))}),
    );

    let routes: Value =
        serde_json::from_str(&std::fs::read_to_string(routes_path).unwrap()).unwrap();
    let route = &routes[route_name.as_str()];
    let eps_all: Value = serde_json::from_str(&std::fs::read_to_string(eps_path).unwrap()).unwrap();
    let eps = &eps_all[eps_key.as_str()];
    let e_value = gaussian(eps["re"].as_str().unwrap(), eps["im"].as_str().unwrap());
    let point = |xy: &Value| -> Point {
        BTreeMap::from([
            (
                eta,
                gaussian(xy[0].as_str().unwrap(), xy[1].as_str().unwrap()),
            ),
            (e, e_value.clone()),
        ])
    };
    let p = Precision::decimal(digits_requested + guard)?;
    let reference_p = Precision {
        bits: p.bits.max(704),
    };
    let transport = Transport {
        kernel: &kernel,
        options: FlowOptions {
            digits: digits_requested,
            guard_digits: guard,
            series_order: order,
            max_steps: 100_000,
            ..FlowOptions::default()
        },
        context: RunContext::default(),
    };

    let parse_vector = |v: &Value| -> Vec<ComplexFloat> {
        v.as_array()
            .unwrap()
            .iter()
            .map(|pair| {
                p.parse(pair[0].as_str().unwrap(), pair[1].as_str().unwrap())
                    .unwrap()
            })
            .collect()
    };
    if dry {
        emit(
            json!({"stage": "dry", "route": route_name, "eps": eps_key, "bits": p.bits,
            "checkpoints": route["checkpoints"].as_array().map(Vec::len),
            "loop_nodes": route["loop"].as_array().map(Vec::len),
            "boundary_components": route["boundary_hex"].as_array().map(Vec::len),
            "resumable_lines": resumed.len(), "dimension": kernel.dimension()}),
        );
        return Ok(());
    }
    let start = point(&route["start"]);
    let mut values = hex_vector(p, &route["boundary_hex"]);
    // Rounding of the stored 640-bit fixed point and of its import to `p`.
    let rounding = |values: &[ComplexFloat]| -> Vec<Float> {
        values
            .iter()
            .map(|v| {
                let size =
                    v.re.as_raw().clone().abs().to_f64() + v.im.as_raw().clone().abs().to_f64();
                let unit = 2f64.powi(-(p.bits as i32)) + 2f64.powi(-640);
                Float::with_val(64, if exact_boundary { 0.0 } else { size * unit })
            })
            .collect()
    };
    let mut errors = rounding(&values);
    let mut at = start.clone();
    let reference = |name: &str| hex_vector(reference_p, &route["reference_hex"][name]);
    let mut record: BTreeMap<String, Vec<ComplexFloat>> = BTreeMap::new();
    for checkpoint in route["checkpoints"].as_array().unwrap() {
        let name = checkpoint["name"].as_str().unwrap();
        let via = checkpoint["via"]
            .as_array()
            .unwrap()
            .iter()
            .map(&point)
            .collect::<Vec<_>>();
        let end = point(&checkpoint["at"]);
        if let Some(line) = done(name) {
            values = parse_vector(&line["values"]);
            errors = match line["errors"].as_array() {
                Some(stored) => stored
                    .iter()
                    .map(|e| Float::with_val(64, e.as_f64().unwrap()))
                    .collect(),
                None => rounding(&values),
            };
            at = end;
            emit(line);
            if stop.as_deref() == Some(name) {
                return Ok(());
            }
            continue;
        }
        let (next, next_errors, stats) = transport.path(&at, &via, &end, &values, &errors)?;
        let baseline = route["reference_hex"]
            .get(name)
            .map(|_| summary(&digits(reference_p, &next, &reference(name))));
        emit(
            json!({"stage": "checkpoint", "name": name, "transport": stats,
            "vs_baseline": baseline, "values": vector_json(&next), "errors": errors_json(&next_errors)}),
        );
        record.insert(name.to_owned(), next.clone());
        values = next;
        errors = next_errors;
        at = end;
        if stop.as_deref() == Some(name) {
            return Ok(());
        }
    }

    // Monodromy loops around eta = 0, counter-clockwise from the end point.
    let classes = route["classes"]
        .as_array()
        .unwrap()
        .iter()
        .map(|c| c.as_f64().unwrap() as i64)
        .collect::<Vec<_>>();
    let loops = loops.unwrap_or(classes.len());
    let ring = route["loop"]
        .as_array()
        .unwrap()
        .iter()
        .map(&point)
        .collect::<Vec<_>>();
    let (closing, around) = ring.split_last().unwrap();
    let mut sequence = vec![values.clone()];
    let mut sequence_errors = vec![errors.clone()];
    for m in 1..=loops {
        if let Some(line) = done(&format!("loop{m}")) {
            sequence.push(parse_vector(&line["values"]));
            let stored = line["errors"]
                .as_array()
                .expect("a resumed loop with its errors")
                .iter()
                .map(|e| Float::with_val(64, e.as_f64().unwrap()))
                .collect::<Vec<_>>();
            sequence_errors.push(stored);
            emit(line);
            continue;
        }
        let (next, next_errors, stats) = transport.path(
            &at,
            around,
            closing,
            sequence.last().unwrap(),
            sequence_errors.last().unwrap(),
        )?;
        let name = format!("loop{m}");
        let agreement = digits(reference_p, &next, &reference(&name));
        emit(json!({"stage": "loop", "name": name, "transport": stats,
            "vs_baseline": summary(&agreement), "values": vector_json(&next),
            "errors": errors_json(&next_errors)}));
        sequence.push(next);
        sequence_errors.push(next_errors);
    }

    // Vandermonde projection: I^(m) = I_reg + sum_j w_j^m S_j, w_j = exp(2 pi i c_j e).
    let (c1, w1) = (cpu_seconds(), Instant::now());
    let e_numeric = {
        let parse = |text: &str| {
            let (num, den) = text.split_once("/2^").unwrap();
            let integer = rug::Integer::from_str_radix(num, 10).unwrap();
            let shift: u32 = den.parse().unwrap();
            let mut value =
                rug::Float::with_val(p.bits.max(integer.significant_bits() + 8), &integer);
            value >>= shift;
            Float::with_val(p.bits, &value)
        };
        Complex::new(
            parse(eps["re"].as_str().unwrap()),
            parse(eps["im"].as_str().unwrap()),
        )
    };
    let two_pi_i = Complex::new(
        p.real(0),
        Float::with_val(p.bits, rug::float::Constant::Pi) * 2i64,
    );
    let mut w = vec![p.i(1)];
    for &c in &classes {
        w.push(p.exp(&p.mul(&p.scale(&two_pi_i, c, 1), &e_numeric)));
    }
    let r = loops.min(classes.len());
    let matrix = (0..=r)
        .map(|m| (0..=r).map(|j| p.powi(&w[j], m as i64)).collect::<Vec<_>>())
        .collect::<Vec<_>>();
    let mut regular = Vec::new();
    for i in 0..values.len() {
        let rhs = (0..=r).map(|m| sequence[m][i].clone()).collect::<Vec<_>>();
        regular.push(solve(p, matrix.clone(), rhs)?[0].clone());
    }
    // I_reg = sum_m z_m I^(m) with z the first row of the inverse Vandermonde
    // matrix (V^T z = e_0): its errors are at most sum_m |z_m| err^(m), and the
    // rounding of the solve, a few units of p relative to the moduli of the terms.
    let transposed = (0..=r)
        .map(|j| (0..=r).map(|m| matrix[m][j].clone()).collect::<Vec<_>>())
        .collect::<Vec<_>>();
    let unit = (0..=r)
        .map(|m| if m == 0 { p.i(1) } else { p.i(0) })
        .collect::<Vec<_>>();
    let z = solve(p, transposed, unit)?;
    let z_moduli = z.iter().map(|z| p.norm(z).to_f64()).collect::<Vec<_>>();
    let ulp = 2f64.powi(-(p.bits as i32));
    let regular_errors = (0..values.len())
        .map(|i| {
            let mut bound = 0.0;
            let mut size = 0.0;
            for m in 0..=r {
                let modulus = p.norm(&sequence[m][i]).to_f64();
                bound += z_moduli[m] * sequence_errors[m][i].to_f64();
                size += z_moduli[m] * modulus;
            }
            Float::with_val(
                64,
                (bound + 16.0 * (r as f64 + 1.0) * ulp * size) * (1.0 + 1e-12),
            )
        })
        .collect::<Vec<_>>();
    let agreement = digits(reference_p, &regular, &reference("Ireg"));
    emit(
        json!({"stage": "Ireg", "cpu_s": cpu_seconds() - c1, "wall_s": w1.elapsed().as_secs_f64(),
        "inverse_vandermonde_first_row_moduli": z_moduli,
        "vs_baseline": summary(&agreement), "values": vector_json(&regular),
        "errors": errors_json(&regular_errors)}),
    );

    let origin = BTreeMap::from([(eta, Atom::num(0)), (e, e_value.clone())]);
    if let Some(soft_order) = soft {
        let (c2, w2) = (cpu_seconds(), Instant::now());
        let (source_values, source_errors) = if unprojected {
            (&values, &errors)
        } else {
            (&regular, &regular_errors)
        };
        match endpoint(
            &kernel,
            &at,
            &origin,
            source_values,
            source_errors,
            p,
            soft_order,
            max_pole_order,
            false,
        ) {
            Ok((values, value_errors, report)) => {
                let agreement = digits(reference_p, &values, &reference("I0"));
                emit(
                    json!({"stage": "I0", "unprojected": unprojected, "cpu_s": cpu_seconds() - c2, "wall_s": w2.elapsed().as_secs_f64(),
                    "endpoint": report, "vs_baseline": summary(&agreement), "values": vector_json(&values),
                    "errors": value_errors}),
                );
            }
            Err(error) => emit(
                json!({"stage": "I0", "unprojected": unprojected, "cpu_s": cpu_seconds() - c2, "error": error.to_string()}),
            ),
        }
    } else {
        // Stock RustFlow: ask the kernel itself to transport to the singular point.
        let outcome = transport.path(&at, &[], &origin, &regular, &errors);
        emit(
            json!({"stage": "I0_stock_kernel", "outcome": match outcome {
                Ok((_, _, stats)) => json!({"ok": stats}),
                Err(error) => json!({"error": error.to_string()}),
            }}),
        );
    }
    emit(
        json!({"stage": "done", "cpu_s_total": cpu_seconds() - c0, "wall_s_total": w0.elapsed().as_secs_f64(),
        "peak_rss_kb": peak_kb(), "bits": p.bits}),
    );
    Ok(())
}

/// `endpoint`: the stored vector `STAGE` of a route (640-bit fixed point, read
/// exactly, with an uncertainty of `2^-641` per part), taken at the end point of its checkpoint
/// `CHECKPOINT`, continued to `eta = 0` with
/// [`AlgebraicKernel::laurent_endpoint`] (poles of order at most `M`, default 4) in
/// `BITS` bits to Taylor order `ORDER`, and compared with the stored `I0` of the route.
/// `--partial` uses [`AlgebraicKernel::laurent_endpoint_partial`] instead, which reports
/// the values that do not converge instead of failing.
fn endpoint_command(arguments: &[String]) -> Result<()> {
    let (c0, w0) = (cpu_seconds(), Instant::now());
    let (system_path, connection_path, routes_path, eps_path) =
        (&arguments[0], &arguments[1], &arguments[2], &arguments[3]);
    let (route_name, eps_key) = (&arguments[4], &arguments[5]);
    let bits: u32 = arguments[6].parse().unwrap();
    let order: usize = arguments[7].parse().unwrap();
    let (stage_name, checkpoint_name, output) = (&arguments[8], &arguments[9], &arguments[10]);
    let max_pole_order: usize = arguments
        .iter()
        .position(|a| a == "--max-pole-order")
        .map_or(4, |i| arguments[i + 1].parse().unwrap());
    let partial = arguments.iter().any(|a| a == "--partial");
    let mut out = std::fs::File::create(output).expect("output file");
    let mut emit = |value: Value| {
        use std::io::Write;
        println!("{value}");
        writeln!(out, "{value}").unwrap();
    };
    let system_bytes = std::fs::read(system_path).expect("system file");
    let key = Sha256::digest(&system_bytes).to_vec();
    drop(system_bytes);
    let eta = symbol("eta");
    let e = symbol("e");
    let signature = ConnectionSignature {
        epsilon: symbol("eps"),
        variables: vec![eta, e],
        roots: Vec::new(),
        dimension: 109,
        order: 0,
    };
    let bytes = std::fs::read(connection_path).expect("connection file");
    let prepared = PreparedAlgebraicConnection::from_bytes(&bytes, &signature, &key)?;
    let kernel = AlgebraicKernel::from_prepared(&prepared);
    emit(
        json!({"stage": "reload", "cpu_s": cpu_seconds() - c0, "wall_s": w0.elapsed().as_secs_f64(),
        "connection_sha256": format!("{:x}", Sha256::digest(&bytes))}),
    );
    let routes: Value =
        serde_json::from_str(&std::fs::read_to_string(routes_path).unwrap()).unwrap();
    let route = &routes[route_name.as_str()];
    let eps_all: Value = serde_json::from_str(&std::fs::read_to_string(eps_path).unwrap()).unwrap();
    let eps = &eps_all[eps_key.as_str()];
    let e_value = gaussian(eps["re"].as_str().unwrap(), eps["im"].as_str().unwrap());
    let checkpoint = route["checkpoints"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| c["name"] == checkpoint_name.as_str())
        .expect("the checkpoint");
    let xy = &checkpoint["at"];
    let from = BTreeMap::from([
        (
            eta,
            gaussian(xy[0].as_str().unwrap(), xy[1].as_str().unwrap()),
        ),
        (e, e_value.clone()),
    ]);
    let origin = BTreeMap::from([(eta, Atom::num(0)), (e, e_value)]);
    let p = Precision { bits };
    let reference_p = Precision {
        bits: bits.max(704),
    };
    // Read exactly: rounded to `BITS`, the vector would excite the solutions that
    // are singular at `eta = 0`, whose coefficients grow there, at the level 2^-BITS.
    let values = hex_vector(reference_p, &route["reference_hex"][stage_name.as_str()]);
    let unit = 2f64.powi(-641);
    let errors = values
        .iter()
        .map(|_| Float::with_val(64, 2.0 * unit))
        .collect::<Vec<_>>();
    let (c1, w1) = (cpu_seconds(), Instant::now());
    match endpoint(
        &kernel,
        &from,
        &origin,
        &values,
        &errors,
        p,
        order,
        max_pole_order,
        partial,
    ) {
        Ok((result, result_errors, report)) => {
            let agreement = digits(
                reference_p,
                &result,
                &hex_vector(reference_p, &route["reference_hex"]["I0"]),
            );
            emit(
                json!({"stage": "I0", "from": stage_name, "at": checkpoint_name, "bits": bits,
                "max_pole_order": max_pole_order, "partial": partial, "cpu_s": cpu_seconds() - c1, "wall_s": w1.elapsed().as_secs_f64(), "endpoint": report,
                "vs_baseline": summary(&agreement), "values": vector_json(&result), "errors": result_errors}),
            );
        }
        Err(error) => emit(
            json!({"stage": "I0", "from": stage_name, "at": checkpoint_name, "bits": bits,
            "max_pole_order": max_pole_order, "partial": partial, "cpu_s": cpu_seconds() - c1, "error": error.to_string()}),
        ),
    }
    emit(json!({"stage": "done", "cpu_s_total": cpu_seconds() - c0,
        "wall_s_total": w0.elapsed().as_secs_f64(), "peak_rss_kb": peak_kb()}));
    Ok(())
}

/// The constant term at the singular end point of the Laurent expansion of the
/// regular part, with [`AlgebraicKernel::laurent_endpoint`] (or, `partial`,
/// [`AlgebraicKernel::laurent_endpoint_partial`]).
#[allow(clippy::too_many_arguments)]
fn endpoint(
    kernel: &AlgebraicKernel,
    from: &Point,
    to: &Point,
    values: &[ComplexFloat],
    errors: &[Float],
    p: Precision,
    order: usize,
    max_pole_order: usize,
    partial: bool,
) -> Result<(Vec<ComplexFloat>, Vec<f64>, Value)> {
    let (c0, w0) = (cpu_seconds(), Instant::now());
    let method = if partial {
        AlgebraicKernel::laurent_endpoint_partial
    } else {
        AlgebraicKernel::laurent_endpoint
    };
    let result = method(
        kernel,
        from,
        to,
        &[values.to_vec()],
        &[errors.to_vec()],
        p,
        order,
        max_pole_order,
        &RunContext::default(),
    )?;
    let report = json!({
        "cpu_s": cpu_seconds() - c0,
        "wall_s": w0.elapsed().as_secs_f64(),
        "order": result.order,
        "working_bits": result.working_bits,
        "tail_error": result.tail_error,
        "tail_error_log2": result.tail_error_log2,
        "guard_bits": result.guard_bits,
        "floor_limited": result.floor_limited,
        "convergence_ratio": result.convergence_ratio,
        "midpoint_defect": result.midpoint_defect,
        "pole_order": result.pole_order,
        "pole_orders": result.pole_orders[0],
        "unconverged": result.unconverged.iter().map(|(_, row)| row).collect::<Vec<_>>(),
        "tail_error_log2_by_value": result.tail_error_log2_by_value[0],
        "last_terms_log2_by_value": result.last_terms_log2_by_value[0],
        "series_errors": result.series_errors[0],
        "poles": result.poles.iter().map(|pole| vector_json(&pole[0])).collect::<Vec<_>>(),
    });
    Ok((
        result.values.into_iter().next().unwrap(),
        result.errors.into_iter().next().unwrap(),
        report,
    ))
}

fn main() -> Result<()> {
    let arguments = std::env::args().skip(1).collect::<Vec<_>>();
    match arguments.first().map(String::as_str) {
        Some("prepare") => prepare(&arguments[1..]),
        Some("run") => run(&arguments[1..]),
        Some("endpoint") => endpoint_command(&arguments[1..]),
        _ => panic!("usage: s251_flow prepare|run|endpoint ..."),
    }
}
