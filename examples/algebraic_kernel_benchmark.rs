//! Times and accuracy of single-pass transports of a general algebraic system.
//!
//! ```text
//! cargo run --release --example algebraic_kernel_benchmark -- \
//!     fixtures/qcd-hj/elliptic-sector.json --profiles 16:4,30:10:120 \
//!     --general 20:15:70 top-999-6 top-1002-6 bottom-999-6 bottom-1002-6
//! ```
//!
//! The first argument is a system in the format of `fixtures/qcd-hj` (see the
//! README there); the others name pairs of a source and a target, records of that
//! file or JSON files with a `point` and, for a source, `values`. Options:
//!
//! - `--profiles D:G[:ORDER],...`: digits, guard digits and largest series order of
//!   the kernel transports (default `16:4`; the order is 80 unless given, too low for
//!   30 + 10 digits, see `docs/algebraic-kernel.md`);
//! - `--general D:G:ORDER`: also transport every pair once with the general route,
//!   from the exact preparation of the segment by `prepare_connection`;
//! - `--workers N`: threads of the preparation (default 1; more need a Symbolica
//!   licence);
//! - `--repeat N`: transports of every pair and profile (default 3);
//! - `--directory DIR`: where pairs that are no records of the system file are looked
//!   up, as `DIR/NAME.json`.
//!
//! Every line of the output is a JSON object. Times are wall-clock seconds of one
//! thread; `distance` is the largest difference from the target's record over
//! `max(1, |value|)`, where it has values, `reported` and `reported_scale` the
//! largest reported errors over `max(1, |value|)` and over the largest coefficient of
//! the component.
use serde_json::{Value, json};
use std::collections::BTreeMap;
use std::time::Instant;
use symbolica::prelude::*;
use symbolica_amflow::algebraic::{
    AlgebraicKernel, AlgebraicKinematicSystem, KernelRequest, RootSeed, SquareRoot,
};
use symbolica_amflow::diffexp::EpsilonBoundary;
use symbolica_amflow::transport_cache::{RootGerm, RootSheet};
use symbolica_amflow::{ComplexFloat, FlowOptions, Precision, Result, RunContext};

/// Precision of the records and of the comparisons.
const P: Precision = Precision { bits: 400 };

type Point = BTreeMap<Symbol, Atom>;
type Table = Vec<Vec<ComplexFloat>>;

fn atom(text: &str) -> Atom {
    Atom::parse(text, "algebraic_kernel_benchmark", Default::default())
        .unwrap_or_else(|error| panic!("{text}: {error}"))
}

fn symbol(text: &str) -> Symbol {
    match atom(text).as_view() {
        AtomView::Var(v) => v.get_symbol(),
        _ => panic!("not a symbol: {text}"),
    }
}

fn list(value: &Value) -> &[Value] {
    value.as_array().map_or(&[], Vec::as_slice)
}

fn text(value: &Value) -> &str {
    value
        .as_str()
        .unwrap_or_else(|| panic!("not a string: {value}"))
}

/// The system of a file and the number of its epsilon orders.
fn system(document: &Value) -> AlgebraicKinematicSystem {
    let n = list(&document["masters"]).len();
    let eps = Atom::var(symbol("eps"));
    let derivatives = list(&document["variables"])
        .iter()
        .map(|variable| {
            let mut matrix = vec![vec![Atom::new(); n]; n];
            for (k, entries) in list(&document["matrices"][text(variable)])
                .iter()
                .enumerate()
            {
                for entry in list(entries) {
                    let index = |i: usize| entry[i].as_u64().unwrap_or(0) as usize;
                    matrix[index(0)][index(1)] +=
                        atom(text(&entry[2])) * eps.pow(Atom::num(k as i64));
                }
            }
            (symbol(text(variable)), matrix)
        })
        .collect();
    let roots = list(&document["roots"])
        .iter()
        .map(|root| SquareRoot {
            symbol: symbol(text(&root[0])),
            radicand: atom(text(&root[1])),
        })
        .collect();
    AlgebraicKinematicSystem {
        epsilon: symbol("eps"),
        derivatives,
        roots,
    }
}

/// Point and values of a record; the values are empty for a bare target.
fn record(value: &Value) -> Result<(Point, Table)> {
    let point = value["point"]
        .as_object()
        .expect("a record has a point")
        .iter()
        .map(|(variable, value)| (symbol(variable), atom(text(value))))
        .collect();
    let values = list(&value["values"])
        .iter()
        .map(|row| {
            list(row)
                .iter()
                .map(|value| P.parse(text(&value[0]), text(&value[1])))
                .collect()
        })
        .collect::<Result<_>>()?;
    Ok((point, values))
}

/// Largest difference of two tables over `max(1, |b|)`.
fn distance(a: &Table, b: &Table) -> f64 {
    a.iter()
        .flatten()
        .zip(b.iter().flatten())
        .map(|(a, b)| P.norm(&P.sub(a, b)).to_f64() / P.norm(b).to_f64().max(1.0))
        .fold(0.0, f64::max)
}

/// Peak resident memory of this process in MB, where the system reports it.
fn peak_memory() -> Option<u64> {
    let status = std::fs::read_to_string("/proc/self/status").ok()?;
    let line = status.lines().find(|line| line.starts_with("VmHWM:"))?;
    let kilobytes = line.split_whitespace().nth(1)?.parse::<u64>().ok()?;
    Some(kilobytes / 1024)
}

struct Arguments {
    system: String,
    profiles: Vec<FlowOptions>,
    general: Option<FlowOptions>,
    workers: usize,
    repeat: usize,
    directory: Option<String>,
    pairs: Vec<(String, String)>,
}

fn options(text: &str) -> FlowOptions {
    let numbers = text
        .split(':')
        .map(|part| {
            part.parse()
                .unwrap_or_else(|_| panic!("not a profile: {text}"))
        })
        .collect::<Vec<usize>>();
    FlowOptions {
        digits: numbers[0] as u32,
        guard_digits: numbers[1] as u32,
        series_order: numbers.get(2).copied().unwrap_or(80),
        ..FlowOptions::default()
    }
}

fn arguments() -> Arguments {
    let mut result = Arguments {
        system: String::new(),
        profiles: vec![options("16:4")],
        general: None,
        workers: 1,
        repeat: 3,
        directory: None,
        pairs: Vec::new(),
    };
    let mut names = Vec::new();
    let mut remaining = std::env::args().skip(1);
    while let Some(argument) = remaining.next() {
        let mut value = || {
            remaining
                .next()
                .unwrap_or_else(|| panic!("{argument} needs a value"))
        };
        match argument.as_str() {
            "--profiles" => result.profiles = value().split(',').map(options).collect(),
            "--general" => result.general = Some(options(&value())),
            "--workers" => result.workers = value().parse().expect("a number of threads"),
            "--repeat" => result.repeat = value().parse().expect("a number of transports"),
            "--directory" => result.directory = Some(value()),
            _ => names.push(argument),
        }
    }
    let mut names = names.into_iter();
    result.system = names.next().expect("a system file");
    while let (Some(source), Some(target)) = (names.next(), names.next()) {
        result.pairs.push((source, target));
    }
    result
}

/// One transport of the general route from the exact preparation of the segment.
fn general(
    system: &AlgebraicKinematicSystem,
    prepared: &symbolica_amflow::algebraic::PreparedAlgebraicConnection,
    (start, end): (&Point, &Point),
    values: &Table,
    options: &FlowOptions,
) -> Result<(Table, Value)> {
    let context = RunContext::default();
    let p = Precision::decimal(options.digits + options.guard_digits)?;
    let clock = Instant::now();
    let segment = prepared.prepare_segment(
        symbol("path_parameter"),
        start,
        end,
        values.len() - 1,
        &context,
    )?;
    let preparation = clock.elapsed().as_secs_f64();
    let clock = Instant::now();
    let compiled = segment.compile(p)?;
    let compilation = clock.elapsed().as_secs_f64();
    let boundary = EpsilonBoundary {
        point: p.zero(),
        leading: 0,
        coefficients: values
            .iter()
            .map(|row| row.iter().map(|value| p.round(value)).collect())
            .collect(),
    };
    let seeds = system
        .roots
        .iter()
        .map(|root| (root.symbol, RootSeed::Principal))
        .collect();
    let clock = Instant::now();
    let result = compiled.transport(&boundary, &[p.i(1)], &seeds, options, &context, false)?;
    let transport = clock.elapsed().as_secs_f64();
    let diagnostics = &result.solution.diagnostics;
    let record = json!({
        "prepare_segment_seconds": preparation,
        "compile_seconds": compilation,
        "transport_seconds": transport,
        "charts": diagnostics.steps,
        "rejected": diagnostics.rejected_steps,
        "bits": p.bits,
    });
    Ok((result.solution.coefficients, record))
}

fn main() -> Result<()> {
    let arguments = arguments();
    let document: Value = serde_json::from_str(
        &std::fs::read_to_string(&arguments.system)
            .unwrap_or_else(|error| panic!("{}: {error}", arguments.system)),
    )
    .expect("a JSON system");
    let context = RunContext::default();
    let system = system(&document);
    let orders = document["orders"]
        .as_u64()
        .map_or(6, |orders| orders as usize);
    let clock = Instant::now();
    let prepared = system.prepare_connection(orders - 1, arguments.workers, &context)?;
    let kernel = AlgebraicKernel::from_prepared(&prepared);
    println!(
        "{}",
        json!({
            "system": arguments.system,
            "construction_seconds": clock.elapsed().as_secs_f64(),
            "workers": arguments.workers,
            "dimension": kernel.dimension(),
            "orders": kernel.orders(),
            "nonzero_entries": kernel.nonzero_entries(),
            "numerator_terms": kernel.numerator_terms(),
            "factors": kernel.factor_count(),
            "singular_polynomials": kernel.singular_polynomials(),
            "coupled_blocks": kernel.coupled_blocks(),
            "peak_megabytes": peak_memory(),
        })
    );
    let germ = (!system.roots.is_empty()).then(|| RootGerm {
        sheets: system
            .roots
            .iter()
            .map(|root| (root.symbol, RootSheet::Principal))
            .collect(),
    });
    let find = |name: &str| -> Result<(Point, Table)> {
        let value = &document["records"][name];
        if !value.is_null() {
            return record(value);
        }
        let path = match &arguments.directory {
            Some(directory) => format!("{directory}/{name}.json"),
            None => name.to_owned(),
        };
        let content =
            std::fs::read_to_string(&path).unwrap_or_else(|error| panic!("{path}: {error}"));
        record(&serde_json::from_str(&content).expect("a JSON record"))
    };
    for (source, target) in &arguments.pairs {
        let (start, values) = find(source)?;
        let (end, expected) = find(target)?;
        let errors = values
            .iter()
            .map(|row| vec![Float::with_val(64, 0); row.len()])
            .collect::<Vec<_>>();
        // A boundary of 70 digits: the reported errors are the transport's. With
        // exact values, numerical zeros far below the double-double domain would
        // need multiprecision arithmetic.
        let request = KernelRequest::new(&start, &end, germ.as_ref(), &values, &errors, 70);
        let mut reference = None::<Table>;
        for options in &arguments.profiles {
            let mut seconds = Vec::new();
            let mut outcome = None;
            for _ in 0..arguments.repeat.max(1) {
                let clock = Instant::now();
                outcome = Some(kernel.transport(&request, options, &context));
                seconds.push(clock.elapsed().as_secs_f64());
            }
            seconds.sort_by(f64::total_cmp);
            let mut line = json!({
                "pair": [source, target],
                "profile": format!("{}+{}", options.digits, options.guard_digits),
                "seconds_best": seconds[0],
                "seconds_median": seconds[seconds.len() / 2],
            });
            match outcome.expect("at least one transport") {
                Err(error) => line["error"] = error.to_string().into(),
                Ok(solution) => {
                    let (mut reported, mut scaled) = (0.0_f64, 0.0_f64);
                    for i in 0..kernel.dimension() {
                        let norm = |e: usize| P.norm(&solution.coefficients[e][i]).to_f64();
                        let scale = (0..values.len()).map(norm).fold(0.0, f64::max);
                        for e in 0..values.len() {
                            let error = solution.errors[e][i].to_f64();
                            reported = reported.max(error / norm(e).max(1.0));
                            if scale > 0.0 {
                                scaled = scaled.max(error / scale);
                            }
                        }
                    }
                    let diagnostics = &solution.diagnostics;
                    line["charts"] = diagnostics.steps.into();
                    line["rejected"] = diagnostics.rejected_steps.into();
                    line["largest_order"] = diagnostics.series_order.into();
                    line["bits"] = diagnostics.working_bits.into();
                    line["reported"] = reported.into();
                    line["reported_scale"] = scaled.into();
                    if !expected.is_empty() {
                        line["distance"] = distance(&solution.coefficients, &expected).into();
                    }
                    reference = Some(solution.coefficients);
                }
            }
            println!("{line}");
        }
        if let Some(options) = &arguments.general {
            let (coefficients, mut line) =
                general(&system, &prepared, (&start, &end), &values, options)?;
            line["pair"] = json!([source, target]);
            line["route"] = "general".into();
            if !expected.is_empty() {
                line["distance"] = distance(&coefficients, &expected).into();
            }
            if let Some(reference) = &reference {
                line["distance_from_kernel"] = distance(reference, &coefficients).into();
            }
            println!("{line}");
        }
    }
    println!("{}", json!({ "peak_megabytes": peak_memory() }));
    Ok(())
}
