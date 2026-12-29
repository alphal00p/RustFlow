//! Collocation transport against the existing engines on the same input, one
//! thread, same requested digits; see `docs/collocation-benchmarks.md`.
//!
//! ```text
//! cargo run --release --example collocation_benchmark -- matrix INPUT.json ... \
//!     [--repeat 5] [--digits 20] [--guard 40] [--collocation-only]
//! cargo run --release --example collocation_benchmark -- system SYSTEM.json \
//!     SOURCE:TARGET ... --lanes 1/1000,1/900 [--repeat 5] [--digits 16] [--workers 1]
//! ```
//!
//! `matrix` takes systems in one variable from `scripts/benchmark_collocation.py`
//! and compares with `AlgebraicKernel` and `DifferentialSystem`. `system` takes a system in the format
//! of `fixtures/qcd-hj`, optionally with its singular polynomials as `factors`,
//! and compares with `AlgebraicKernel`: at every fixed value of the lanes, from
//! the same start values, which are the sums of the recorded Laurent series.
//! Factors not named by `--wall` count as false poles. A target `NAME@A/B` is the
//! point at that fraction of the way from the source to `NAME`, also beyond it.
//!
//! `--guard` sets the guard digits of the existing engines, `--collocation-guard`
//! those of the collocation (10), `--start-digits` the digits that it ascribes to the
//! start values of `system` (70: its own errors only), `--order` the series order of the existing one.
//!
//! Every line of the output is a JSON object with the median of the wall times.
use rug::{Complex, Float, Rational};
use serde_json::{Value, json};
use std::collections::BTreeMap;
use std::time::Instant;
use symbolica::prelude::*;
use symbolica_amflow::algebraic::{
    AlgebraicKernel, AlgebraicKinematicSystem, KernelRequest, SquareRoot,
};
use symbolica_amflow::collocation::{
    CollocationOptions, CollocationReport, ConnectionSource, ExactPoint, ExplicitSource,
    LaneBoundary, LaneSet, LaneTransport, Line, SampleValues, Wall, plan, transport,
};
use symbolica_amflow::patch_kernel::RationalSystem;
use symbolica_amflow::transport_cache::{RootGerm, RootSheet};
use symbolica_amflow::{
    BoundaryData, ComplexFloat, DifferentialSystem, FlowOptions, Precision, Result, RunContext,
    family,
};

const NAMESPACE: &str = "collocation_benchmark";

fn atom(text: &str) -> Atom {
    Atom::parse(text, NAMESPACE, Default::default())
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

/// An exact number from a fraction or a decimal literal.
fn rational(text: &str) -> Rational {
    if let Ok(value) = text.parse() {
        return value;
    }
    let (mantissa, exponent) = text.split_once(['e', 'E']).unwrap_or((text, "0"));
    let (whole, fraction) = mantissa.split_once('.').unwrap_or((mantissa, ""));
    let digits: rug::Integer = format!("{whole}{fraction}").parse().expect("a number");
    let power = exponent.parse::<i32>().expect("an exponent") - fraction.len() as i32;
    let scale = Rational::from(rug::Integer::from(rug::Integer::u_pow_u(
        10,
        power.unsigned_abs(),
    )));
    if power < 0 {
        Rational::from(digits) / scale
    } else {
        Rational::from(digits) * scale
    }
}

fn complex(value: &Value, bits: u32) -> Complex {
    Complex::with_val(bits, (rational(text(&value[0])), rational(text(&value[1]))))
}

fn modulus(value: &Complex) -> f64 {
    Float::with_val(53, value.abs_ref()).to_f64()
}

/// Largest difference over `max(1, |b|)`, the scale of the existing engines, and
/// over the largest modulus of `b`.
fn distance(a: &[Complex], b: &[Complex]) -> [f64; 2] {
    let largest = b.iter().map(modulus).fold(f64::MIN_POSITIVE, f64::max);
    a.iter().zip(b).fold([0.0; 2], |[one, all], (a, b)| {
        let bits = a.prec().0.max(b.prec().0);
        let error = modulus(&Complex::with_val(bits, a - b));
        [
            one.max(error / modulus(b).max(1.0)),
            all.max(error / largest),
        ]
    })
}

/// Median wall time of `repeat` runs after one that does not count, and the last
/// result.
fn timed<T>(repeat: usize, mut run: impl FnMut() -> T) -> (f64, T) {
    let mut result = run();
    let mut seconds = (0..repeat.max(1))
        .map(|_| {
            let clock = Instant::now();
            result = run();
            clock.elapsed().as_secs_f64()
        })
        .collect::<Vec<_>>();
    seconds.sort_by(f64::total_cmp);
    (seconds[seconds.len() / 2], result)
}

fn report(line: &mut Value, report: &CollocationReport) {
    line["samples"] = report.samples.into();
    line["cells"] = report.cells.into();
    line["digits_per_point"] = report.digits_per_point.into();
    line["corrections"] = report.corrections.into();
    line["long_blocks"] = report.long_blocks.into();
    line["bits"] = report.working_bits.into();
    line["lost_digits"] = report.lost_digits.into();
    line["start_digits"] = json!(report.start_digits);
    let mut growth = report.growth.clone();
    growth.sort_by(f64::total_cmp);
    if let Some(largest) = growth.last() {
        line["growth_median_largest"] = json!([growth[growth.len() / 2], largest]);
    }
    line["target_met"] = report.target_met.into();
    line["close_poles"] = report.close_poles.to_string().into();
    line["error_growth"] = report.error_growth.to_string().into();
    line["value_test"] = report.value_test.to_string().into();
}

struct Arguments {
    names: Vec<String>,
    repeat: usize,
    digits: Option<u32>,
    workers: usize,
    lanes: Vec<Rational>,
    walls: Vec<String>,
    series_order: usize,
    guard_digits: Option<u32>,
    /// Guard digits of the collocation.
    own_guard_digits: u32,
    /// Digits that the collocation ascribes to the start values of `system`.
    start_digits: u32,
    skip_existing: bool,
}

fn arguments() -> Arguments {
    let mut result = Arguments {
        names: Vec::new(),
        repeat: 5,
        digits: None,
        workers: 1,
        lanes: vec![Rational::from((1, 1000))],
        walls: Vec::new(),
        series_order: 80,
        guard_digits: None,
        own_guard_digits: 10,
        start_digits: 70,
        skip_existing: false,
    };
    let mut remaining = std::env::args().skip(1);
    while let Some(argument) = remaining.next() {
        let mut value = || {
            remaining
                .next()
                .unwrap_or_else(|| panic!("{argument} needs a value"))
        };
        match argument.as_str() {
            "--repeat" => result.repeat = value().parse().expect("a number of runs"),
            "--digits" => result.digits = Some(value().parse().expect("a number of digits")),
            "--workers" => result.workers = value().parse().expect("a number of threads"),
            "--lanes" => result.lanes = value().split(',').map(rational).collect(),
            "--wall" => result.walls.push(value()),
            "--order" => result.series_order = value().parse().expect("a series order"),
            "--guard" => result.guard_digits = Some(value().parse().expect("a number of digits")),
            "--collocation-guard" => {
                result.own_guard_digits = value().parse().expect("a number of digits");
            }
            "--start-digits" => {
                result.start_digits = value().parse().expect("a number of digits");
            }
            "--collocation-only" => result.skip_existing = true,
            _ => result.names.push(argument),
        }
    }
    result
}

fn matrix(path: &str, arguments: &Arguments) -> Result<()> {
    let input: Value = serde_json::from_str(&std::fs::read_to_string(path)?)
        .unwrap_or_else(|error| panic!("{path}: {error}"));
    let digits = arguments
        .digits
        .or(input["digits"].as_u64().map(|digits| digits as u32))
        .unwrap_or(20);
    let epsilon = text(&input["epsilon"]);
    let rules = BTreeMap::from([(atom("eps"), atom(epsilon))]);
    let entries = list(&input["matrix"])
        .iter()
        .map(|row| {
            list(row)
                .iter()
                .map(|e| {
                    family::substitute(&atom(text(e)), &rules)
                        .together()
                        .cancel()
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let eta = symbol("eta");
    let walls = list(&input["walls"])
        .iter()
        .map(|wall| Wall {
            name: text(&wall[0]).into(),
            form: atom(text(&wall[1])),
        })
        .collect::<Vec<_>>();
    let lanes = LaneSet {
        parameter: symbol("eps"),
        values: vec![rational(epsilon)],
    };
    let place = |value: &Value| {
        let coordinate = (rational(text(&value[0])), rational(text(&value[1])));
        ExactPoint(BTreeMap::from([(eta, coordinate)]))
    };
    let vector = |bits| {
        list(&input["boundary"])
            .iter()
            .map(|value| complex(value, bits))
            .collect::<Vec<_>>()
    };

    // Collocation; then once more with twenty digits more as a reference.
    let (prepare, source) = timed(arguments.repeat, || {
        let system = RationalSystem::from_matrix_atoms(&entries, eta)?;
        ExplicitSource::from_rational(eta, lanes.clone(), vec![system], walls.clone())
    });
    let source = source?;
    let start = LaneBoundary::supplied(
        &source,
        place(&input["start"]),
        lanes,
        vec![vector(500)],
        100,
    );
    let target = place(&input["end"]);
    let run = |digits| -> Result<LaneTransport> {
        let options = CollocationOptions {
            digits,
            guard_digits: arguments.own_guard_digits,
            ..Default::default()
        };
        let plan = plan(&source, &start, &target, &options)?;
        transport(&source, &start, &plan, &RunContext::default())
    };
    let (seconds, new) = timed(arguments.repeat, || run(digits));
    let reference = match input.get("exact") {
        Some(exact) => list(exact).iter().map(|v| complex(v, 500)).collect(),
        None => run(digits + 20)?.boundary.values.swap_remove(0),
    };
    let mut line = json!({
        "case": input["name"], "dimension": entries.len(), "digits": digits,
        "engine": "collocation", "false_poles": input["false_poles"],
        "prepare_seconds": prepare, "transport_seconds": seconds,
    });
    match new {
        Err(error) => line["error"] = error.to_string().into(),
        Ok(new) => {
            report(&mut line, &new.report);
            line["distance"] = json!(distance(&new.boundary.values[0], &reference));
        }
    }
    println!("{line}");

    if arguments.skip_existing {
        return Ok(());
    }
    kernel_on_matrix(&input, &entries, digits, arguments, &reference);
    // By default with the guard digits of scripts/benchmark_de.py.
    let guard_digits = arguments.guard_digits.unwrap_or(40);
    let p = Precision::decimal(digits + guard_digits)?;
    let system = DifferentialSystem {
        variable: eta,
        matrix: entries,
    };
    let context = RunContext::default();
    let (prepare, compiled) = timed(arguments.repeat, || system.compile(p, &Default::default()));
    let compiled = compiled?;
    let number = |value: &Value| p.parse(text(&value[0]), text(&value[1]));
    let boundary = BoundaryData {
        point: number(&input["start"])?,
        values: list(&input["boundary"])
            .iter()
            .map(number)
            .collect::<Result<_>>()?,
    };
    let end = [number(&input["end"])?];
    let options = FlowOptions {
        digits,
        guard_digits,
        series_order: arguments.series_order,
        ..Default::default()
    };
    let (seconds, old) = timed(arguments.repeat, || {
        compiled.transport(&boundary, &end, &options, &context)
    });
    let mut line = json!({
        "case": input["name"], "digits": digits, "engine": "DifferentialSystem",
        "prepare_seconds": prepare, "transport_seconds": seconds, "bits": p.bits,
    });
    match old {
        Err(error) => line["error"] = error.to_string().into(),
        Ok(old) => {
            line["steps"] = old.diagnostics.steps.into();
            line["rejected"] = old.diagnostics.rejected_steps.into();
            let values = old.values.iter().map(to_rug).collect::<Vec<_>>();
            line["distance"] = json!(distance(&values, &reference));
        }
    }
    println!("{line}");
    Ok(())
}

/// `AlgebraicKernel` on a system in one variable.
fn kernel_on_matrix(
    input: &Value,
    entries: &[Vec<Atom>],
    digits: u32,
    arguments: &Arguments,
    reference: &[Complex],
) {
    let context = RunContext::default();
    let system = AlgebraicKinematicSystem {
        epsilon: symbol("eps"),
        derivatives: BTreeMap::from([(symbol("eta"), entries.to_vec())]),
        roots: Vec::new(),
    };
    let mut line = json!({"case": input["name"], "digits": digits, "engine": "AlgebraicKernel"});
    let clock = Instant::now();
    match system.prepare_connection(0, 1, &context) {
        Err(error) => line["error"] = error.to_string().into(),
        Ok(prepared) => {
            let kernel = AlgebraicKernel::from_prepared(&prepared);
            line["prepare_seconds"] = clock.elapsed().as_secs_f64().into();
            let place = |value: &Value| {
                let part = |index: usize| Atom::num(rational(text(&value[index])));
                let point = part(0) + part(1) * Atom::i();
                BTreeMap::from([(symbol("eta"), point)])
            };
            let (from, to) = (place(&input["start"]), place(&input["end"]));
            let p = Precision { bits: 400 };
            let values = list(&input["boundary"])
                .iter()
                .map(|v| p.parse(text(&v[0]), text(&v[1])).expect("a number"))
                .collect::<Vec<_>>();
            let errors = vec![vec![
                symbolica::prelude::Float::with_val(64, 0);
                values.len()
            ]];
            let coefficients = vec![values];
            let request = KernelRequest::new(&from, &to, None, &coefficients, &errors, 100);
            let options = FlowOptions {
                digits,
                guard_digits: arguments.guard_digits.unwrap_or(10),
                series_order: arguments.series_order,
                ..Default::default()
            };
            let (seconds, result) = timed(arguments.repeat, || {
                kernel.transport(&request, &options, &context)
            });
            line["transport_seconds"] = seconds.into();
            match result {
                Err(error) => line["error"] = error.to_string().into(),
                Ok(result) => {
                    let values = result.coefficients[0]
                        .iter()
                        .map(to_rug)
                        .collect::<Vec<_>>();
                    line["charts"] = result.diagnostics.steps.into();
                    line["bits"] = result.diagnostics.working_bits.into();
                    line["distance"] = json!(distance(&values, reference));
                }
            }
        }
    }
    println!("{line}");
}

fn to_rug(value: &ComplexFloat) -> Complex {
    let bits = value.re.prec();
    Complex::with_val(bits, (value.re.as_raw(), value.im.as_raw()))
}

/// The system of a file; `lane` replaces epsilon.
fn system(document: &Value, lane: Option<&Rational>) -> AlgebraicKinematicSystem {
    let n = list(&document["masters"]).len();
    let eps = match lane {
        Some(value) => Atom::num(value.clone()),
        None => Atom::var(symbol("eps")),
    };
    let derivatives = list(&document["variables"])
        .iter()
        .map(|variable| {
            let mut matrix = vec![vec![Atom::new(); n]; n];
            for (k, entries) in list(&document["matrices"][text(variable)])
                .iter()
                .enumerate()
            {
                for entry in list(entries) {
                    let index = |i: usize| entry[i].as_u64().expect("an index") as usize;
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

type Coordinates = BTreeMap<Symbol, Rational>;

fn kinematic(arguments: &Arguments) -> Result<()> {
    let path = &arguments.names[1];
    let document: Value = serde_json::from_str(&std::fs::read_to_string(path)?)
        .unwrap_or_else(|error| panic!("{path}: {error}"));
    let digits = arguments.digits.unwrap_or(16);
    let context = RunContext::default();
    let walls = arguments
        .walls
        .iter()
        .map(|form| Wall {
            name: form.clone(),
            form: atom(form),
        })
        .collect();
    let clock = Instant::now();
    let source =
        ExplicitSource::from_algebraic(&system(&document, None), walls, arguments.workers)?;
    println!(
        "{}",
        json!({"engine": "collocation", "dimension": source.dimension(),
            "lanes": arguments.lanes.len(), "prepare_seconds": clock.elapsed().as_secs_f64()})
    );
    let mut kernels = Vec::new();
    if !arguments.skip_existing {
        let clock = Instant::now();
        for lane in &arguments.lanes {
            let prepared =
                system(&document, Some(lane)).prepare_connection(0, arguments.workers, &context)?;
            kernels.push(AlgebraicKernel::from_prepared(&prepared));
        }
        println!(
            "{}",
            json!({"engine": "AlgebraicKernel", "kernels": kernels.len(),
                "prepare_seconds": clock.elapsed().as_secs_f64()})
        );
    }
    let point = |name: &str| -> Coordinates {
        document["records"][name]["point"]
            .as_object()
            .unwrap_or_else(|| panic!("no record {name}"))
            .iter()
            .map(|(variable, value)| (symbol(variable), rational(text(value))))
            .collect()
    };
    // Sum of the Laurent series of a record at the values of the lanes.
    let values = |name: &str| -> Vec<Vec<Complex>> {
        let rows = list(&document["records"][name]["values"]);
        arguments
            .lanes
            .iter()
            .map(|lane| {
                let mut sum = vec![Complex::new(400); list(&rows[0]).len()];
                for row in rows.iter().rev() {
                    for (sum, value) in sum.iter_mut().zip(list(row)) {
                        *sum *= lane;
                        *sum += complex(value, 400);
                    }
                }
                sum
            })
            .collect()
    };
    let lanes = LaneSet {
        parameter: symbol("eps"),
        values: arguments.lanes.clone(),
    };
    for pair in &arguments.names[2..] {
        let (from, to) = pair.split_once(':').expect("SOURCE:TARGET");
        let (name, fraction) = to.split_once('@').unwrap_or((to, "1"));
        let fraction = rational(fraction);
        let (first, last) = (point(from), point(name));
        let end = first
            .iter()
            .map(|(&variable, a)| {
                let step = Rational::from(&last[&variable] - a);
                (variable, step * &fraction + a)
            })
            .collect::<Coordinates>();
        let vector = values(from);
        let expected = (fraction == 1).then(|| values(name));
        let start = LaneBoundary::supplied(
            &source,
            ExactPoint::real(first.clone()),
            lanes.clone(),
            vector.clone(),
            arguments.start_digits,
        );
        let target = ExactPoint::real(end.clone());
        let options = CollocationOptions {
            digits,
            guard_digits: arguments.own_guard_digits,
            ..Default::default()
        };
        let line = Line {
            from: start.point.clone(),
            to: target.clone(),
        };
        let connection = source.on_line(&line, &lanes)?;
        let mut sample = SampleValues::new(
            connection.pattern().entries().len(),
            lanes.values.len(),
            128,
        )?;
        let (sample_seconds, _) = timed(arguments.repeat, || {
            connection.sample(&Rational::from((1, 3)), 128, &mut sample)
        });
        let (seconds, new) = timed(arguments.repeat, || {
            let plan = plan(&source, &start, &target, &options)?;
            transport(&source, &start, &plan, &context)
        });
        let mut line = json!({"pair": pair, "digits": digits, "engine": "collocation",
            "lanes": lanes.values.len(), "sample_seconds": sample_seconds,
            "transport_seconds": seconds});
        let new = match new {
            Err(error) => {
                line["error"] = error.to_string().into();
                None
            }
            Ok(new) => {
                report(&mut line, &new.report);
                if let Some(expected) = &expected {
                    let all = new.boundary.values.iter().zip(expected);
                    line["distance_from_record"] =
                        json!(all.map(|(a, b)| distance(a, b)).collect::<Vec<_>>());
                }
                Some(new)
            }
        };
        println!("{line}");
        let atoms = |point: &Coordinates| {
            point
                .iter()
                .map(|(&variable, value)| (variable, Atom::num(value.clone())))
                .collect::<BTreeMap<_, _>>()
        };
        let (from, to) = (atoms(&first), atoms(&end));
        let roots = list(&document["roots"]);
        let germ = (!roots.is_empty()).then(|| RootGerm {
            sheets: roots
                .iter()
                .map(|root| (symbol(text(&root[0])), RootSheet::Principal))
                .collect(),
        });
        let p = Precision { bits: 400 };
        for (index, kernel) in kernels.iter().enumerate() {
            let coefficients = vec![
                vector[index]
                    .iter()
                    .map(|v| p.parse(&v.real().to_string(), &v.imag().to_string()))
                    .collect::<Result<Vec<_>>>()?,
            ];
            let errors = vec![vec![
                symbolica::prelude::Float::with_val(64, 0);
                vector[index].len()
            ]];
            let request = KernelRequest::new(&from, &to, germ.as_ref(), &coefficients, &errors, 70);
            let options = FlowOptions {
                digits,
                guard_digits: arguments.guard_digits.unwrap_or(4),
                series_order: arguments.series_order,
                ..Default::default()
            };
            let (seconds, old) = timed(arguments.repeat, || {
                kernel.transport(&request, &options, &context)
            });
            let mut line = json!({"pair": pair, "digits": digits, "engine": "AlgebraicKernel",
                "lane": lanes.values[index].to_string(), "transport_seconds": seconds});
            match old {
                Err(error) => line["error"] = error.to_string().into(),
                Ok(old) => {
                    let values = old.coefficients[0].iter().map(to_rug).collect::<Vec<_>>();
                    line["charts"] = old.diagnostics.steps.into();
                    line["bits"] = old.diagnostics.working_bits.into();
                    if let Some(expected) = &expected {
                        line["distance_from_record"] = json!(distance(&values, &expected[index]));
                    }
                    if let Some(new) = &new {
                        let other = &new.boundary.values[index];
                        line["distance_from_collocation"] = json!(distance(&values, other));
                    }
                }
            }
            println!("{line}");
        }
    }
    Ok(())
}

fn main() -> Result<()> {
    let arguments = arguments();
    match arguments.names.first().map(String::as_str) {
        Some("matrix") => arguments.names[1..]
            .iter()
            .try_for_each(|path| matrix(path, &arguments)),
        Some("system") if arguments.names.len() > 2 => kinematic(&arguments),
        _ => panic!("usage: collocation_benchmark matrix|system FILE ..."),
    }
}
