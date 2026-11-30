//! Timing and accuracy of Higgs+jet canonical master-integral transport.
//!
//! The 48-master planar and 61-master nonplanar mixed QCD-electroweak systems
//! are transported from supplied boundary records of `fixtures/gg-hg/full-systems.json`
//! to destinations at chosen distances, through the checked public call, one
//! fixed low-level integration, or the numerical canonical kernel. Each
//! measurement prints one JSON line with wall time, the exclusive stage times
//! of `symbolica_amflow::stage_timing`, the accuracy against a checked
//! reference, and the process peak resident memory.
//!
//! Besides destinations derived from each record, two scenarios model a Monte
//! Carlo integration over a bank of boundaries: near-singular destinations
//! (`--distances collinear1:K,collinear2:K,soft:K`) and random binary64
//! destinations transported from their nearest bank entry (`--bank N`).
//!
//! Run: cargo run --release --locked --example gg_hg_transport_benchmark -- --help
//! Method and recorded numbers: docs/gg-hg-transport-benchmark.md
use serde_json::{Value, json};
use std::collections::BTreeMap;
use std::time::Instant;
use symbolica::domains::float::RealLike;
use symbolica::prelude::*;
use symbolica_amflow::algebraic::{CanonicalAlgebraicSystem, RootSeed, SquareRoot};
use symbolica_amflow::diffexp::EpsilonBoundary;
use symbolica_amflow::kinematics::KinematicPath;
use symbolica_amflow::physical_transport::{KernelTransport, RustFlow};
use symbolica_amflow::stage_timing::{self, StageTimes};
use symbolica_amflow::transport_cache::{
    BoundaryAccuracy, CachedBoundary, CachedPoint, EpsilonRange, PointKind, RootGerm, RootSheet,
    RustFlowCache, ScaledDistance,
};
use symbolica_amflow::{
    ComplexFloat, Error, FlowOptions, Precision, Prescription, Result, RunContext,
};

const NAMESPACE: &str = "gg_hg_transport_benchmark";
const USAGE: &str = "\
gg_hg_transport_benchmark [options]

  --fixture PATH        boundary records (default fixtures/gg-hg/full-systems.json)
  --cases LIST          comma-separated case labels or indices, or `all`,
                        `planar`, `nonplanar` (default W-Planar_EW1-2,W-NP_EW1-2)
  --modes LIST          checked,single,kernel,single-pass (default
                        checked,single,kernel); single-pass is
                        RustFlow::evaluate_single_pass on a bank of every
                        source boundary of the case's family in the fixture
  --digits LIST         requested digits (default 16,20)
  --guards LIST         guard digits (default 8,20,40)
  --orders LIST         series orders (default 16,32,64)
  --distances LIST      destinations: decimal multiples D of the recorded
                        step direction (destination = start + D * 1000 *
                        (recorded destination - start)), `fixture` for the
                        recorded destination, `partner` for the other vector
                        boson's start of the same crossing, and
                        `collinear1:K`, `collinear2:K`, `soft:K` for the
                        start moved to relative distance 10^-K of a
                        collinear or soft surface (see below)
                        (default fixture,0.01,0.1,1)
  --binary64            round destination coordinates to binary64 first
  --repeats N           timed repetitions per measurement (default 3)
  --threads LIST        run each measurement on this many threads at once,
                        each performing all repetitions on one shared flow
                        (default 1)
  --reference-digits N  requested digits of the checked reference (default:
                        the largest of --digits)
  --reference-guard N   guard digits of the checked reference (default 40)
  --reference-order N   starting order of the checked reference (default 64)
  --no-reference        skip the checked reference and its comparisons
  --bank N              instead of the per-record destinations: for every
                        family of the selected cases, N random destinations
                        near random bank entries, each transported by the
                        kernel from its nearest bank entry of the same
                        chamber (default 0: off). The bank holds every
                        source of the fixture and every recorded destination
                        value with its recorded error.
  --bank-radius R       relative perturbation of s and t around the drawn
                        bank entry; s and t are then rounded to binary64,
                        b stays exact (default 0.02)
  --bank-check          also transport from the second-nearest entry and
                        report the difference over the summed errors
  --seed N              seed of the bank destinations (default 1)
  --help                print this text

Near-singular destinations: of the record's start (x1, x2, b), with
x3 = b - x1 - x2, exactly one coordinate x_p is positive and above b for a
crossing of a physical point. collinear1:K multiplies the first negative
coordinate by 10^-K, collinear2:K the second, and the remaining negative one
absorbs the change; soft:K moves x_p to b + (x_p - b) 10^-K and scales both
negative coordinates by 10^-K. b is unchanged.
";

fn atom(text: &str) -> Result<Atom> {
    Atom::parse(text, NAMESPACE, Default::default()).map_err(|e| Error::InvalidInput(e.to_string()))
}
fn symbol(text: &str) -> Symbol {
    match atom(text).expect("fixture identifier").as_view() {
        AtomView::Var(v) => v.get_symbol(),
        _ => panic!("fixture identifier must be a symbol"),
    }
}
fn invalid(message: impl Into<String>) -> Error {
    Error::InvalidInput(message.into())
}
fn peak_resident_kib() -> u64 {
    std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|status| {
            status
                .lines()
                .find_map(|line| line.strip_prefix("VmHWM:"))
                .and_then(|rest| rest.split_whitespace().next()?.parse().ok())
        })
        .unwrap_or(0)
}

/// One canonical family shared by every mass and crossing of that family.
struct Family {
    name: String,
    flow: RustFlow<CanonicalAlgebraicSystem>,
    roots: Vec<Symbol>,
    construction_seconds: f64,
    /// Every source boundary of this family in the fixture, for the
    /// `single-pass` mode; empty unless that mode is selected.
    bank: RustFlowCache,
}

/// One supplied boundary record.
struct Case {
    label: String,
    family: usize,
    mass: String,
    permutation: u64,
    start: BTreeMap<Symbol, Atom>,
    recorded_destination: BTreeMap<Symbol, Atom>,
    germ: RootGerm,
    source: CachedBoundary,
    recorded_reference: Vec<Vec<ComplexFloat>>,
    /// The recorded destination values as a boundary, with the recorded
    /// error of that end point, when the fixture states one.
    recorded_boundary: Option<CachedBoundary>,
}

fn load_family(f: &Value) -> Result<Family> {
    let started = Instant::now();
    let n = f["dimension"].as_u64().unwrap() as usize;
    let letters = f["letters"]
        .as_array()
        .unwrap()
        .iter()
        .map(|a| atom(a.as_str().unwrap()))
        .collect::<Result<Vec<_>>>()?;
    let mut matrices = vec![vec![vec![Atom::new(); n]; n]; letters.len()];
    for row in f["matrix_entries"].as_array().unwrap() {
        let letter = row["letter"].as_u64().unwrap() as usize - 1;
        for e in row["entries"].as_array().unwrap() {
            matrices[letter][e[0].as_u64().unwrap() as usize - 1]
                [e[1].as_u64().unwrap() as usize - 1] = atom(e[2].as_str().unwrap())?;
        }
    }
    let roots = f["roots"]
        .as_array()
        .unwrap()
        .iter()
        .map(|r| {
            Ok(SquareRoot {
                symbol: symbol(r["name"].as_str().unwrap()),
                radicand: atom(r["radicand"].as_str().unwrap())?,
            })
        })
        .collect::<Result<Vec<_>>>()?;
    let root_symbols = roots.iter().map(|r| r.symbol).collect();
    let name = f["family"].as_str().unwrap().to_owned();
    let system = CanonicalAlgebraicSystem::new(
        symbol("eps"),
        &[symbol("s"), symbol("t"), symbol("b")],
        &letters,
        &matrices,
        roots,
    )?;
    let basis = (1..=n)
        .map(|j| atom(&format!("{name}_I{j}")))
        .collect::<Result<Vec<_>>>()?;
    let flow = RustFlow::new_canonical(
        system,
        &basis,
        &Atom::one(),
        Prescription::PlusI0,
        "Supplied mixed QCD-EW gg-to-Hg grid, exact regular chart, explicit original root germ",
    )?;
    Ok(Family {
        name,
        flow,
        roots: root_symbols,
        construction_seconds: started.elapsed().as_secs_f64(),
        bank: RustFlowCache::default(),
    })
}

fn coordinates(case: &Value, name: &str) -> Result<BTreeMap<Symbol, Atom>> {
    ["s", "t", "b"]
        .into_iter()
        .zip(case[name].as_array().unwrap())
        .map(|(s, a)| Ok((symbol(s), atom(a.as_str().unwrap())?)))
        .collect()
}

fn numbers(p: Precision, x: &Value) -> Result<Vec<Vec<ComplexFloat>>> {
    x.as_array()
        .unwrap()
        .iter()
        .map(|row| {
            row.as_array()
                .unwrap()
                .iter()
                .map(|z| {
                    p.parse(
                        z["real"].as_str().unwrap(),
                        z["imaginary"].as_str().unwrap(),
                    )
                })
                .collect()
        })
        .collect()
}

fn load_case(case: &Value, families: &[Family]) -> Result<Case> {
    let family = families
        .iter()
        .position(|f| f.name == case["family"].as_str().unwrap())
        .ok_or_else(|| invalid("case names an unknown family"))?;
    let owner = &families[family];
    let germ_of = |sheets: &Value| -> Result<RootGerm> {
        Ok(RootGerm {
            sheets: owner
                .roots
                .iter()
                .zip(sheets.as_array().unwrap())
                .map(|(&root, g)| {
                    Ok((
                        root,
                        match g.as_str().unwrap() {
                            "principal" => RootSheet::Principal,
                            "opposite_principal" => RootSheet::Opposite,
                            _ => return Err(invalid("unknown root germ")),
                        },
                    ))
                })
                .collect::<Result<_>>()?,
        })
    };
    let germ = germ_of(&case["source_root_germs"])?;
    // The records carry 100 decimal digits; their evidence is capped at 24.
    let p = Precision::decimal(140)?;
    let start = coordinates(case, "start")?;
    let source = CachedBoundary {
        identity: owner.flow.identity().clone(),
        point: CachedPoint::Exact(start.clone()).with_root_germ(germ.clone())?,
        kind: PointKind::Physical,
        range: EpsilonRange::new(0, 4)?,
        coefficients: numbers(p, &case["source_values"])?,
        accuracy: BoundaryAccuracy::supplied(
            24,
            p.bits,
            case["source_errors"]
                .as_array()
                .unwrap()
                .iter()
                .map(|row| {
                    row.as_array()
                        .unwrap()
                        .iter()
                        .map(|x| p.parse(x.as_str().unwrap(), "0").map(|z| z.re))
                        .collect()
                })
                .collect::<Result<Vec<_>>>()?,
            "Inherited original delta rounded upward plus decimal serialization reserve; cap24",
        )?,
    };
    let recorded_destination = coordinates(case, "destination")?;
    let recorded_reference = numbers(p, &case["reference_values"])?;
    // The end point's recorded error, rounded up to a power of ten, as for the
    // sources; its claimed digits never exceed the sources' 24.
    let delta = ["destination_delta", "endpoint_delta"]
        .into_iter()
        .find_map(|key| case[key].as_str())
        .and_then(|text| text.replace("*^", "e").parse::<f64>().ok());
    let destination_germ = match case.get("destination_root_germs") {
        Some(sheets) if sheets.is_array() => germ_of(sheets)?,
        _ => germ.clone(),
    };
    let recorded_boundary = match delta {
        Some(delta) if delta > 0.0 && delta.is_finite() => {
            let exponent = delta.log10().ceil() as i32;
            let digits = (-exponent).clamp(0, 24) as u32;
            if digits < 16 {
                None
            } else {
                let error = p.tolerance((-exponent) as u32);
                Some(CachedBoundary {
                    identity: owner.flow.identity().clone(),
                    point: CachedPoint::Exact(recorded_destination.clone())
                        .with_root_germ(destination_germ)?,
                    kind: PointKind::Physical,
                    range: EpsilonRange::new(0, 4)?,
                    coefficients: recorded_reference.clone(),
                    accuracy: BoundaryAccuracy::supplied(
                        digits,
                        p.bits,
                        vec![vec![error; recorded_reference[0].len()]; recorded_reference.len()],
                        "Recorded end point; recorded delta rounded upward to a power of ten",
                    )?,
                })
            }
        }
        _ => None,
    };
    Ok(Case {
        label: case["label"].as_str().unwrap().to_owned(),
        family,
        mass: case["mass"].as_str().unwrap().to_owned(),
        permutation: case["permutation"].as_u64().unwrap(),
        start,
        recorded_destination,
        germ,
        source,
        recorded_reference,
        recorded_boundary,
    })
}

/// A destination with the independent values recorded for it, if any.
struct Destination {
    name: String,
    point: BTreeMap<Symbol, Atom>,
    recorded: Option<Vec<Vec<ComplexFloat>>>,
}

/// Read a decimal such as `0.01` or `2.5e-3` as an exact rational number.
fn exact_decimal(text: &str) -> Result<Atom> {
    let (mantissa, exponent) = match text.split_once(['e', 'E']) {
        Some((mantissa, exponent)) => (
            mantissa,
            exponent
                .parse::<i64>()
                .map_err(|_| invalid(format!("decimal exponent in `{text}`")))?,
        ),
        None => (text, 0),
    };
    let (whole, fraction) = mantissa.split_once('.').unwrap_or((mantissa, ""));
    let digits = format!("{whole}{fraction}");
    if digits.is_empty()
        || !digits
            .trim_start_matches(['+', '-'])
            .bytes()
            .all(|b| b.is_ascii_digit())
    {
        return Err(invalid(format!("`{text}` is not a decimal number")));
    }
    let shift = exponent - fraction.len() as i64;
    let power = format!("10^{}", shift.unsigned_abs());
    atom(&if shift < 0 {
        format!("({digits})/({power})")
    } else {
        format!("({digits})*({power})")
    })
}

/// The exact rational value of a numeric atom.
fn exact(value: &Atom) -> Result<Rational> {
    let value = value.together().cancel();
    if let AtomView::Num(n) = value.as_view()
        && let symbolica::coefficient::Coefficient::Complex(c) = n.get_coeff_view().to_owned()
        && c.im.is_zero()
    {
        return Ok(c.re);
    }
    Err(invalid("coordinates must be exact real rationals"))
}

/// The record's start moved towards a collinear or soft surface; see the usage.
fn near_singular(case: &Case, kind: &str, decades: u32) -> Result<BTreeMap<Symbol, Atom>> {
    let [s, t, b] = ["s", "t", "b"].map(|name| exact(&case.start[&symbol(name)]));
    let (s, t, b) = (s?, t?, b?);
    let mut x = [s.clone(), t.clone(), &(&b - &s) - &t];
    let zero = Rational::zero();
    let positive = (0..3).filter(|&i| x[i] > zero).collect::<Vec<_>>();
    let [p] = positive[..] else {
        return Err(invalid(format!(
            "{}: near-singular destinations need exactly one positive invariant",
            case.label
        )));
    };
    if x[p] <= b {
        return Err(invalid(format!(
            "{}: the positive invariant does not exceed b",
            case.label
        )));
    }
    let negative = (0..3).filter(|&i| i != p).collect::<Vec<_>>();
    let factor = Rational::from((1, 1)) / Rational::from(Integer::from(10).pow(u64::from(decades)));
    match kind {
        "collinear1" | "collinear2" => {
            let (moved, other) = if kind == "collinear1" {
                (negative[0], negative[1])
            } else {
                (negative[1], negative[0])
            };
            x[moved] = &x[moved] * &factor;
            x[other] = &(&b - &x[p]) - &x[moved];
        }
        "soft" => {
            x[p] = &b + &(&(&x[p] - &b) * &factor);
            for &i in &negative {
                x[i] = &x[i] * &factor;
            }
        }
        _ => return Err(invalid(format!("unknown destination {kind}"))),
    }
    Ok(BTreeMap::from([
        (symbol("s"), Atom::num(x[0].clone())),
        (symbol("t"), Atom::num(x[1].clone())),
        (symbol("b"), Atom::num(b)),
    ]))
}

fn binary64_image(value: &Atom) -> Result<Atom> {
    let p = Precision { bits: 53 };
    let rounded = p.eval(value, &Default::default())?;
    Ok(Atom::num(rounded.re.to_rational()))
}

fn destination(case: &Case, cases: &[Case], name: &str, binary64: bool) -> Result<Destination> {
    let (mut point, recorded) = match name {
        "fixture" => (
            case.recorded_destination.clone(),
            Some(case.recorded_reference.clone()),
        ),
        "partner" => {
            let partner = cases
                .iter()
                .find(|other| {
                    other.family == case.family
                        && other.permutation == case.permutation
                        && other.mass != case.mass
                })
                .ok_or_else(|| invalid("no partner record with the other vector-boson mass"))?;
            if partner.germ != case.germ {
                return Err(invalid("partner record lies on a different root germ"));
            }
            (
                partner.start.clone(),
                Some(partner.source.coefficients.clone()),
            )
        }
        near if near.contains(':') => {
            let (kind, decades) = near.split_once(':').unwrap();
            let decades = decades
                .parse()
                .map_err(|_| invalid(format!("decades in `{near}`")))?;
            (near_singular(case, kind, decades)?, None)
        }
        multiple => {
            let scale = exact_decimal(multiple)? * Atom::num(1000);
            (
                case.start
                    .iter()
                    .map(|(&v, start)| {
                        (
                            v,
                            (start + &scale * (&case.recorded_destination[&v] - start))
                                .expand()
                                .together()
                                .cancel(),
                        )
                    })
                    .collect(),
                None,
            )
        }
    };
    let recorded = if binary64 {
        for value in point.values_mut() {
            *value = binary64_image(value)?;
        }
        None
    } else {
        recorded
    };
    Ok(Destination {
        name: if binary64 {
            format!("{name}@binary64")
        } else {
            name.to_owned()
        },
        point,
        recorded,
    })
}

fn distance(case: &Case, destination: &Destination) -> f64 {
    let p = Precision { bits: 64 };
    case.start
        .iter()
        .map(|(v, start)| {
            let difference = (&destination.point[v] - start).together().cancel();
            p.eval(&difference, &Default::default())
                .map(|z| z.re.to_f64().powi(2))
                .unwrap_or(f64::NAN)
        })
        .sum::<f64>()
        .sqrt()
}

/// What one transport returns for comparison.
struct Outcome {
    coefficients: Vec<Vec<ComplexFloat>>,
    /// Absolute error estimates per coefficient, when the route reports them.
    errors: Option<Vec<Vec<Float>>>,
    /// The same without the uncertainty inherited from the boundary.
    transport_errors: Option<Vec<Vec<Float>>>,
    /// Kernel-specific diagnostics.
    kernel: Option<Value>,
    verified_digits: Option<u32>,
    steps: usize,
    rejected_steps: usize,
    working_bits: u32,
    order: usize,
}

fn options(digits: u32, guard: u32, order: usize) -> FlowOptions {
    FlowOptions {
        digits,
        guard_digits: guard,
        series_order: order,
        ..Default::default()
    }
}

/// The public checked call on a bank that holds only the source.
fn checked(
    family: &Family,
    case: &Case,
    destination: &Destination,
    options: &FlowOptions,
) -> Result<Outcome> {
    let mut bank = RustFlowCache::default();
    bank.insert(case.source.clone())?;
    let policy = ScaledDistance {
        scales: BTreeMap::new(),
        admissible: |_: &CachedBoundary, _: &CachedPoint| Ok(true),
    };
    let result = family.flow.evaluate_to(
        &mut bank,
        &destination.point,
        Some(&case.germ),
        EpsilonRange::new(0, 4)?,
        options,
        &RunContext::default(),
        &policy,
    )?;
    let diagnostics = result
        .transport
        .as_ref()
        .map(|solution| solution.diagnostics.clone())
        .unwrap_or_default();
    Ok(Outcome {
        errors: Some(result.boundary.accuracy.comparison_errors().to_vec()),
        transport_errors: None,
        kernel: None,
        verified_digits: Some(result.boundary.accuracy.verified_digits()),
        coefficients: result.boundary.coefficients,
        steps: diagnostics.steps,
        rejected_steps: diagnostics.rejected_steps,
        working_bits: diagnostics.working_bits,
        order: diagnostics.expansion_order,
    })
}

/// One fixed integration through the low-level interface: exact pullback,
/// exact preparation, one numerical compilation and one accepted trajectory.
/// The result carries no accuracy evidence of its own.
fn single(
    family: &Family,
    case: &Case,
    destination: &Destination,
    options: &FlowOptions,
) -> Result<Outcome> {
    let range = EpsilonRange::new(0, 4)?;
    let p = Precision::decimal(options.digits + options.guard_digits)?;
    let path = KinematicPath::straight_line(
        symbol("benchmark_path_parameter"),
        &case.start,
        &destination.point,
    )?;
    let compiled = family
        .flow
        .system()
        .pullback(&path, 4)?
        .prepare()?
        .compile(p)?;
    let boundary: EpsilonBoundary = case.source.as_epsilon_boundary(&Atom::new(), range, p)?;
    let seeds = case
        .germ
        .sheets
        .iter()
        .map(|(&root, sheet)| {
            (
                root,
                match sheet {
                    RootSheet::Principal => RootSeed::Principal,
                    RootSheet::Opposite => RootSeed::Opposite,
                },
            )
        })
        .collect();
    let result = compiled.transport(
        &boundary,
        &[p.i(1)],
        &seeds,
        options,
        &RunContext::default(),
        false,
    )?;
    let diagnostics = result.solution.diagnostics;
    Ok(Outcome {
        coefficients: result.solution.coefficients,
        errors: None,
        transport_errors: None,
        kernel: None,
        verified_digits: None,
        steps: diagnostics.steps,
        rejected_steps: diagnostics.rejected_steps,
        working_bits: diagnostics.working_bits,
        order: diagnostics.expansion_order,
    })
}

/// One pass of the path-independent canonical kernel from the supplied
/// boundary, with its own error estimate. `order` is the largest chart order.
fn kernel(
    family: &Family,
    case: &Case,
    destination: &Destination,
    options: &FlowOptions,
) -> Result<Outcome> {
    let result = family.flow.transport_from(
        &case.source,
        &destination.point,
        Some(&case.germ),
        EpsilonRange::new(0, 4)?,
        options,
        &RunContext::default(),
    )?;
    Ok(kernel_outcome(result))
}

/// `RustFlow::evaluate_single_pass` on a bank of every source boundary of the
/// family: source selection with exact path admission, then one kernel pass.
fn single_pass(
    family: &Family,
    case: &Case,
    destination: &Destination,
    options: &FlowOptions,
) -> Result<Outcome> {
    let policy = ScaledDistance {
        scales: BTreeMap::new(),
        admissible: |_: &CachedBoundary, _: &CachedPoint| Ok(true),
    };
    let result = family.flow.evaluate_single_pass(
        &family.bank,
        &destination.point,
        Some(&case.germ),
        EpsilonRange::new(0, 4)?,
        options,
        &RunContext::default(),
        &policy,
    )?;
    Ok(kernel_outcome(result))
}

fn kernel_outcome(result: KernelTransport) -> Outcome {
    let diagnostics = result.diagnostics.unwrap_or_default();
    Outcome {
        errors: Some(result.boundary.accuracy.comparison_errors().to_vec()),
        transport_errors: Some(result.transport_errors),
        verified_digits: Some(result.boundary.accuracy.verified_digits()),
        coefficients: result.boundary.coefficients,
        steps: diagnostics.steps,
        rejected_steps: diagnostics.rejected_steps,
        working_bits: diagnostics.working_bits,
        order: diagnostics.series_order,
        kernel: Some(json!({
            "largest_step_ratio": diagnostics.largest_step_ratio,
            "integrated_norm": diagnostics.integrated_norm,
            "amplification": diagnostics.amplification,
            "inherited_error": diagnostics.inherited_error,
            "truncation_error": diagnostics.truncation_error,
            "rounding_error": diagnostics.rounding_error,
            "precision_escalations": diagnostics.precision_escalations,
            "budget_digits": diagnostics.budget_digits,
            "budget_relaxations": diagnostics.budget_relaxations,
        })),
    }
}

/// Largest difference on the mixed scale `max(1, |reference|)`, and the
/// largest ratio of the difference to the summed error estimates.
fn compare(
    values: &[Vec<ComplexFloat>],
    errors: Option<&[Vec<Float>]>,
    reference: &[Vec<ComplexFloat>],
    reference_errors: Option<&[Vec<Float>]>,
) -> (f64, Option<f64>) {
    let p = Precision { bits: 512 };
    let mut worst = 0.0_f64;
    let mut ratio: Option<f64> = errors.map(|_| 0.0);
    for (e, (row, reference_row)) in values.iter().zip(reference).enumerate() {
        for (i, (a, b)) in row.iter().zip(reference_row).enumerate() {
            let difference = p.norm(&p.sub(a, b));
            let magnitude = p.norm(b);
            let scale = if magnitude > p.real(1) {
                magnitude
            } else {
                p.real(1)
            };
            worst = worst.max((difference.clone() / scale).to_f64());
            if let (Some(errors), Some(ratio)) = (errors, ratio.as_mut()) {
                let mut allowed = errors[e][i].clone();
                if let Some(reference_errors) = reference_errors {
                    allowed += &reference_errors[e][i];
                }
                *ratio = ratio.max(if allowed > p.real(0) {
                    (difference / allowed).to_f64()
                } else if difference == p.real(0) {
                    0.0
                } else {
                    f64::INFINITY
                });
            }
        }
    }
    (worst, ratio)
}

fn stage_report(times: &StageTimes) -> Value {
    let mut stages = serde_json::Map::new();
    for (stage, seconds, calls) in times.stages() {
        if calls > 0 {
            stages.insert(
                stage.name().to_owned(),
                json!({"seconds": seconds, "calls": calls}),
            );
        }
    }
    json!({
        "stages": stages,
        "unattributed_seconds": times.unattributed_seconds(),
        "passes": times.passes().iter().map(|pass| json!({
            "working_bits": pass.working_bits,
            "series_order": pass.series_order,
            "seconds": pass.seconds,
            "completed": pass.completed,
        })).collect::<Vec<_>>(),
    })
}

fn list<T: std::str::FromStr>(text: &str) -> Result<Vec<T>> {
    text.split(',')
        .map(|item| {
            item.trim()
                .parse()
                .map_err(|_| invalid(format!("cannot read list item `{item}`")))
        })
        .collect()
}

struct Arguments {
    fixture: String,
    cases: String,
    modes: Vec<String>,
    digits: Vec<u32>,
    guards: Vec<u32>,
    orders: Vec<usize>,
    distances: Vec<String>,
    binary64: bool,
    repeats: usize,
    threads: Vec<usize>,
    reference_digits: Option<u32>,
    reference_guard: u32,
    reference_order: usize,
    reference: bool,
    bank: usize,
    bank_radius: f64,
    bank_check: bool,
    seed: u64,
}

fn arguments() -> Result<Option<Arguments>> {
    let mut parsed = Arguments {
        fixture: format!(
            "{}/fixtures/gg-hg/full-systems.json",
            env!("CARGO_MANIFEST_DIR")
        ),
        cases: "W-Planar_EW1-2,W-NP_EW1-2".into(),
        modes: vec!["checked".into(), "single".into(), "kernel".into()],
        digits: vec![16, 20],
        guards: vec![8, 20, 40],
        orders: vec![16, 32, 64],
        distances: vec!["fixture".into(), "0.01".into(), "0.1".into(), "1".into()],
        binary64: false,
        repeats: 3,
        threads: vec![1],
        reference_digits: None,
        reference_guard: 40,
        reference_order: 64,
        reference: true,
        bank: 0,
        bank_radius: 0.02,
        bank_check: false,
        seed: 1,
    };
    let mut input = std::env::args().skip(1);
    while let Some(flag) = input.next() {
        let mut value = || {
            input
                .next()
                .ok_or_else(|| invalid(format!("{flag} needs a value")))
        };
        match flag.as_str() {
            "--help" | "-h" => return Ok(None),
            "--fixture" => parsed.fixture = value()?,
            "--cases" => parsed.cases = value()?,
            "--modes" => parsed.modes = list(&value()?)?,
            "--digits" => parsed.digits = list(&value()?)?,
            "--guards" => parsed.guards = list(&value()?)?,
            "--orders" => parsed.orders = list(&value()?)?,
            "--distances" => parsed.distances = list(&value()?)?,
            "--binary64" => parsed.binary64 = true,
            "--repeats" => parsed.repeats = value()?.parse().map_err(|_| invalid("--repeats"))?,
            "--threads" => parsed.threads = list(&value()?)?,
            "--reference-digits" => {
                parsed.reference_digits = Some(
                    value()?
                        .parse()
                        .map_err(|_| invalid("--reference-digits"))?,
                )
            }
            "--reference-guard" => {
                parsed.reference_guard =
                    value()?.parse().map_err(|_| invalid("--reference-guard"))?
            }
            "--reference-order" => {
                parsed.reference_order =
                    value()?.parse().map_err(|_| invalid("--reference-order"))?
            }
            "--no-reference" => parsed.reference = false,
            "--bank" => parsed.bank = value()?.parse().map_err(|_| invalid("--bank"))?,
            "--bank-radius" => {
                parsed.bank_radius = value()?.parse().map_err(|_| invalid("--bank-radius"))?
            }
            "--bank-check" => parsed.bank_check = true,
            "--seed" => parsed.seed = value()?.parse().map_err(|_| invalid("--seed"))?,
            other => return Err(invalid(format!("unknown option {other}\n{USAGE}"))),
        }
    }
    if parsed.repeats == 0 || parsed.threads.contains(&0) {
        return Err(invalid("--repeats and --threads must be positive"));
    }
    Ok(Some(parsed))
}

type Route = fn(&Family, &Case, &Destination, &FlowOptions) -> Result<Outcome>;

fn route(mode: &str) -> Result<Route> {
    match mode {
        "checked" => Ok(checked),
        "single" => Ok(single),
        "kernel" => Ok(kernel),
        "single-pass" => Ok(single_pass),
        _ => Err(invalid(format!("unknown mode {mode}"))),
    }
}

fn main() -> Result<()> {
    let Some(arguments) = arguments()? else {
        print!("{USAGE}");
        return Ok(());
    };
    let fixture: Value = serde_json::from_str(
        &std::fs::read_to_string(&arguments.fixture)
            .map_err(|e| invalid(format!("{}: {e}", arguments.fixture)))?,
    )
    .map_err(|e| invalid(e.to_string()))?;
    let mut families = fixture["systems"]
        .as_array()
        .unwrap()
        .iter()
        .map(load_family)
        .collect::<Result<Vec<_>>>()?;
    for family in &families {
        // The kernel is built on first use; build it here to time it.
        let started = Instant::now();
        let kernel = family.flow.system().kernel()?;
        let mut degrees = BTreeMap::<usize, usize>::new();
        for degree in kernel.singular_degrees() {
            *degrees.entry(degree).or_default() += 1;
        }
        println!(
            "{}",
            json!({"record": "family", "family": family.name,
                   "construction_seconds": family.construction_seconds,
                   "kernel_construction_seconds": started.elapsed().as_secs_f64(),
                   "masters": kernel.dimension(),
                   "letters": kernel.letter_count(),
                   "letter_monomials": kernel.letter_terms(),
                   "nonzero_entries": kernel.nonzero_entries(),
                   "singular_polynomials_by_degree": degrees,
                   "peak_resident_kib": peak_resident_kib()})
        );
    }
    let cases = fixture["cases"]
        .as_array()
        .unwrap()
        .iter()
        .map(|case| load_case(case, &families))
        .collect::<Result<Vec<_>>>()?;
    let selected = cases
        .iter()
        .enumerate()
        .filter(|(index, case)| {
            arguments.cases.split(',').any(|item| {
                let item = item.trim();
                item == "all"
                    || item == case.label
                    || item.parse::<usize>() == Ok(*index)
                    || (item == "planar" && families[case.family].name == "Planar_EW1")
                    || (item == "nonplanar" && families[case.family].name == "NP_EW1")
            })
        })
        .map(|(_, case)| case)
        .collect::<Vec<_>>();
    if selected.is_empty() {
        return Err(invalid("no case selected"));
    }
    if arguments.bank > 0 {
        return bank_scenario(&arguments, &families, &cases, &selected);
    }
    if arguments.modes.iter().any(|mode| mode == "single-pass") {
        for case in &cases {
            families[case.family].bank.insert(case.source.clone())?;
        }
    }
    let families = families;
    for case in selected {
        let family = &families[case.family];
        for name in &arguments.distances {
            let destination = destination(case, &cases, name, arguments.binary64)?;
            let length = distance(case, &destination);
            // An independent checked evaluation at the largest requested
            // accuracy is the reference of every other route to this point.
            let reference = if arguments.reference {
                let digits = arguments
                    .reference_digits
                    .or(arguments.digits.iter().copied().max())
                    .unwrap_or(20);
                let started = Instant::now();
                match checked(
                    family,
                    case,
                    &destination,
                    &options(digits, arguments.reference_guard, arguments.reference_order),
                ) {
                    Ok(outcome) => {
                        let recorded = destination
                            .recorded
                            .as_ref()
                            .map(|recorded| compare(&outcome.coefficients, None, recorded, None).0);
                        println!(
                            "{}",
                            json!({"record": "reference", "case": case.label,
                                   "destination": destination.name, "distance": length,
                                   "digits": digits, "guard_digits": arguments.reference_guard,
                                   "series_order": arguments.reference_order,
                                   "seconds": started.elapsed().as_secs_f64(),
                                   "verified_digits": outcome.verified_digits,
                                   "steps": outcome.steps,
                                   "max_scaled_difference_to_recorded_values": recorded})
                        );
                        Some(outcome)
                    }
                    Err(error) => {
                        println!(
                            "{}",
                            json!({"record": "reference", "case": case.label,
                                   "destination": destination.name, "distance": length,
                                   "error": error.to_string()})
                        );
                        None
                    }
                }
            } else {
                None
            };
            for mode in &arguments.modes {
                let run = route(mode)?;
                for &digits in &arguments.digits {
                    for &guard in &arguments.guards {
                        for &order in &arguments.orders {
                            let options = options(digits, guard, order);
                            for &threads in &arguments.threads {
                                let record = measure(
                                    run,
                                    family,
                                    case,
                                    &destination,
                                    &options,
                                    arguments.repeats,
                                    threads,
                                    reference.as_ref(),
                                );
                                let mut record = match record {
                                    Ok(record) => record,
                                    Err(error) => json!({"error": error.to_string()}),
                                };
                                let fields = record.as_object_mut().unwrap();
                                for (key, value) in [
                                    ("record", json!("measurement")),
                                    ("mode", json!(mode)),
                                    ("case", json!(case.label)),
                                    ("family", json!(family.name)),
                                    ("destination", json!(destination.name)),
                                    ("distance", json!(length)),
                                    ("digits", json!(digits)),
                                    ("guard_digits", json!(guard)),
                                    ("series_order", json!(order)),
                                    ("threads", json!(threads)),
                                    ("peak_resident_kib", json!(peak_resident_kib())),
                                ] {
                                    fields.insert(key.into(), value);
                                }
                                println!("{record}");
                            }
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

/// Sign of every chamber surface of the Higgs+jet systems at `(s, t, b)`:
/// `s`, `t`, `u`, `b`, `4 - b` and, for the nonplanar family, `s - b` and
/// `4 - b + s`. `None` on a surface. Equal chambers are necessary for a
/// straight transport.
fn chamber(family: &str, [s, t, b]: &[Rational; 3]) -> Option<Vec<std::cmp::Ordering>> {
    let four = Rational::from(4);
    let mut surfaces = vec![s.clone(), t.clone(), &(b - s) - t, b.clone(), &four - b];
    if family == "NP_EW1" {
        surfaces.push(s - b);
        surfaces.push(&(&four - b) + s);
    }
    let zero = Rational::zero();
    surfaces
        .iter()
        .map(|value| match value.cmp(&zero) {
            std::cmp::Ordering::Equal => None,
            ordering => Some(ordering),
        })
        .collect()
}

/// One boundary of the bank scenario.
struct BankEntry<'a> {
    label: String,
    family: usize,
    point: [Rational; 3],
    chamber: Vec<std::cmp::Ordering>,
    boundary: &'a CachedBoundary,
}

/// SplitMix64, so that the destinations depend on `--seed` alone.
struct Random(u64);

impl Random {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    /// Uniform in `[0, 1)`.
    fn uniform(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1_u64 << 53) as f64
    }
    fn below(&mut self, n: usize) -> usize {
        (self.uniform() * n as f64) as usize % n
    }
}

/// Random binary64 destinations near the bank, each transported by the kernel
/// from its nearest bank entry of the same family, mass and chamber, as a
/// Monte Carlo integration over a bank would. Prints one measurement per
/// destination and setting and one summary per family and setting.
fn bank_scenario(
    arguments: &Arguments,
    families: &[Family],
    cases: &[Case],
    selected: &[&Case],
) -> Result<()> {
    let point_of = |boundary: &CachedBoundary| -> Result<[Rational; 3]> {
        let coordinates = boundary.point.restart_coordinates()?;
        let [s, t, b] = ["s", "t", "b"].map(|name| exact(&coordinates[&symbol(name)]));
        Ok([s?, t?, b?])
    };
    let mut entries = Vec::new();
    for case in cases {
        let family = &families[case.family];
        for (suffix, boundary) in std::iter::once(("start", &case.source))
            .chain(case.recorded_boundary.iter().map(|b| ("destination", b)))
        {
            let point = point_of(boundary)?;
            let Some(chamber) = chamber(&family.name, &point) else {
                continue;
            };
            entries.push(BankEntry {
                label: format!("{}:{suffix}", case.label),
                family: case.family,
                point,
                chamber,
                boundary,
            });
        }
    }
    let mut chosen = selected.iter().map(|case| case.family).collect::<Vec<_>>();
    chosen.sort_unstable();
    chosen.dedup();
    let range = EpsilonRange::new(0, 4)?;
    let distance = |a: &[Rational; 3], b: &[Rational; 3]| {
        // Relative distance in s and t; b is fixed per vector boson.
        (0..2)
            .map(|i| {
                let scale = a[i].to_f64().abs().max(1e-12);
                ((a[i].to_f64() - b[i].to_f64()) / scale).powi(2)
            })
            .sum::<f64>()
            .sqrt()
    };
    for &index in &chosen {
        let family = &families[index];
        let pool = entries
            .iter()
            .filter(|e| e.family == index)
            .collect::<Vec<_>>();
        if pool.is_empty() {
            return Err(invalid(format!("no bank entry for {}", family.name)));
        }
        // The destinations do not depend on the settings.
        let mut random = Random(arguments.seed ^ (index as u64).wrapping_mul(0x5851_f42d));
        let mut destinations = Vec::with_capacity(arguments.bank);
        while destinations.len() < arguments.bank {
            let anchor = pool[random.below(pool.len())];
            let mut moved = anchor.point.clone();
            for value in moved.iter_mut().take(2) {
                let factor = 1.0 + arguments.bank_radius * (2.0 * random.uniform() - 1.0);
                *value = Rational::try_from(value.to_f64() * factor)
                    .map_err(|e| invalid(e.to_string()))?;
            }
            if chamber(&family.name, &moved).as_ref() != Some(&anchor.chamber) {
                continue;
            }
            let mut candidates = pool
                .iter()
                .filter(|e| e.point[2] == moved[2] && e.chamber == anchor.chamber)
                .map(|e| (distance(&moved, &e.point), *e))
                .collect::<Vec<_>>();
            candidates.sort_by(|a, b| a.0.total_cmp(&b.0));
            destinations.push((moved, candidates));
        }
        for &digits in &arguments.digits {
            for &guard in &arguments.guards {
                for &order in &arguments.orders {
                    let options = options(digits, guard, order);
                    let mut seconds = Vec::new();
                    let mut failed = 0;
                    let mut left = 0;
                    let mut relaxed = 0;
                    for (number, (moved, candidates)) in destinations.iter().enumerate() {
                        let point = BTreeMap::from([
                            (symbol("s"), Atom::num(moved[0].clone())),
                            (symbol("t"), Atom::num(moved[1].clone())),
                            (symbol("b"), Atom::num(moved[2].clone())),
                        ]);
                        let (gap, source) = candidates[0];
                        let germ = source.boundary.point.root_germ().cloned();
                        let run = |from: &CachedBoundary| {
                            family.flow.transport_from(
                                from,
                                &point,
                                germ.as_ref(),
                                range,
                                &options,
                                &RunContext::default(),
                            )
                        };
                        let mut times = Vec::with_capacity(arguments.repeats);
                        let mut last = None;
                        for _ in 0..arguments.repeats {
                            let started = Instant::now();
                            let result = run(source.boundary);
                            times.push(started.elapsed().as_secs_f64());
                            last = Some(result);
                        }
                        times.sort_by(f64::total_cmp);
                        let median = times[times.len() / 2];
                        let mut record = json!({
                            "record": "measurement", "scenario": "bank", "mode": "kernel",
                            "case": format!("bank-{}-{number}", family.name),
                            "family": family.name, "source": source.label,
                            "relative_distance": gap, "digits": digits,
                            "guard_digits": guard, "series_order": order,
                            "repeats": arguments.repeats, "seconds_median": median,
                        });
                        let fields = record.as_object_mut().unwrap();
                        match last.expect("at least one repetition") {
                            Err(error) => {
                                failed += 1;
                                fields.insert("error".into(), json!(error.to_string()));
                            }
                            Ok(result) => {
                                seconds.push(median);
                                let diagnostics = result.diagnostics.clone().unwrap_or_default();
                                left += usize::from(diagnostics.working_bits > 106);
                                relaxed += usize::from(diagnostics.budget_relaxations > 0);
                                for (key, value) in [
                                    ("steps", json!(diagnostics.steps)),
                                    ("rejected_steps", json!(diagnostics.rejected_steps)),
                                    ("working_bits", json!(diagnostics.working_bits)),
                                    ("final_series_order", json!(diagnostics.series_order)),
                                    ("budget_digits", json!(diagnostics.budget_digits)),
                                    ("budget_relaxations", json!(diagnostics.budget_relaxations)),
                                    (
                                        "verified_digits",
                                        json!(result.boundary.accuracy.verified_digits()),
                                    ),
                                ] {
                                    fields.insert(key.into(), value);
                                }
                                // Path independence: the second-nearest entry is an
                                // independent boundary; both complete estimates
                                // must cover the difference.
                                if arguments.bank_check
                                    && let Some(&(second_gap, second)) = candidates.get(1)
                                {
                                    match run(second.boundary) {
                                        Ok(other) => {
                                            let (difference, ratio) = compare(
                                                &result.boundary.coefficients,
                                                Some(result.boundary.accuracy.comparison_errors()),
                                                &other.boundary.coefficients,
                                                Some(other.boundary.accuracy.comparison_errors()),
                                            );
                                            fields.insert(
                                                "second_source".into(),
                                                json!(second.label),
                                            );
                                            fields.insert(
                                                "second_relative_distance".into(),
                                                json!(second_gap),
                                            );
                                            fields.insert(
                                                "max_scaled_difference_to_second_source".into(),
                                                json!(difference),
                                            );
                                            fields.insert(
                                                "max_difference_over_both_errors".into(),
                                                json!(ratio),
                                            );
                                        }
                                        Err(error) => {
                                            fields.insert(
                                                "second_source_error".into(),
                                                json!(error.to_string()),
                                            );
                                        }
                                    }
                                }
                            }
                        }
                        println!("{record}");
                    }
                    seconds.sort_by(f64::total_cmp);
                    let count = seconds.len();
                    let mean = seconds.iter().sum::<f64>() / count.max(1) as f64;
                    println!(
                        "{}",
                        json!({"record": "summary", "scenario": "bank", "family": family.name,
                               "digits": digits, "guard_digits": guard, "series_order": order,
                               "destinations": destinations.len(), "failed": failed,
                               "seconds_median": seconds.get(count / 2),
                               "seconds_mean": mean,
                               "seconds_maximum": seconds.last(),
                               "left_double_double": left, "relaxed_budget": relaxed,
                               "bank_entries": pool.len(),
                               "peak_resident_kib": peak_resident_kib()})
                    );
                }
            }
        }
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn measure(
    run: Route,
    family: &Family,
    case: &Case,
    destination: &Destination,
    options: &FlowOptions,
    repeats: usize,
    threads: usize,
    reference: Option<&Outcome>,
) -> Result<Value> {
    // One thread: every repetition is timed on its own. Several threads: the
    // workers are started once and each performs all repetitions, as the
    // workers of an integrator would; the wall time of the whole batch gives
    // the throughput, and each worker times its own transports.
    let repeated = || -> Result<(Vec<f64>, (Outcome, StageTimes))> {
        let mut seconds = Vec::with_capacity(repeats);
        let mut last = None;
        for _ in 0..repeats {
            let started = Instant::now();
            let (outcome, times) =
                stage_timing::collect(|| run(family, case, destination, options));
            seconds.push(started.elapsed().as_secs_f64());
            last = Some((outcome?, times));
        }
        Ok((seconds, last.expect("at least one repetition")))
    };
    let started = Instant::now();
    let (mut seconds, (outcome, times)) = if threads == 1 {
        repeated()?
    } else {
        let mut workers = std::thread::scope(|scope| {
            let handles = (0..threads)
                .map(|_| scope.spawn(repeated))
                .collect::<Vec<_>>();
            handles
                .into_iter()
                .map(|handle| handle.join().expect("benchmark thread"))
                .collect::<Result<Vec<_>>>()
        })?;
        let last = workers.pop().expect("at least one worker");
        let mut seconds = last.0;
        for worker in workers {
            seconds.extend(worker.0);
        }
        (seconds, last.1)
    };
    let wall = started.elapsed().as_secs_f64();
    seconds.sort_by(f64::total_cmp);
    let median = seconds[seconds.len() / 2];
    let mut record = json!({
        "seconds_median": median,
        "seconds_minimum": seconds[0],
        "seconds_maximum": seconds[seconds.len() - 1],
        "batch_seconds": wall,
        "transports_per_second": (threads * repeats) as f64 / wall,
        "repeats": repeats,
        "steps": outcome.steps,
        "rejected_steps": outcome.rejected_steps,
        "working_bits": outcome.working_bits,
        "final_series_order": outcome.order,
        "verified_digits": outcome.verified_digits,
        "timing": stage_report(&times),
    });
    let fields = record.as_object_mut().unwrap();
    if let Some(errors) = &outcome.errors {
        let worst = errors
            .iter()
            .flatten()
            .map(|error| error.to_f64())
            .fold(0.0_f64, f64::max);
        fields.insert("max_reported_error".into(), json!(worst));
    }
    if let Some(kernel) = &outcome.kernel {
        fields.insert("kernel".into(), kernel.clone());
    }
    if let Some(reference) = reference {
        let (difference, ratio) = compare(
            &outcome.coefficients,
            outcome.errors.as_deref(),
            &reference.coefficients,
            reference.errors.as_deref(),
        );
        fields.insert(
            "max_scaled_difference_to_reference".into(),
            json!(difference),
        );
        fields.insert("max_difference_over_reported_errors".into(), json!(ratio));
        // Both routes start from identical boundary values, so the inherited
        // uncertainty cancels in their difference: the transport-only
        // estimate alone has to cover it.
        if let Some(transport_errors) = &outcome.transport_errors {
            let (_, ratio) = compare(
                &outcome.coefficients,
                Some(transport_errors),
                &reference.coefficients,
                None,
            );
            fields.insert("max_difference_over_transport_errors".into(), json!(ratio));
            let worst = transport_errors
                .iter()
                .flatten()
                .map(|error| error.to_f64())
                .fold(0.0_f64, f64::max);
            fields.insert("max_transport_error".into(), json!(worst));
        }
    }
    if let Some(recorded) = &destination.recorded {
        let (difference, _) = compare(&outcome.coefficients, None, recorded, None);
        fields.insert(
            "max_scaled_difference_to_recorded_values".into(),
            json!(difference),
        );
    }
    Ok(record)
}
