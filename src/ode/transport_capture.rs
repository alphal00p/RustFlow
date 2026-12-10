//! Self-contained snapshots of one certified transport, for replaying a real
//! production flow in a microbenchmark.
//!
//! A snapshot holds the exact source rows of a compiled system (with its
//! numerically valued parameters and declared nonzero domains), the boundary
//! data, the waypoints and the transport options that select the chart and
//! its checks. Rebuilding it compiles the same rows at the same precision, so
//! the replayed transport runs the same charts and checks as the original.
//! Nothing in the solver writes snapshots on its own: [`write`] is called only
//! from an explicit capture hook added for a measurement.
// Measurement builds call `write`, the chart benchmark `read`.
#![allow(dead_code)]
use super::{BoundaryData, CompiledSystem, compile_rows};
use crate::StepSizeStrategy;
use crate::local_coordinates::LocalCoordinate;
use crate::{ComplexFloat as C, Error, FlowOptions, Precision, ResidualArithmetic, Result};
use serde::{Deserialize, Serialize};
use symbolica::domains::float::Float;
use symbolica::prelude::*;

#[derive(Serialize, Deserialize)]
struct Snapshot {
    bits: u32,
    variable: String,
    rows: Vec<Vec<String>>,
    values: Vec<(String, String, String)>,
    pole_polynomials: Vec<String>,
    poles: Vec<(String, String)>,
    point: (String, String),
    boundary: Vec<(String, String)>,
    waypoints: Vec<(String, String)>,
    digits: u32,
    guard_digits: u32,
    series_order: usize,
    max_steps: usize,
    residual_arithmetic: String,
    local_coordinate: String,
    step_size_strategy: String,
}

/// A rebuilt transport: run it with `system.transport(&boundary, &waypoints, &options, ..)`.
pub(crate) struct Captured {
    pub(crate) system: CompiledSystem,
    pub(crate) boundary: BoundaryData,
    pub(crate) waypoints: Vec<C>,
    pub(crate) options: FlowOptions,
}

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|b| format!("{b:02x}")).collect()
}

fn unhex(text: &str) -> Result<Vec<u8>> {
    (0..text.len())
        .step_by(2)
        .map(|i| {
            u8::from_str_radix(text.get(i..i + 2).unwrap_or("?"), 16)
                .map_err(|_| Error::InvalidInput("transport snapshot: bad hex".into()))
        })
        .collect()
}

fn atom(a: &Atom) -> Result<String> {
    bincode::serde::encode_to_vec(a, bincode::config::standard())
        .map(|bytes| hex(&bytes))
        .map_err(|e| Error::InvalidInput(format!("transport snapshot: {e}")))
}

fn parse_atom(text: &str) -> Result<Atom> {
    bincode::serde::decode_from_slice::<Atom, _>(&unhex(text)?, bincode::config::standard())
        .map(|(a, _)| a)
        .map_err(|e| Error::InvalidInput(format!("transport snapshot: {e}")))
}

/// Exact: the precision and every significand digit in radix 16.
fn real(x: &Float) -> String {
    let raw = x.as_raw();
    format!("{}:{}", raw.prec(), raw.to_string_radix(16, None))
}

fn parse_real(text: &str) -> Result<Float> {
    let bad = || Error::InvalidInput(format!("transport snapshot: bad float {text}"));
    let (prec, digits) = text.split_once(':').ok_or_else(bad)?;
    let prec = prec.parse::<u32>().map_err(|_| bad())?;
    let parsed = rug::Float::parse_radix(digits, 16).map_err(|_| bad())?;
    Ok(Float::from_raw(rug::Float::with_val(prec, parsed)))
}

fn complex(z: &C) -> (String, String) {
    (real(&z.re), real(&z.im))
}

fn parse_complex(z: &(String, String)) -> Result<C> {
    Ok(C::new(parse_real(&z.0)?, parse_real(&z.1)?))
}

/// Write `system`'s transport from `boundary` along `waypoints` to `path`.
pub(crate) fn write(
    system: &CompiledSystem,
    boundary: &BoundaryData,
    waypoints: &[C],
    options: &FlowOptions,
    path: &std::path::Path,
) -> Result<()> {
    if options.pade.is_some() {
        return Err(Error::Unsupported("transport snapshot: Padé charts".into()));
    }
    let source = &system.source;
    let snapshot = Snapshot {
        bits: system.p.bits,
        variable: atom(&Atom::var(source.variable))?,
        rows: source
            .rows
            .iter()
            .map(|row| row.iter().map(atom).collect())
            .collect::<Result<_>>()?,
        values: source
            .values
            .iter()
            .map(|(a, z)| {
                let (re, im) = complex(z);
                Ok((atom(a)?, re, im))
            })
            .collect::<Result<_>>()?,
        pole_polynomials: system
            .pole_polynomials
            .iter()
            .map(atom)
            .collect::<Result<_>>()?,
        poles: system.poles.iter().map(complex).collect(),
        point: complex(&boundary.point),
        boundary: boundary.values.iter().map(complex).collect(),
        waypoints: waypoints.iter().map(complex).collect(),
        digits: options.digits,
        guard_digits: options.guard_digits,
        series_order: options.series_order,
        max_steps: options.max_steps,
        residual_arithmetic: options.residual_arithmetic.as_str().into(),
        local_coordinate: format!("{:?}", options.local_coordinate),
        step_size_strategy: format!("{:?}", options.step_size_strategy),
    };
    let text = serde_json::to_string(&snapshot)
        .map_err(|e| Error::InvalidInput(format!("transport snapshot: {e}")))?;
    std::fs::write(path, text).map_err(|e| Error::InvalidInput(format!("transport snapshot: {e}")))
}

/// Rebuild a snapshot written by [`write`].
pub(crate) fn read(path: &std::path::Path) -> Result<Captured> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| Error::InvalidInput(format!("transport snapshot {}: {e}", path.display())))?;
    let s: Snapshot = serde_json::from_str(&text)
        .map_err(|e| Error::InvalidInput(format!("transport snapshot: {e}")))?;
    let p = Precision { bits: s.bits };
    let variable = match parse_atom(&s.variable)?.as_view() {
        AtomView::Var(v) => v.get_symbol(),
        _ => return Err(Error::InvalidInput("transport snapshot: variable".into())),
    };
    let rows = s
        .rows
        .iter()
        .map(|row| row.iter().map(|a| parse_atom(a)).collect())
        .collect::<Result<Vec<Vec<Atom>>>>()?;
    let values = s
        .values
        .iter()
        .map(|(a, re, im)| Ok((parse_atom(a)?, parse_complex(&(re.clone(), im.clone()))?)))
        .collect::<Result<ahash::HashMap<_, _>>>()?;
    let mut system = compile_rows(variable, &rows, p, &values)?;
    let declared = s
        .pole_polynomials
        .iter()
        .map(|a| parse_atom(a))
        .collect::<Result<Vec<_>>>()?;
    let own = system.pole_polynomials.len();
    if declared.len() < own {
        return Err(Error::InvalidInput("transport snapshot: domains".into()));
    }
    system.exclude_polynomials(&declared[own..])?;
    let poles = s
        .poles
        .iter()
        .map(parse_complex)
        .collect::<Result<Vec<_>>>()?;
    if poles.len() != system.poles.len() {
        return Err(Error::InvalidInput(format!(
            "transport snapshot: rebuilt {} poles, captured {}",
            system.poles.len(),
            poles.len()
        )));
    }
    let options = FlowOptions {
        digits: s.digits,
        guard_digits: s.guard_digits,
        series_order: s.series_order,
        max_steps: s.max_steps,
        residual_arithmetic: match s.residual_arithmetic.as_str() {
            "ball" | "Ball" => ResidualArithmetic::Ball,
            _ => ResidualArithmetic::AdaptiveInteger,
        },
        local_coordinate: if s.local_coordinate == "BalancedMobius" {
            LocalCoordinate::BalancedMobius
        } else {
            LocalCoordinate::Identity
        },
        step_size_strategy: match s.step_size_strategy.as_str() {
            "Halving" => StepSizeStrategy::Halving,
            "Bracketed" => StepSizeStrategy::Bracketed,
            _ => StepSizeStrategy::Predicted,
        },
        ..FlowOptions::default()
    };
    Ok(Captured {
        system,
        boundary: BoundaryData {
            point: parse_complex(&s.point)?,
            values: s
                .boundary
                .iter()
                .map(parse_complex)
                .collect::<Result<_>>()?,
        },
        waypoints: s
            .waypoints
            .iter()
            .map(parse_complex)
            .collect::<Result<_>>()?,
        options,
    })
}
