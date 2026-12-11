//! The certificate's first-step prediction on whole transports. From the
//! working precision of the default options down to the rounding floor of
//! the certificate, the charts a transport accepts with the prediction stay
//! within a small factor of those it accepts from the tail and pole
//! proposals alone, default options finish within `max_steps`, and the
//! values carry the requested digits.
use super::*;

/// `y' = k / (2 - x) y` with `y(0) = 1`, so `y(19/10) = 20^k`.
fn pole(k: i64) -> impl Fn(Symbol) -> Vec<Vec<Atom>> {
    move |x| vec![vec![Atom::num(k) / (Atom::num(2) - Atom::var(x))]]
}

/// A stiff three-component system with poles on both sides of the path.
fn coupled(x: Symbol) -> Vec<Vec<Atom>> {
    let z = Atom::var(x);
    let one = Atom::num(1);
    vec![
        vec![
            Atom::num(300) / (Atom::num(2) - &z),
            Atom::num(7000) / (Atom::num(3) + &z),
            z.pow(3) / Atom::num(3),
        ],
        vec![
            Atom::num(-500) / (Atom::num(5) - Atom::num(2) * &z),
            one.clone() / (Atom::num(2) - &z),
            Atom::num(900),
        ],
        vec![
            (Atom::num(2) * &z - one.clone()) / Atom::num(7),
            Atom::num(1200) / ((Atom::num(2) - &z) * (Atom::num(3) + &z)),
            Atom::num(-40) / (Atom::num(3) + &z),
        ],
    ]
}

/// Transports `y(0) = (1, 2, ...)` to `end` with the default options at
/// `digits` and `guard` (on the integer residual, the arithmetic the
/// recurrence certificate exists for), from the tail and pole proposals
/// alone when `skip` is set.
fn transport(
    name: &str,
    matrix: &dyn Fn(Symbol) -> Vec<Vec<Atom>>,
    guard: u32,
    end: (i64, i64),
    skip: bool,
) -> Result<FlowResult> {
    transport_at(name, matrix, guard, None, end, skip)
}

/// [`transport`] at series order `order`, the default when `None`.
fn transport_at(
    name: &str,
    matrix: &dyn Fn(Symbol) -> Vec<Vec<Atom>>,
    guard: u32,
    order: Option<usize>,
    end: (i64, i64),
    skip: bool,
) -> Result<FlowResult> {
    let digits = 20;
    let p = Precision::decimal(digits + guard)?;
    let x = symbol!(name);
    let system = DifferentialSystem {
        variable: x,
        matrix: matrix(x),
    }
    .compile(p, &Default::default())?;
    let defaults = FlowOptions::default();
    let options = FlowOptions {
        digits,
        guard_digits: guard,
        series_order: order.unwrap_or(defaults.series_order),
        residual_arithmetic: crate::ResidualArithmetic::AdaptiveInteger,
        ..defaults
    };
    SKIP_CERTIFIED_PROPOSAL.with(|flag| flag.set(skip));
    let answer = system.transport(
        &BoundaryData {
            point: p.zero(),
            values: (0..system.dimension()).map(|i| p.i(1 + i as i64)).collect(),
        },
        &[p.scale(&p.i(end.0), 1, end.1)],
        &options,
        &RunContext::default(),
    );
    SKIP_CERTIFIED_PROPOSAL.with(|flag| flag.set(false));
    answer
}

/// The cases where an earlier model of the prediction collapsed: a value
/// scale read at the chart's center shrank the steps of growing solutions
/// (up to the step limit), and aiming the certificate's rounding part below
/// its own floor did so near the rounding floor (guard 12 and 18).
#[test]
fn predicted_steps_stay_near_the_unpredicted_proposal() -> Result<()> {
    type Case<'a> = (&'a str, &'a dyn Fn(Symbol) -> Vec<Vec<Atom>>, u32, (i64, i64), Option<i64>);
    let (pole_10, pole_300) = (pole(10), pole(300));
    let cases: [Case; 6] = [
        ("prediction_stiff::x", &pole_300, 40, (19, 10), Some(300)),
        ("prediction_coupled_40::x", &coupled, 40, (3, 2), None),
        ("prediction_coupled_60::x", &coupled, 60, (3, 2), None),
        ("prediction_pole_18::x", &pole_10, 18, (19, 10), Some(10)),
        ("prediction_pole_12::x", &pole_10, 12, (19, 10), Some(10)),
        ("prediction_coupled_12::x", &coupled, 12, (3, 2), None),
    ];
    for (name, matrix, guard, end, power) in cases {
        let unpredicted = transport(name, matrix, guard, end, true)?;
        let predicted = transport(name, matrix, guard, end, false)
            .unwrap_or_else(|error| panic!("{name}: {error}"));
        let (old, new) = (&unpredicted.diagnostics, &predicted.diagnostics);
        println!(
            "{name} g{guard}: {} charts ({} rejected) against {} ({} rejected) unpredicted",
            new.steps, new.rejected_steps, old.steps, old.rejected_steps
        );
        assert!(
            new.steps <= old.steps + old.steps / 4 + 2,
            "{name}: {} charts against {}",
            new.steps,
            old.steps
        );
        assert!(new.rejected_steps <= old.rejected_steps + new.steps / 8, "{name}");
        // Both carry the requested 20 digits, against the exact value where
        // one is known.
        let p = Precision::decimal(20 + guard)?;
        let reference = match power {
            Some(k) => vec![p.powi(&p.i(20), k)],
            None => unpredicted.values.clone(),
        };
        for (value, exact) in predicted.values.iter().zip(&reference) {
            assert!(p.close(value, exact, 20), "{name}");
        }
    }
    Ok(())
}

/// The known limit of the quarter aim on the certificate's rounding part
/// (`recurrence::ROUNDING_MARGIN_LOG2`). Within about 15 bits of the rounding
/// floor, guards of 7 digits and below under the default tolerance rule,
/// that part lies between a quarter and the whole of the budget: the
/// unshortened proposal passes its checks, and the prediction still shortens
/// it until the rounding part is under a quarter. The part shrinks linearly
/// with the step, so the charts grow by less than four times (80 against 24
/// here when written), nothing more is rejected, default options still
/// finish, and the requested digits are kept wherever the unshortened
/// proposals keep them.
#[test]
fn predicted_steps_near_the_rounding_floor_grow_by_less_than_four() -> Result<()> {
    let (name, guard, order) = ("prediction_floor::x", 6, Some(189));
    let matrix = pole(300);
    let unpredicted = transport_at(name, &matrix, guard, order, (19, 10), true)?;
    let predicted = transport_at(name, &matrix, guard, order, (19, 10), false)?;
    let (old, new) = (&unpredicted.diagnostics, &predicted.diagnostics);
    println!(
        "{name} g{guard}: {} charts ({} rejected) against {} ({} rejected) unpredicted",
        new.steps, new.rejected_steps, old.steps, old.rejected_steps
    );
    assert!(
        new.steps <= 4 * old.steps + 2,
        "{} charts against {}",
        new.steps,
        old.steps
    );
    assert!(new.rejected_steps <= old.rejected_steps + new.steps / 8);
    let p = Precision::decimal(20 + guard)?;
    let exact = p.powi(&p.i(20), 300);
    assert!(
        p.close(&predicted.values[0], &exact, 20) || !p.close(&unpredicted.values[0], &exact, 20)
    );
    Ok(())
}
