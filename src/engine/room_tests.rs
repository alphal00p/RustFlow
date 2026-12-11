//! The infinity-match room of an ordinary flow, end to end: test hooks and
//! tests. Only the nearer candidates move; a flow whose moved candidates are
//! all rejected transports from its own outer start, exactly as without them.
use super::*;
use std::cell::Cell;

thread_local! {
    /// Plan the nearer candidates from the outer start alone.
    pub(super) static NO_ROOM: Cell<bool> = const { Cell::new(false) };
    /// Reject every checked nearer candidate.
    pub(super) static REJECT_NEARER: Cell<bool> = const { Cell::new(false) };
    /// Set-ups on this thread whose candidates were planned from a farther
    /// start.
    pub(super) static ROOM_MOVES: Cell<usize> = const { Cell::new(0) };
}

fn sunset() -> IntegralFamily {
    IntegralFamily {
        name: "room_sunset".into(),
        loops: vec!["l1".into(), "l2".into()],
        external: vec![],
        external_gram: vec![],
        propagators: vec![
            crate::Propagator::quadratic(&[1, 0], &[], Atom::num(3), &[]).unwrap(),
            crate::Propagator::quadratic(&[0, 1], &[], Atom::new(), &[]).unwrap(),
            crate::Propagator::quadratic(&[1, 1], &[], Atom::new(), &[]).unwrap(),
        ],
        physical_propagators: 3,
        epsilon: symbol!("room_sunset::eps"),
        dimension: 4,
    }
}

/// Runs `f` with the room and rejection hooks set on this thread and
/// returns its result with the number of moved set-ups.
fn hooked<T>(no_room: bool, reject: bool, f: impl FnOnce() -> T) -> (T, usize) {
    NO_ROOM.with(|v| v.set(no_room));
    REJECT_NEARER.with(|v| v.set(reject));
    let before = ROOM_MOVES.with(Cell::get);
    let result = f();
    let moves = ROOM_MOVES.with(Cell::get) - before;
    NO_ROOM.with(|v| v.set(false));
    REJECT_NEARER.with(|v| v.set(false));
    (result, moves)
}

#[test]
fn a_rejected_room_match_transports_from_the_unmoved_start() -> Result<()> {
    let eps = Rational::from((1, 10));
    let p = Precision::decimal(60)?;
    let options = FlowOptions {
        mass_mode: MassMode::Propagators(vec![0]),
        ..Default::default()
    };
    let backend = crate::RustRedBackend::default();
    let context = RunContext::default();
    let mut flow = PreparedFlow::new(
        &sunset(),
        &[Integral(vec![1, 1, 1])],
        &KinematicPoint::default(),
        &backend,
        &options,
        &context,
    )?;
    // A nonzero condition at 32 outer source radii puts the outer start at
    // 256 of them: inside the room window for every matching ratio up to
    // 128, and without any candidate, which needs more than 512.
    let parameters = ahash::HashMap::from_iter([(Atom::var(flow.family.epsilon), p.rational(&eps))]);
    let compiled = flow.system.compile(p, &parameters)?;
    let outer_source = compiled
        .poles
        .iter()
        .map(|x| p.norm(x).to_f64())
        .fold(1.0, f64::max);
    let guard = (32.0 * outer_source).ceil() as i64;
    flow.reduced
        .nonzero_conditions
        .push(Atom::var(flow.system.variable) - Atom::num(guard));
    let reference = crate::vacuum::single_mass_sunset(
        [1, 1, 1],
        &p.i(3),
        &(Rational::from(4) - Rational::from(2) * &eps),
        p,
    )?;
    let evaluate = || {
        let provider = crate::recursive::RecursiveBoundary::new(&backend, &options, &context);
        flow.evaluate(&eps, &options, &provider, &context)
    };
    let (unmoved, moves) = hooked(true, false, evaluate);
    let unmoved = unmoved?;
    assert_eq!(moves, 0);
    assert!(p.close(&unmoved[0], &reference, 20));
    // Every moved candidate rejected: the unmoved transport, bit for bit.
    let (rejected, moves) = hooked(false, true, evaluate);
    assert_eq!(moves, 1);
    assert_eq!(rejected?, unmoved);
    // An accepted moved candidate: the same value to the requested digits.
    let (matched, moves) = hooked(false, false, evaluate);
    assert_eq!(moves, 1);
    let matched = matched?;
    assert_ne!(matched, unmoved);
    assert!(p.close(&matched[0], &unmoved[0], 20));
    assert!(p.close(&matched[0], &reference, 20));
    Ok(())
}
