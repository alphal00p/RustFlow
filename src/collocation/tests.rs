//! Tests of paths through the solver that the public interface cannot force.
use super::transport::transport_with;
use super::*;
use crate::RunContext;
use symbolica::prelude::symbol;

/// `y_1' = y_2`, `y_2' = -9 y_1` with the solution `y_1 = exp(3 i x)`.
fn oscillator() -> (SampleSource, LaneBoundary) {
    let pattern = BlockPattern::new(2, vec![(0, 1), (1, 0)]).unwrap();
    let source = SampleSource::new(
        "oscillator",
        pattern,
        vec![],
        |_: &Line, _: &LaneSet, _: &Rational, bits, out: &mut SampleValues| {
            out.set_real(0, 0, &Float::with_val(bits, 1))?;
            out.set_real(1, 0, &Float::with_val(bits, -9))?;
            Ok(SampleReport::default())
        },
    );
    let lanes = LaneSet {
        parameter: symbol!("collocation_unit::eps"),
        values: vec![Rational::from(1)],
    };
    let point = ExactPoint::real([(symbol!("collocation_unit::x"), Rational::new())]);
    let values = vec![vec![
        Complex::with_val(300, 1),
        Complex::with_val(300, (0, 3)),
    ]];
    let start = LaneBoundary::supplied(&source, point, lanes, values, 60);
    (source, start)
}

#[test]
fn long_factorisation_and_binary64_factorisation_agree() {
    let (source, start) = oscillator();
    let target = ExactPoint::real([(symbol!("collocation_unit::x"), Rational::from(1))]);
    let options = CollocationOptions {
        digits: 40,
        nothing_nearer: Some(0.2),
        ..Default::default()
    };
    let plan = plan(&source, &start, &target, &options).unwrap();
    let context = RunContext::default();
    let [short, long] = [false, true].map(|long| {
        transport_with(&source, &start, &plan, &context, long, 0.0)
            .unwrap()
            .0
    });
    assert_eq!((short.report.long_blocks, long.report.long_blocks), (0, 1));
    assert!(long.report.corrections < short.report.corrections);
    // y = (exp(3 i x), 3 i exp(3 i x))
    let exact = Complex::with_val(300, (0, 3)).exp();
    for result in [short, long] {
        assert!(result.report.target_met);
        let error = modulus(&Complex::with_val(
            300,
            &result.boundary.values[0][0] - &exact,
        ));
        assert!(error <= result.boundary.errors[0][0] && error < 1e-40);
    }
}
