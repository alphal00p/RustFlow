//! The pole depth `n` of `epsilon_fit = "narrow:n"` is a starting guess that
//! the fit verifies: a graph whose deepest pole lies below `epsilon^-n`
//! returns its correct Laurent series with the widened window reported, and
//! an `n` deeper than the graph's poles fits zeros. The record of every fit
//! names the request, the proven bound and each grid batch.
use std::collections::BTreeMap;
use symbolica::prelude::*;
use symbolica_amflow::*;

/// Three massive tadpoles on three independent loops in `d = 4 - 2 epsilon`:
/// `(Gamma(epsilon)/(1 - epsilon))^3`, an `epsilon^-3` pole and a proven
/// bound of `epsilon^-6`. The massless `(k_i - k_j)^2` complete the basis
/// of scalar products as irreducible numerators.
fn bouquet() -> IntegralFamily {
    let line = |coefficients: [i64; 3], mass: i64| {
        Propagator::quadratic(&coefficients, &[], Atom::num(mass), &[]).unwrap()
    };
    IntegralFamily {
        name: "three_tadpole_bouquet".into(),
        loops: (0..3).map(|i| format!("k{i}")).collect(),
        external: vec![],
        external_gram: vec![],
        propagators: vec![
            line([1, 0, 0], 1),
            line([0, 1, 0], 1),
            line([0, 0, 1], 1),
            line([1, -1, 0], 0),
            line([1, 0, -1], 0),
            line([0, 1, -1], 0),
        ],
        physical_propagators: 3,
        epsilon: symbol!("eps"),
        dimension: 4,
    }
}

fn fit(design: EpsilonFitDesign) -> LaurentExpansion {
    solve_integral_combinations(
        &[(
            bouquet(),
            BTreeMap::from([(Integral(vec![1, 1, 1, 0, 0, 0]), Atom::num(1))]),
        )],
        &KinematicPoint::default(),
        0,
        &FlowOptions {
            workers: 4,
            epsilon_fit: design,
            ..Default::default()
        },
        &RustRedBackend::default(),
        &RunContext::default(),
    )
    .unwrap()
}

/// `|actual - expected| <= 10^-digits max(|expected|, 1)`.
fn close(p: Precision, actual: &ComplexFloat, expected: &ComplexFloat, digits: u32) -> bool {
    let scale = p.norm(expected);
    let scale = if scale < p.real(1) { p.real(1) } else { scale };
    p.norm(&p.sub(actual, expected)) <= p.tolerance(digits) * scale
}

#[test]
fn a_pole_deeper_or_shallower_than_the_requested_depth_is_found_and_reported() {
    let p = Precision::decimal(80).unwrap();
    let gamma = ComplexFloat::new(p.real(0).euler(), p.real(0));
    // (Gamma(1 + eps)/(1 - eps))^3 = 1 + 3 (1 - gamma) eps + ...
    let leading = p.i(1);
    let next = p.scale(&p.sub(&p.i(1), &gamma), 3, 1);
    let reference = fit(EpsilonFitDesign::Wide);
    assert_eq!(reference.verified_digits, Some(20));
    let record = reference.epsilon_fit.as_ref().unwrap();
    assert_eq!(record.requested, EpsilonFitDesign::Wide);
    assert_eq!(record.pole_bound, -6);
    assert_eq!(record.requested_window, None);
    assert_eq!(record.accepted_by(), Some("wide"));
    assert!(close(p, &reference.coefficients[&-3], &leading, 20));
    assert!(close(p, &reference.coefficients[&-2], &next, 20));
    // n = 1 and n = 2 are too small, n = 3 is exact, n = 5 too large.
    for (depth, window) in [(1, (-3, 0)), (2, (-3, 0)), (3, (-3, 0)), (5, (-5, 0))] {
        let result = fit(EpsilonFitDesign::Narrow { pole_depth: depth });
        assert_eq!(result.verified_digits, Some(20), "narrow:{depth}");
        assert_eq!(result.fit_window, Some(window), "narrow:{depth}");
        for k in -6..=0 {
            assert!(
                close(p, &result.coefficients[&k], &reference.coefficients[&k], 20),
                "narrow:{depth}, epsilon^{k}"
            );
        }
        let record = result.epsilon_fit.as_ref().unwrap();
        assert_eq!(
            record.requested,
            EpsilonFitDesign::Narrow { pole_depth: depth }
        );
        assert_eq!(record.pole_bound, -6);
        assert_eq!(record.requested_window, Some((-(depth as i32), 0)));
        assert_eq!(record.accepted_by(), Some("narrow"), "{record:?}");
        let first = &record.attempts[0];
        if depth < 3 {
            // The first window missed epsilon^-3; the union fit found it.
            assert!(
                matches!(
                    first.outcome,
                    FitOutcome::Rejected {
                        relevant: Some(-3),
                        ..
                    }
                ),
                "{record:?}"
            );
        } else {
            assert_eq!(record.attempts.len(), 1, "{record:?}");
            assert_eq!(first.outcome, FitOutcome::Accepted);
        }
        let last = record.attempts.last().unwrap();
        assert!(matches!(
            last.stage,
            FitStage::Narrow { window: w, .. } if w == window
        ));
        assert_eq!(last.outcome, FitOutcome::Accepted);
        let json = record.to_json();
        assert_eq!(json["requested"], format!("narrow:{depth}"));
        assert_eq!(json["pole_bound"], -6);
        assert_eq!(json["accepted_by"], "narrow");
    }
}
