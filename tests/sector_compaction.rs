//! Sector compaction against the full family: same values, fewer products.
use symbolica::prelude::*;
use symbolica_amflow::*;

/// Massless triangle l, l+p1, l+p1+p2 with p1^2 = p2^2 = 0 and Euclidean
/// (p1+p2)^2 = 2 p1.p2 = -30.
fn triangle() -> IntegralFamily {
    let gram = vec![
        vec![Atom::new(), Atom::num(-15)],
        vec![Atom::num(-15), Atom::new()],
    ];
    IntegralFamily {
        name: "compaction_triangle".into(),
        loops: vec!["l".into()],
        external: vec!["p1".into(), "p2".into()],
        propagators: [[0, 0], [1, 0], [1, 1]]
            .iter()
            .map(|external| Propagator::quadratic(&[1], external, Atom::new(), &gram).unwrap())
            .collect(),
        external_gram: gram,
        physical_propagators: 3,
        epsilon: symbol!("compaction_eps"),
        dimension: 4,
    }
}

#[test]
fn compacted_bubble_agrees_with_the_full_family_to_all_target_digits() {
    let family = triangle();
    let targets = [Integral(vec![1, 0, 1]), Integral(vec![2, 0, 1])];
    let compaction = SectorCompaction::new(&family, &targets).unwrap();
    assert!(compaction.is_smaller());
    assert_eq!(compaction.slots, vec![0, 2]);
    assert_eq!(compaction.family.external.len(), 1);
    assert_eq!(compaction.family.propagators.len(), 2);
    let options = FlowOptions::default();
    let backend = RustRedBackend::default();
    let context = RunContext::default();
    let point = KinematicPoint::default();
    let started = std::time::Instant::now();
    let full = solve_integrals(&family, &targets, &point, 0, &options, &backend, &context).unwrap();
    eprintln!("full: {:.2} s", started.elapsed().as_secs_f64());
    let started = std::time::Instant::now();
    let compact =
        solve_integrals_compacted(&family, &targets, &point, 0, &options, &backend, &context)
            .unwrap();
    eprintln!("compact: {:.2} s", started.elapsed().as_secs_f64());
    let p = Precision::decimal(60).unwrap();
    for (a, b) in full.iter().zip(&compact) {
        assert_eq!(a.verified_digits, Some(options.digits));
        assert_eq!(b.verified_digits, Some(options.digits));
        assert_eq!(
            a.coefficients.keys().collect::<Vec<_>>(),
            b.coefficients.keys().collect::<Vec<_>>()
        );
        for (order, value) in &a.coefficients {
            assert!(
                p.close(value, &b.coefficients[order], options.digits),
                "order {order}: full {value}, compact {}",
                b.coefficients[order]
            );
        }
    }
    // Explicit deformations name full-family slots; a dropped slot is refused.
    let dropped = FlowOptions {
        mass_mode: MassMode::Propagators(vec![1]),
        ..FlowOptions::default()
    };
    let error =
        solve_integrals_compacted(&family, &targets, &point, 0, &dropped, &backend, &context)
            .unwrap_err();
    assert!(
        error
            .to_string()
            .contains("not part of the compacted sector"),
        "{error}"
    );
}

#[test]
fn corrupted_propagator_slots_are_rejected_before_evaluation() {
    let family = triangle();
    let targets = [Integral(vec![1, 0, 1])];
    let mut compaction = SectorCompaction::new(&family, &targets).unwrap();
    compaction.verify(&family).unwrap();
    // The compact line of slot 2 rerouted to slot 1 (l + p1).
    compaction.slots = vec![0, 1];
    assert!(compaction.verify(&family).is_err());
    // A target on the dropped slot cannot be mapped.
    let compaction = SectorCompaction::new(&family, &targets).unwrap();
    assert!(compaction.to_compact(&Integral(vec![1, 1, 1])).is_err());
}
