use symbolica::prelude::*;
use symbolica_amflow::*;
fn sunset() -> IntegralFamily {
    IntegralFamily {
        name: "sunset".into(),
        loops: vec!["l1".into(), "l2".into()],
        external: vec![],
        external_gram: vec![],
        propagators: vec![
            Propagator::quadratic(&[1, 0], &[], Atom::num(1), &[]).unwrap(),
            Propagator::quadratic(&[0, 1], &[], Atom::new(), &[]).unwrap(),
            Propagator::quadratic(&[1, 1], &[], Atom::new(), &[]).unwrap(),
        ],
        physical_propagators: 3,
        epsilon: symbol!("eps"),
        dimension: 4,
    }
}
#[test]
fn sunset_has_five_regions_including_alternative_routings() {
    let family = sunset();
    let regions = regions::enumerate_regions(&family, 1000).unwrap();
    assert_eq!(regions.len(), 5);
    for signature in [
        vec![false, false, false],
        vec![true, true, true],
        vec![true, true, false],
        vec![true, false, true],
        vec![false, true, true],
    ] {
        assert!(regions.iter().any(|r| r.hard_branches == signature));
    }
    let hard = regions.iter().find(|r| r.hard.iter().all(|&v| v)).unwrap();
    let expansion = regions::expand_region(
        &family,
        &Integral(vec![1, 1, 1]),
        &[true, false, false],
        hard,
        2,
    )
    .unwrap();
    assert!(
        (&expansion.eta_power - parse!("1-2*eps"))
            .together()
            .cancel()
            .is_zero()
    );
    assert!(expansion.coefficients[1].is_zero());
    assert!(!expansion.coefficients[0].is_zero());
    let soft = regions.iter().find(|r| r.hard.iter().all(|&v| !v)).unwrap();
    let expansion = regions::expand_region(
        &family,
        &Integral(vec![1, 1, 1]),
        &[true, false, false],
        soft,
        2,
    )
    .unwrap();
    assert_eq!(expansion.eta_power, Atom::num(-1));
}

/// Line momenta of the five-loop cube graph (8 cubic vertices, 12 lines,
/// all momenta distinct) in loop coordinates, from a spanning tree whose
/// five chords carry the loop momenta.
const CUBE_LINES: [[i64; 5]; 12] = [
    [-1, -1, 0, 0, -1],
    [1, 0, -1, 0, 1],
    [0, 1, 1, 0, 0],
    [-1, 0, 0, -1, -1],
    [0, -1, 0, 1, 0],
    [1, 0, 0, 0, 0],
    [0, 0, -1, 0, 1],
    [0, 0, 0, -1, -1],
    [0, 1, 0, 0, 0],
    [0, 0, 1, 0, 0],
    [0, 0, 0, 1, 0],
    [0, 0, 0, 0, 1],
];

/// A five-loop vacuum family of `lines` with unit masses, completed by
/// irreducible numerators to the 15 loop scalar products.
fn five_loop(name: &str, lines: &[[i64; 5]], numerators: &[[i64; 5]]) -> IntegralFamily {
    let quadratic = |momentum: &[i64; 5], mass: Atom| {
        Propagator::quadratic(momentum, &[], mass, &[]).unwrap()
    };
    let propagators = lines
        .iter()
        .map(|line| quadratic(line, Atom::num(1)))
        .chain(numerators.iter().map(|line| quadratic(line, Atom::new())))
        .collect::<Vec<_>>();
    assert_eq!(propagators.len(), 15);
    IntegralFamily {
        name: name.into(),
        loops: (0..5).map(|i| format!("k{i}")).collect(),
        external: vec![],
        external_gram: vec![],
        propagators,
        physical_propagators: lines.len(),
        epsilon: symbol!("eps"),
        dimension: 3,
    }
}

/// The cube graph, and the cube with one line contracted (7 vertices, one
/// of them quartic, 11 lines with distinct momenta).
fn cube_families() -> [IntegralFamily; 2] {
    [
        five_loop(
            "five_loop_cube",
            &CUBE_LINES,
            &[[1, 1, 0, 0, 0], [1, 0, 1, 0, 0], [0, 0, 1, 1, 0]],
        ),
        five_loop(
            "five_loop_cube_contracted",
            &CUBE_LINES[1..],
            &[
                [1, 1, 0, 0, 0],
                [1, 0, 1, 0, 0],
                [0, 1, 0, 0, 1],
                [0, 0, 1, 1, 0],
            ],
        ),
    ]
}

#[test]
fn five_loop_families_with_eleven_and_twelve_lines_enumerate_every_routing() {
    // C(12, 5) = 792 and C(11, 5) = 462 routings, each with 2^5 hard/soft
    // assignments: above the 10,000 candidates the solver used to allow
    // (312 routings at five loops), well inside MAX_REGION_CANDIDATES.
    assert_eq!(regions::region_candidates(12, 5), Some((792, 32, 25_344)));
    assert_eq!(regions::region_candidates(11, 5), Some((462, 32, 14_784)));
    assert_eq!(regions::region_candidates(9, 4), Some((126, 16, 2_016)));
    assert_eq!(regions::region_candidates(15, 6), Some((5_005, 64, 320_320)));
    assert_eq!(regions::region_candidates(4, 5), Some((0, 32, 0)));
    // The regions are the flats of the lines' momentum matroid: a line is
    // soft exactly when its momentum lies in the span of the soft loop
    // momenta. Their number, counted independently over all 2^12 (2^11)
    // subsets of lines, is 163 for the cube and 142 for its contraction.
    for (family, flats) in cube_families().iter().zip([163, 142]) {
        let lines = family.physical_propagators;
        let error = regions::enumerate_regions(family, 10_000).unwrap_err();
        let message = error.to_string();
        assert!(matches!(error, Error::Limit(_)), "{message}");
        assert!(
            message.contains(&format!("C({lines}, 5)")) && message.contains("MAX_REGION_CANDIDATES"),
            "{message}"
        );
        let regions =
            regions::enumerate_regions(family, regions::MAX_REGION_CANDIDATES).unwrap();
        assert_eq!(regions.len(), flats, "{}", family.name);
        let distinct = regions
            .iter()
            .map(|r| r.hard_branches.clone())
            .collect::<std::collections::BTreeSet<_>>();
        assert_eq!(distinct.len(), regions.len());
        assert!(distinct.contains(&vec![false; lines]));
        assert!(distinct.contains(&vec![true; lines]));
        for region in &regions {
            assert_eq!(region.hard_branches.len(), lines);
            assert!(!region.jacobian_determinant.is_zero());
        }
    }
}
