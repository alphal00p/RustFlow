//! Public Higgs+jet helpers: physical root germs, chambers, fingerprints,
//! registered roots, target validation and the form-factor projector with
//! three nonplanar boundaries. Numbers come from the supplied fixtures.
#[path = "support/higgs_jet_data.rs"]
mod higgs_jet_data;
use serde_json::Value;
use std::cmp::Ordering;
use std::collections::BTreeMap;
use symbolica_amflow::gg_hg::{
    HiggsJetChamber, HiggsJetFormFactors, HiggsJetIntegralSystem,
    NONPLANAR_MATHEMATICAL_FINGERPRINT, PLANAR_MATHEMATICAL_FINGERPRINT, PluginFamilyKind,
};
use symbolica_amflow::symbolica::prelude::*;
use symbolica_amflow::transport_cache::{
    BoundaryAccuracy, CachedBoundary, CachedPoint, EpsilonRange, PointKind, RootGerm, RootSheet,
};
use symbolica_amflow::{ComplexFloat, Error, FlowOptions, Precision, Result, RunContext};

const NAMESPACE: &str = "gg_hg_physical_test";

fn fixture(name: &str) -> Value {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("fixtures/gg-hg")
        .join(name);
    serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap()
}
fn atom(text: &str) -> Atom {
    Atom::parse(text, NAMESPACE, Default::default()).unwrap()
}
fn rational(text: &str) -> Rational {
    let value = atom(text);
    match value.as_view() {
        AtomView::Num(n) => match n.get_coeff_view().to_owned() {
            symbolica::coefficient::Coefficient::Complex(c) => c.re,
            _ => panic!("not rational: {text}"),
        },
        _ => panic!("not a number: {text}"),
    }
}
fn kind_of(family: &str) -> PluginFamilyKind {
    match family {
        "Planar_EW1" => PluginFamilyKind::Planar,
        _ => PluginFamilyKind::Nonplanar,
    }
}
fn sheet(name: &str) -> RootSheet {
    match name {
        "principal" => RootSheet::Principal,
        "opposite_principal" => RootSheet::Opposite,
        _ => panic!("unknown root germ {name}"),
    }
}
fn point(system: &HiggsJetIntegralSystem, values: [&str; 3]) -> BTreeMap<Symbol, Atom> {
    system
        .basis_map()
        .coordinates
        .into_iter()
        .zip(values.map(atom))
        .collect()
}
fn systems() -> Result<[HiggsJetIntegralSystem; 2]> {
    higgs_jet_data::install();
    Ok([
        HiggsJetIntegralSystem::load(PluginFamilyKind::Planar, NAMESPACE)?,
        HiggsJetIntegralSystem::load(PluginFamilyKind::Nonplanar, NAMESPACE)?,
    ])
}

#[test]
fn physical_root_germs_reproduce_every_recorded_germ() -> Result<()> {
    let systems = systems()?;
    let full = fixture("full-systems.json");
    let mut count = 0;
    for case in full["cases"].as_array().unwrap() {
        let kind = kind_of(case["family"].as_str().unwrap());
        let system = &systems[kind as usize];
        let recorded = case["source_root_germs"]
            .as_array()
            .unwrap()
            .iter()
            .map(|g| sheet(g.as_str().unwrap()))
            .collect::<Vec<_>>();
        for coordinates in [&case["start"], &case["destination"]] {
            let [s, t, b] = [0, 1, 2].map(|i| coordinates[i].as_str().unwrap());
            // Without a loaded system ...
            assert_eq!(
                kind.physical_root_sheets(&rational(s), &rational(t), &rational(b))?,
                recorded,
                "{}",
                case["label"]
            );
            // ... and as the RootGerm of a loaded one.
            let germ = system.physical_root_germ(&point(system, [s, t, b]))?;
            assert_eq!(
                germ,
                RootGerm {
                    sheets: system
                        .roots()
                        .iter()
                        .map(|root| root.symbol)
                        .zip(recorded.iter().copied())
                        .collect()
                }
            );
            count += 1;
        }
    }
    assert_eq!(count, 32);
    // b above 4 puts root1 = sqrt(4 - b) on the opposite sheet, and a branch
    // point of any root has no germ.
    let r = |n: i64| Rational::from(n);
    assert_eq!(
        PluginFamilyKind::Planar.physical_root_sheets(&r(10), &r(-3), &r(5))?,
        [RootSheet::Opposite, RootSheet::Opposite]
    );
    assert!(matches!(
        PluginFamilyKind::Planar.physical_root_sheets(&r(10), &r(-3), &r(4)),
        Err(Error::Unsupported(_))
    ));
    // root6^2 = 4 - b + s vanishes at s = b - 4 for the nonplanar family only.
    let b = Rational::from((13074, 5399));
    let on_root6 = &b - &r(4);
    assert!(matches!(
        PluginFamilyKind::Nonplanar.physical_root_sheets(&on_root6, &r(-86), &b),
        Err(Error::Unsupported(_))
    ));
    assert!(
        PluginFamilyKind::Planar
            .physical_root_sheets(&on_root6, &r(-86), &b)
            .is_ok()
    );
    Ok(())
}

#[test]
fn registered_roots_and_fingerprints_are_public() -> Result<()> {
    let systems = systems()?;
    for (system, pinned) in systems.iter().zip([
        PLANAR_MATHEMATICAL_FINGERPRINT,
        NONPLANAR_MATHEMATICAL_FINGERPRINT,
    ]) {
        let kind = system.basis_map().kind;
        assert_eq!(system.mathematical_fingerprint(), pinned);
        assert_eq!(kind.mathematical_fingerprint(), pinned);
        let registered = kind.registered_roots()?;
        assert_eq!(registered.len(), system.roots().len());
        for (text, root) in registered.iter().zip(system.roots()) {
            assert_eq!(atom(&text.name), Atom::var(root.symbol));
            assert!((atom(&text.radicand) - &root.radicand).expand().is_zero());
        }
    }
    assert_eq!(
        PluginFamilyKind::Nonplanar.registered_roots()?[5].radicand,
        "4 - b + s"
    );
    // The authenticated data themselves are readable.
    let text = symbolica_amflow::gg_hg::data::get("integral-systems.json")?;
    assert!(text.contains("higgs-jet-integral-systems-v1"));
    Ok(())
}

#[test]
fn chambers_separate_the_nonplanar_branch_surfaces_that_block_straight_paths() -> Result<()> {
    let [planar, nonplanar] = systems()?;
    let b = "13074/5399";
    // Crossing (u, t, b) of physical points with |u| above and below
    // 4 mV^2 - mH^2 = 4 - b, which is about 1.58 here.
    let far = ["-67", "-86", b];
    let near = ["-1", "-152", b];
    let planar_far = planar.chamber(&point(&planar, far))?;
    assert_eq!(planar_far, planar.chamber(&point(&planar, near))?);
    assert_eq!(planar_far.four_minus_b_plus_s, None);
    assert_eq!(planar_far.s_minus_b, None);
    let nonplanar_far = nonplanar.chamber(&point(&nonplanar, far))?;
    let nonplanar_near = nonplanar.chamber(&point(&nonplanar, near))?;
    assert_ne!(nonplanar_far, nonplanar_near);
    assert_eq!(nonplanar_far.four_minus_b_plus_s, Some(Ordering::Less));
    assert_eq!(nonplanar_near.four_minus_b_plus_s, Some(Ordering::Greater));
    assert_eq!(nonplanar_far.s_minus_b, Some(Ordering::Less));
    assert_eq!(
        (
            nonplanar_far.s,
            nonplanar_far.t,
            nonplanar_far.u,
            nonplanar_far.b,
            nonplanar_far.four_minus_b
        ),
        (
            Ordering::Less,
            Ordering::Less,
            Ordering::Greater,
            Ordering::Greater,
            Ordering::Greater
        )
    );
    assert_eq!(
        HiggsJetChamber::of(
            PluginFamilyKind::Nonplanar,
            &Rational::from(-67),
            &Rational::from(-86),
            &Rational::from((13074, 5399))
        )?,
        nonplanar_far
    );
    // Points on a separating surface have no chamber.
    assert!(matches!(
        nonplanar.chamber(&point(&nonplanar, ["13074/5399 - 4", "-86", b])),
        Err(Error::Unsupported(_))
    ));
    assert!(matches!(
        planar.chamber(&point(&planar, ["156", "0", b])),
        Err(Error::Unsupported(_))
    ));
    // Equal chambers are necessary: a straight path between the two
    // nonplanar points crosses 4 - b + s = 0, and one from s < b to s > b
    // (with every other sign equal) crosses the branch surface s = b of root5.
    let flow = nonplanar.transport();
    let p = Precision::decimal(40)?;
    let source = |coordinates: [&str; 3]| -> Result<CachedBoundary> {
        let at = point(&nonplanar, coordinates);
        let germ = nonplanar.physical_root_germ(&at)?;
        Ok(CachedBoundary {
            identity: flow.identity().clone(),
            point: CachedPoint::Exact(at).with_root_germ(germ)?,
            kind: PointKind::Physical,
            range: EpsilonRange::new(0, 4)?,
            coefficients: vec![vec![p.zero(); 61]; 5],
            accuracy: BoundaryAccuracy::supplied(
                30,
                p.bits,
                vec![vec![p.real(0); 61]; 5],
                "structural test boundary; values irrelevant",
            )?,
        })
    };
    let options = FlowOptions {
        digits: 16,
        guard_digits: 4,
        ..Default::default()
    };
    let attempt = |from: [&str; 3], to: [&str; 3]| -> Result<()> {
        let target = point(&nonplanar, to);
        let germ = nonplanar.physical_root_germ(&target)?;
        flow.transport_from(
            &source(from)?,
            &target,
            Some(&germ),
            EpsilonRange::new(0, 4)?,
            &options,
            &RunContext::default(),
        )
        .map(|_| ())
    };
    assert!(matches!(attempt(far, near), Err(Error::Unsupported(_))));
    let below = ["2", "-2", b];
    let above = ["3", "-2", b];
    let below_chamber = nonplanar.chamber(&point(&nonplanar, below))?;
    let above_chamber = nonplanar.chamber(&point(&nonplanar, above))?;
    assert_eq!(below_chamber.s_minus_b, Some(Ordering::Less));
    assert_eq!(above_chamber.s_minus_b, Some(Ordering::Greater));
    assert_eq!(
        (below_chamber.s, below_chamber.t, below_chamber.u),
        (above_chamber.s, above_chamber.t, above_chamber.u)
    );
    assert!(matches!(attempt(below, above), Err(Error::Unsupported(_))));
    Ok(())
}

#[test]
fn targets_are_validated_before_transport() -> Result<()> {
    let [planar, _] = systems()?;
    let identity = planar.transport().identity();
    let good = point(&planar, ["156", "-86", "13074/5399"]);
    let germ = planar.physical_root_germ(&good)?;
    identity.validate_point(&CachedPoint::Exact(good.clone()).with_root_germ(germ.clone())?)?;
    // A root system needs an explicit germ ...
    assert!(
        identity
            .validate_point(&CachedPoint::Exact(good.clone()))
            .is_err()
    );
    // ... that names exactly the registered roots.
    let partial = RootGerm {
        sheets: germ.sheets.iter().take(1).map(|(&k, &v)| (k, v)).collect(),
    };
    assert!(
        CachedPoint::Exact(good.clone())
            .with_root_germ(partial)
            .and_then(|p| identity.validate_point(&p))
            .is_err()
    );
    // A branch point of root1 = sqrt(4 - b) is no target.
    let branch = point(&planar, ["156", "-86", "4"]);
    let principal = RootGerm {
        sheets: germ
            .sheets
            .keys()
            .map(|&k| (k, RootSheet::Principal))
            .collect(),
    };
    assert!(
        identity
            .validate_point(&CachedPoint::Exact(branch).with_root_germ(principal.clone())?)
            .is_err()
    );
    // Neither are coordinates of another system: a missing coordinate that a
    // radicand depends on is reported as such, not as a radicand that is not
    // a constant.
    let mut foreign = good.clone();
    let b = planar.basis_map().coordinates[2];
    foreign.remove(&b);
    assert!(matches!(
        identity.validate_point(&CachedPoint::Exact(foreign).with_root_germ(principal.clone())?),
        Err(Error::InvalidInput(message)) if message.contains("coordinates do not match")
    ));
    // The same values in the symbols of another namespace.
    let other = HiggsJetIntegralSystem::load(PluginFamilyKind::Planar, "gg_hg_physical_other")?;
    let elsewhere = point(&other, ["156", "-86", "13074/5399"]);
    assert!(matches!(
        identity.validate_point(&CachedPoint::Exact(elsewhere).with_root_germ(principal.clone())?),
        Err(Error::InvalidInput(message)) if message.contains("coordinates do not match")
    ));
    // A zero of a nonzero condition that is no branch point: s = 0 is a
    // letter, not a radicand, of the planar family.
    let letter = point(&planar, ["0", "-86", "13074/5399"]);
    let letter_germ = planar.physical_root_germ(&letter)?;
    assert!(
        identity
            .validate_point(&CachedPoint::Exact(letter).with_root_germ(letter_germ)?)
            .is_err()
    );
    // A branch point of a nonlinear radicand: root8 vanishes at
    // (s, t, b) = (1, 8, 3).
    let [_, nonplanar] = systems()?;
    let r = |n: i64| Rational::from(n);
    assert!(matches!(
        PluginFamilyKind::Nonplanar.physical_root_sheets(&r(1), &r(8), &r(3)),
        Err(Error::Unsupported(message)) if message.contains("root8")
    ));
    let nonlinear = point(&nonplanar, ["1", "8", "3"]);
    assert!(matches!(
        nonplanar.physical_root_germ(&nonlinear),
        Err(Error::Unsupported(_))
    ));
    let principal_nonplanar = RootGerm {
        sheets: nonplanar
            .roots()
            .iter()
            .map(|root| (root.symbol, RootSheet::Principal))
            .collect(),
    };
    assert!(
        nonplanar
            .transport()
            .identity()
            .validate_point(&CachedPoint::Exact(nonlinear).with_root_germ(principal_nonplanar)?)
            .is_err()
    );
    Ok(())
}

#[test]
fn form_factors_accept_three_nonplanar_boundaries_and_reuse_loaded_systems() -> Result<()> {
    let [planar, nonplanar] = systems()?;
    let projector = HiggsJetFormFactors::from_systems(&planar, &nonplanar, NAMESPACE)?;
    assert!(!projector.uses_first_nonplanar_crossing());
    assert!(matches!(
        HiggsJetFormFactors::from_systems(&nonplanar, &planar, NAMESPACE),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        HiggsJetFormFactors::from_systems(&planar, &nonplanar, "another_namespace"),
        Err(Error::InvalidInput(_))
    ));
    // The original solver's end points at the four crossings of the W point,
    // with the identities of the loaded systems.
    let full = fixture("full-systems.json");
    let p = Precision::decimal(140)?;
    let boundary = |case: &Value| -> Result<CachedBoundary> {
        let kind = kind_of(case["family"].as_str().unwrap());
        let system = [&planar, &nonplanar][kind as usize];
        let [s, t, b] = [0, 1, 2].map(|i| case["destination"][i].as_str().unwrap());
        let at = point(system, [s, t, b]);
        let germ = system.physical_root_germ(&at)?;
        let values = case["reference_values"]
            .as_array()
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
                    .collect::<Result<Vec<ComplexFloat>>>()
            })
            .collect::<Result<Vec<_>>>()?;
        // The recorded end-point error is below 10^-26; 10^-25 bounds it.
        let errors = values
            .iter()
            .map(|row| row.iter().map(|_| p.tolerance(25)).collect())
            .collect();
        Ok(CachedBoundary {
            identity: system.transport().identity().clone(),
            point: CachedPoint::Exact(at).with_root_germ(germ)?,
            kind: PointKind::Physical,
            range: EpsilonRange::new(0, 4)?,
            coefficients: values,
            accuracy: BoundaryAccuracy::supplied(
                24,
                p.bits,
                errors,
                "original solver end point, recorded error rounded up",
            )?,
        })
    };
    let slice = |family: &str| -> Result<Vec<CachedBoundary>> {
        (1..=4)
            .map(|permutation| {
                let case = full["cases"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .find(|c| {
                        c["mass"] == "W" && c["family"] == family && c["permutation"] == permutation
                    })
                    .unwrap();
                boundary(case)
            })
            .collect()
    };
    let planar_boundaries = slice("Planar_EW1")?;
    let nonplanar_boundaries = slice("NP_EW1")?;
    let projections = fixture("projections.json");
    let w = projections["form_factors"]
        .as_array()
        .unwrap()
        .iter()
        .find(|m| m["mass"] == "W")
        .unwrap();
    let [s, t, b] = [0, 1, 2].map(|i| atom(w["point"][i].as_str().unwrap()));
    let evaluate = |nonplanar: &[CachedBoundary]| {
        projector.evaluate(
            &s,
            &t,
            &b,
            &Atom::num(1),
            &planar_boundaries,
            nonplanar,
            Precision::decimal(60).unwrap(),
        )
    };
    let all = evaluate(&nonplanar_boundaries)?;
    let three = evaluate(&nonplanar_boundaries[1..])?;
    // The first nonplanar crossing has no weight: identical results.
    assert_eq!(all.values, three.values);
    assert_eq!(all.absolute_errors, three.absolute_errors);
    assert_eq!(all.verified_relative_digits, three.verified_relative_digits);
    // Against the exact projections of the same end points, normalized by
    // -1/(4 pi)^4 in units mV^2 = 1.
    let q = Precision::decimal(60)?;
    let pi = ComplexFloat::new(q.real(0).pi(), q.real(0));
    let normalization = q.div(&q.i(-1), &q.powi(&q.scale(&pi, 4, 1), 4));
    for (index, row) in w["form_factors"].as_array().unwrap().iter().enumerate() {
        let limit = &row["original_exact_i0_limit"];
        let expected = q.mul(
            &normalization,
            &q.parse(
                limit["real"].as_str().unwrap(),
                limit["imaginary"].as_str().unwrap(),
            )?,
        );
        let difference = q.norm(&q.sub(&three.values[index], &expected));
        assert!(
            difference <= three.absolute_errors[index],
            "F{}: {} vs {expected}, error {}",
            index + 1,
            three.values[index],
            three.absolute_errors[index]
        );
        assert!(three.verified_relative_digits[index].unwrap() >= 19);
    }
    // Three planar boundaries, or two nonplanar ones, are refused.
    assert!(matches!(
        projector.evaluate(
            &s,
            &t,
            &b,
            &Atom::num(1),
            &planar_boundaries[1..],
            &nonplanar_boundaries,
            Precision::decimal(60)?,
        ),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        evaluate(&nonplanar_boundaries[2..]),
        Err(Error::InvalidInput(_))
    ));
    // The first three nonplanar crossings are not the three that carry
    // weight.
    assert!(matches!(
        evaluate(&nonplanar_boundaries[..3]),
        Err(Error::InvalidInput(_))
    ));
    // Boundaries in the wrong crossing order are refused as well.
    let mut swapped = nonplanar_boundaries[1..].to_vec();
    swapped.swap(0, 1);
    assert!(matches!(evaluate(&swapped), Err(Error::InvalidInput(_))));
    Ok(())
}
