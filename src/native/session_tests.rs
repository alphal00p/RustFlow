use super::*;
use crate::Propagator;
use crate::reduction::{ReductionBackend, ReductionSession};
fn tadpole(name: &str, mass: Atom, epsilon: Symbol) -> IntegralFamily {
    IntegralFamily {
        name: name.into(),
        loops: vec!["k".into()],
        external: vec![],
        external_gram: vec![],
        propagators: vec![Propagator {
            constant: -mass,
            scalar_products: vec![Atom::num(1)],
        }],
        physical_propagators: 1,
        epsilon,
        dimension: 4,
    }
}
fn plain() -> RustRedBackend {
    RustRedBackend {
        bubble_subloops: false,
        parametric_rules: false,
        symmetry_rules: false,
        ..Default::default()
    }
}

fn assert_same(actual: &Reduction, expected: &Reduction) {
    assert_eq!(actual.rules, expected.rules);
    assert_eq!(actual.residuals, expected.residuals);
    // Guards are compared as ordered lists.
    assert_eq!(actual.nonzero_conditions, expected.nonzero_conditions);
}
#[test]
fn custom_printed_masses_never_share_converted_rules_or_guards() {
    // Review witness: unequal symbols with the same custom printer.
    let x = symbol!(
        "session_tests::x",
        print = |_, _, _| Some("same_mass".to_owned())
    );
    let y = symbol!(
        "session_tests::y",
        print = |_, _, _| Some("same_mass".to_owned())
    );
    let epsilon_symbol = symbol!("session_tests::tadpole_eps");
    let fx = tadpole("review_tad", Atom::var(x), epsilon_symbol);
    let fy = tadpole("review_tad", Atom::var(y), epsilon_symbol);
    assert_ne!(Atom::var(x), Atom::var(y));
    assert_eq!(format!("{fx:?}"), format!("{fy:?}"));
    let backend = plain();
    let targets = [Integral(vec![2])];
    let context = RunContext::default();
    let fresh_x = backend.reduce(&fx, &targets, &context).unwrap();
    let fresh_y = backend.reduce(&fy, &targets, &context).unwrap();
    let session = ReductionSession::new(&backend);
    assert_same(&session.reduce(&fx, &targets, &context).unwrap(), &fresh_x);
    assert_same(&session.reduce(&fy, &targets, &context).unwrap(), &fresh_y);
    assert_same(&session.reduce(&fx, &targets, &context).unwrap(), &fresh_x);
}
