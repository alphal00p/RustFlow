use super::*;

#[test]
fn retained_guard_roots_detour_even_when_constant_matrix_has_no_poles() -> Result<()> {
    let variable = symbol!("retained_guard::eta");
    let eta = Atom::var(variable);
    let p = Precision::decimal(60)?;
    let mut compiled = DifferentialSystem {
        variable,
        matrix: vec![vec![Atom::new()]],
    }
    .compile(p, &Default::default())?;
    assert!(compiled.poles.is_empty());
    let imaginary = Atom::num(Complex::new(Rational::from(0), Rational::from(1)));
    let guards = crate::physical_conditions::canonical_conditions(
        &[(eta.clone().pow(2) + Atom::one()) / (&eta + imaginary)],
        &std::collections::BTreeSet::from([variable]),
    )?;
    compiled.exclude_polynomials(&guards)?;
    assert!(
        compiled
            .poles
            .iter()
            .any(|pole| p.close(pole, &p.complex(0, -1), 50))
    );
    assert!(
        compiled
            .poles
            .iter()
            .any(|pole| p.close(pole, &p.complex(0, 1), 50))
    );
    let path = compiled.plan_path(&p.complex(0, -8), &p.parse("0", "-0.125")?, 1)?;
    assert!(path.len() > 1, "retained -i must force a detour");
    assert!(path.iter().any(|point| point.re != p.real(0)));
    Ok(())
}

#[test]
fn retained_guard_survives_zero_jacobian_product_in_mobius_chart() -> Result<()> {
    let variable = symbol!("retained_map_guard::eta");
    let p = Precision::decimal(60)?;
    let mut compiled = DifferentialSystem {
        variable,
        matrix: vec![vec![Atom::new()]],
    }
    .compile(p, &Default::default())?;
    compiled.exclude_polynomials(&[Atom::var(variable) - Atom::num(2)])?;
    let coordinate = TaylorCoordinate::balanced(p, &p.zero(), &p.i(1), &compiled.poles)?;
    assert!(matches!(coordinate, TaylorCoordinate::Mobius(_)));
    // eta = 4 y/(1+y): retained eta=2 becomes y=1, while y=-1 is
    // the map's own excluded point. Multiplying the zero matrix by d eta/dy
    // must not erase either of them.
    let mapped = compiled.in_coordinate(&coordinate)?;
    assert_eq!(mapped.source.rows, vec![vec![Atom::new()]]);
    for pole in [p.i(1), p.i(-1)] {
        assert!(mapped.poles.iter().any(|found| p.close(found, &pole, 50)));
    }
    assert!(mapped.pole_polynomials.len() >= 2);
    Ok(())
}

/// Production-like transport options: native recurrence certificate,
/// predicted first proposals.
fn certified(order: usize) -> FlowOptions {
    FlowOptions {
        digits: 20,
        guard_digits: 20,
        series_order: order,
        residual_arithmetic: crate::ResidualArithmetic::AdaptiveInteger,
        max_steps: 4000,
        ..Default::default()
    }
}

/// `y' = sum_k w y/(x - a_k)` has the exact solution `prod_k (x - a_k)^w`:
/// a polynomial for `w = 1`, branch points at every `a_k` for `w = 1/2`.
fn product_system(variable: Symbol, roots: &[Atom], weight: Rational) -> DifferentialSystem {
    let x = Atom::var(variable);
    let entry = roots
        .iter()
        .fold(Atom::new(), |sum, a| sum + Atom::num(weight.clone()) / (&x - a));
    DifferentialSystem {
        variable,
        matrix: vec![vec![entry.together().cancel()]],
    }
}

fn complex_rational(p: Precision, re: (i64, i64), im: (i64, i64)) -> C {
    C::new(
        p.rational(&Rational::from(re)).re,
        p.rational(&Rational::from(im)).re,
    )
}

fn product_at(p: Precision, roots: &[C], x: &C) -> C {
    roots
        .iter()
        .fold(p.i(1), |value, a| p.mul(&value, &p.sub(x, a)))
}

#[test]
fn guard_roots_inside_a_chart_do_not_bound_its_radius() -> Result<()> {
    let variable = symbol!("guard_chart::x");
    let x = Atom::var(variable);
    let p = Precision::decimal(70)?;
    let pole = p.i(-4);
    let mut compiled = product_system(variable, &[Atom::num(-4)], Rational::from(1))
        .compile(p, &Default::default())?;
    let singular = compiled.singular_points().len();
    // The guard x = 1 lies on the path, halfway to the target.
    compiled.exclude_polynomials(&[&x - Atom::num(1)])?;
    assert_eq!(compiled.singular_points().len(), singular);
    assert_eq!(compiled.guard_roots().len(), 1);
    assert!(p.close(&compiled.guard_roots()[0], &p.i(1), 60));
    // Every consumer of all retained roots still sees the guard.
    assert!(compiled.poles.iter().any(|q| p.close(q, &p.i(1), 60)));
    let start = BoundaryData {
        point: p.zero(),
        values: vec![p.sub(&p.zero(), &pole)],
    };
    let end = p.i(2);
    let flow = compiled.transport(&start, &[end.clone()], &certified(40), &RunContext::default())?;
    assert_eq!(flow.point, end);
    assert!(p.close(&flow.values[0], &product_at(p, &[pole.clone()], &end), 50));
    // y is linear: the first chart reaches the target, half the distance to
    // the singular point, across the guard root.
    assert_eq!(flow.diagnostics.steps, 1);
    // A chart centered on the guard root is an ordinary chart.
    let on = compiled.transport(
        &BoundaryData {
            point: p.i(1),
            values: vec![p.i(5)],
        },
        &[p.i(-1)],
        &certified(40),
        &RunContext::default(),
    )?;
    assert!(p.close(&on.values[0], &p.i(3), 50));
    Ok(())
}

#[test]
fn a_singular_point_next_to_a_guard_root_still_bounds_the_chart() -> Result<()> {
    let variable = symbol!("guard_neighbour::x");
    let x = Atom::var(variable);
    let p = Precision::decimal(70)?;
    // A pole at 1 + 10^-3 i next to the guard root 1, and a guard on the pole.
    let a = Atom::num(1) + Atom::num(Complex::new(Rational::from(0), Rational::from((1, 1000))));
    let pole = complex_rational(p, (1, 1), (1, 1000));
    let system = product_system(variable, &[a.clone(), Atom::num(-3)], Rational::from((1, 2)));
    let reference = system.compile(p, &Default::default())?;
    let mut compiled = reference.clone();
    compiled.exclude_polynomials(&[&x - Atom::num(1), (&x - &a).expand()])?;
    // The guard on the pole is the pole itself: it is not repeated.
    assert_eq!(compiled.singular_points().len(), reference.singular_points().len());
    assert_eq!(compiled.guard_roots().len(), 1);
    let roots = [pole.clone(), p.i(-3)];
    // y = sqrt(prod (x - a_k)) / sqrt(prod (-a_k)): compare y^2.
    let start = BoundaryData {
        point: p.zero(),
        values: vec![p.i(1)],
    };
    let squared = |x: &C| p.div(&product_at(p, &roots, x), &product_at(p, &roots, &p.zero()));
    let end = p.scale(&p.i(9), 1, 10);
    let options = certified(48);
    let guarded = compiled.transport(&start, &[end.clone()], &options, &RunContext::default())?;
    let plain = reference.transport(&start, &[end.clone()], &options, &RunContext::default())?;
    let value = &guarded.values[0];
    // The charts are certified to 40 digits each; the requested 20 hold with room.
    assert!(
        p.close(&p.mul(value, value), &squared(&end), 30),
        "{:?} against {:?}",
        p.mul(value, value),
        squared(&end)
    );
    // The pole, not the guard, sizes every chart: the same charts as without
    // the guard, at least one per halving of the distance to the pole.
    assert_eq!(guarded.diagnostics.steps, plain.diagnostics.steps);
    assert_eq!(guarded.values, plain.values);
    assert!(guarded.diagnostics.steps >= 3);
    Ok(())
}

#[test]
fn clustered_singular_points_bound_the_chart_by_the_nearest() -> Result<()> {
    let variable = symbol!("guard_cluster::x");
    let x = Atom::var(variable);
    let p = Precision::decimal(70)?;
    let i = |re: i64, im: i64, den: i64| {
        Atom::num(Complex::new(Rational::from((re, den)), Rational::from((im, den))))
    };
    let cluster = [i(100, 1, 100), i(100, -1, 100), i(102, 0, 100), i(101, 0, 100)];
    let points = [
        complex_rational(p, (1, 1), (1, 100)),
        complex_rational(p, (1, 1), (-1, 100)),
        complex_rational(p, (102, 100), (0, 1)),
        complex_rational(p, (101, 100), (0, 1)),
    ];
    let mut compiled =
        product_system(variable, &cluster, Rational::from((1, 2))).compile(p, &Default::default())?;
    assert_eq!(compiled.singular_points().len(), 4);
    // Guards between the start and the cluster do not shorten any chart.
    compiled.exclude_polynomials(&[(&x - Atom::num(Rational::from((1, 2)))) * (&x - Atom::num(Rational::from((3, 4))))])?;
    assert_eq!(compiled.guard_roots().len(), 2);
    let start = BoundaryData {
        point: p.zero(),
        values: vec![p.i(1)],
    };
    let end = p.scale(&p.i(19), 1, 20);
    let flow = compiled.transport(&start, &[end.clone()], &certified(48), &RunContext::default())?;
    let squared = p.div(&product_at(p, &points, &end), &product_at(p, &points, &p.zero()));
    let value = &flow.values[0];
    // The charts are certified to 40 digits each; the requested 20 hold with room.
    assert!(p.close(&p.mul(value, value), &squared, 30));
    // Halving toward the nearest point of the cluster from 1 to 1/20 of it.
    assert!(flow.diagnostics.steps >= 4);
    Ok(())
}
