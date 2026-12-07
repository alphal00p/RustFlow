use symbolica::prelude::*;
use symbolica_amflow::*;

fn bubble() -> IntegralFamily {
    IntegralFamily {
        name: "massless_bubble".into(),
        loops: vec!["l".into()],
        external: vec!["p".into()],
        external_gram: vec![vec![Atom::num(1)]],
        propagators: vec![
            Propagator {
                constant: Atom::new(),
                scalar_products: vec![Atom::num(1), Atom::new()],
            },
            Propagator {
                constant: Atom::num(1),
                scalar_products: vec![Atom::num(1), Atom::num(2)],
            },
        ],
        physical_propagators: 2,
        epsilon: symbol!("eps"),
        dimension: 4,
    }
}

#[test]
fn bubble_automatic_flow_matches_gamma_formula() {
    let options = FlowOptions::default();
    let context = RunContext::default();
    let prepared = PreparedFlow::new(
        &bubble(),
        &[Integral(vec![1, 1])],
        &KinematicPoint::default(),
        &RustRedBackend::default(),
        &options,
        &context,
    )
    .unwrap();
    let eps = Rational::from((1, 10));
    let answer = prepared
        .evaluate(&eps, &options, &boundary::OneLoopBoundary, &context)
        .unwrap();
    let p = Precision::decimal(60).unwrap();
    let gamma = |q: Rational| p.gamma_real(&p.rational(&q).re).unwrap();
    let g = p.div(
        &p.mul(
            &gamma(eps.clone()),
            &p.powi(&gamma(Rational::from(1) - &eps), 2),
        ),
        &gamma(Rational::from(2) - &eps * &Rational::from(2)),
    );
    let phase = p.exp(&p.mul(
        &p.complex(0, 1),
        &p.mul(
            &p.rational(&eps),
            &ComplexFloat::new(p.real(1).pi(), p.real(0)),
        ),
    ));
    let expected = p.mul(&g, &phase);
    assert!(
        p.close(&answer[0], &expected, 20),
        "{} != {expected}",
        answer[0]
    );
}

#[test]
fn laurent_fit_exact_polynomial() {
    let p = Precision::decimal(70).unwrap();
    let samples = epsilon::epsilon_samples(8, 100).unwrap();
    let values = samples
        .iter()
        .map(|eps| {
            let e = p.rational(eps);
            p.add(
                &p.scale(&p.powi(&e, -2), 7, 3),
                &p.add(
                    &p.scale(&p.powi(&e, -1), -5, 1),
                    &p.add(&p.i(11), &p.scale(&e, 13, 2)),
                ),
            )
        })
        .collect::<Vec<_>>();
    let fit = fit_epsilon(&samples, &values, -2, 1, p).unwrap();
    assert!(p.close(&fit.coefficients[&-2], &p.scale(&p.i(1), 7, 3), 50));
    assert!(p.close(&fit.coefficients[&-1], &p.i(-5), 50));
    assert!(p.close(&fit.coefficients[&0], &p.i(11), 50));
    assert!(p.close(&fit.coefficients[&1], &p.scale(&p.i(1), 13, 2), 50));
    assert_eq!(fit.verified_digits, None);
}

#[test]
fn ft_and_retained_targets_agree_with_amf_for_euclidean_massive_bubbles() {
    let mut family = bubble();
    family.external_gram[0][0] = Atom::num(-2);
    family.propagators[0].constant = Atom::num(-1);
    family.propagators[1].constant = Atom::num(-5); // (l+p)^2 - 3
    let target = Integral(vec![1, 1]);
    let eps = Rational::from((1, 10));
    let p = Precision::decimal(60).unwrap();
    let context = RunContext::default();
    let backend = RustRedBackend::default();
    let options = FlowOptions::default();
    let ft = ft::evaluate_bubble(&family, &target, &eps, &options, &context).unwrap();
    for skip_reduction in [false, true] {
        let options = FlowOptions {
            skip_reduction,
            ..options.clone()
        };
        let prepared = PreparedFlow::new(
            &family,
            std::slice::from_ref(&target),
            &KinematicPoint::default(),
            &backend,
            &options,
            &context,
        )
        .unwrap();
        let amf = prepared
            .evaluate(&eps, &options, &boundary::OneLoopBoundary, &context)
            .unwrap();
        assert!(p.close(&ft, &amf[0], 20), "FT {ft}, AMF {}", amf[0]);
    }
}

#[test]
fn massless_bubble_laurent_twenty_digits() {
    let options = FlowOptions::default();
    let values = solve_integrals(
        &bubble(),
        &[Integral(vec![1, 1])],
        &KinematicPoint::default(),
        0,
        &options,
        &RustRedBackend::default(),
        &RunContext::default(),
    )
    .unwrap();
    let p = Precision::decimal(60).unwrap();
    let result = &values[0];
    assert_eq!(result.verified_digits, Some(20));
    assert!(p.close(&result.coefficients[&-2], &p.zero(), 20));
    assert!(p.close(&result.coefficients[&-1], &p.i(1), 20));
    let expected = p
        .parse(
            "1.4227843350984671393934879099175975689578406640600764",
            "3.1415926535897932384626433832795028841971693993751058",
        )
        .unwrap();
    assert!(p.close(&result.coefficients[&0], &expected, 20));
}

#[test]
fn exact_complex_tadpole_and_opposite_prescription() {
    let p = Precision::decimal(60).unwrap();
    let backend = RustRedBackend::default();
    let context = RunContext::default();
    let family = IntegralFamily {
        name: "complex_tadpole".into(),
        loops: vec!["l".into()],
        external: vec![],
        external_gram: vec![],
        propagators: vec![Propagator {
            constant: Atom::num(symbolica::domains::float::Complex::new(
                Rational::from(-2),
                Rational::from(1),
            )),
            scalar_products: vec![Atom::num(1)],
        }],
        physical_propagators: 1,
        epsilon: symbol!("complex_eps"),
        dimension: 4,
    };
    let options = FlowOptions::default();
    let eps = Rational::from((1, 10));
    let prepared = PreparedFlow::new(
        &family,
        &[Integral(vec![1])],
        &KinematicPoint::default(),
        &backend,
        &options,
        &context,
    )
    .unwrap();
    let value = prepared
        .evaluate(&eps, &options, &boundary::OneLoopBoundary, &context)
        .unwrap();
    let expected = vacuum::tadpole(1, &p.complex(2, -1), &Rational::from((19, 5)), p).unwrap();
    assert!(
        p.close(&value[0], &expected, 20),
        "{} != {expected}",
        value[0]
    );
    let family = bubble();
    let prepared = PreparedFlow::new(
        &family,
        &[Integral(vec![1, 1])],
        &KinematicPoint::default(),
        &backend,
        &options,
        &context,
    )
    .unwrap();
    let plus = prepared
        .evaluate(&eps, &options, &boundary::OneLoopBoundary, &context)
        .unwrap();
    let minus = prepared
        .evaluate(
            &eps,
            &FlowOptions {
                prescription: Prescription::MinusI0,
                ..options
            },
            &boundary::OneLoopBoundary,
            &context,
        )
        .unwrap();
    assert!(p.close(
        &plus[0],
        &ComplexFloat::new(minus[0].re.clone(), -minus[0].im.clone()),
        20
    ));
}

#[test]
fn physical_massless_triangle_matches_independent_gamma_formula() {
    let gram = vec![
        vec![Atom::new(), Atom::num(15)],
        vec![Atom::num(15), Atom::new()],
    ];
    let family = IntegralFamily {
        name: "physical_triangle".into(),
        loops: vec!["l".into()],
        external: vec!["p1".into(), "p2".into()],
        external_gram: gram.clone(),
        propagators: [[0, 0], [1, 0], [1, 1]]
            .iter()
            .map(|external| Propagator::quadratic(&[1], external, Atom::new(), &gram).unwrap())
            .collect(),
        physical_propagators: 3,
        epsilon: symbol!("triangle_eps"),
        dimension: 4,
    };
    let backend = RustRedBackend::default();
    let context = RunContext::default();
    let options = FlowOptions::default();
    let flow = PreparedFlow::new(
        &family,
        &[Integral(vec![1, 1, 1])],
        &KinematicPoint::default(),
        &backend,
        &options,
        &context,
    )
    .unwrap();
    let boundary = recursive::RecursiveBoundary::new(&backend, &options, &context);
    let p = Precision::decimal(60).unwrap();
    let eps = Rational::from((1, 10));
    let value = flow.evaluate(&eps, &options, &boundary, &context).unwrap();
    let gamma = |n, d| {
        p.gamma_real(&p.rational(&Rational::from((n, d))).re)
            .unwrap()
    };
    let prefactor = p.div(
        &p.mul(&gamma(11, 10), &p.powi(&gamma(-1, 10), 2)),
        &gamma(4, 5),
    );
    let pi = ComplexFloat::new(p.real(1).pi(), p.real(0));
    let expected = p.mul(
        &p.mul(
            &prefactor,
            &p.pow(&p.i(30), &p.rational(&Rational::from((-11, 10)))),
        ),
        &p.exp(&p.mul(&p.complex(0, 1), &p.scale(&pi, 1, 10))),
    );
    assert!(
        p.close(&value[0], &expected, 20),
        "{} != {expected}",
        value[0]
    );
}

#[test]
fn alternative_mass_placements_agree_for_euclidean_bubble() {
    let mut family = bubble();
    family.external_gram[0][0] = Atom::num(-2);
    family.propagators[0].constant = Atom::num(-1);
    family.propagators[1].constant = Atom::num(-5);
    let target = Integral(vec![1, 1]);
    let epsilon = Rational::from((1, 10));
    let precision = Precision::decimal(60).unwrap();
    let context = RunContext::default();
    let backend = RustRedBackend::default();
    let expected = ft::evaluate_bubble(
        &family,
        &target,
        &epsilon,
        &FlowOptions::default(),
        &context,
    )
    .unwrap();
    for mass_mode in [
        MassMode::Mass,
        MassMode::Propagator,
        MassMode::Branch,
        MassMode::Loop,
    ] {
        let options = FlowOptions {
            mass_mode,
            ..Default::default()
        };
        let prepared = PreparedFlow::new(
            &family,
            std::slice::from_ref(&target),
            &KinematicPoint::default(),
            &backend,
            &options,
            &context,
        )
        .unwrap();
        let boundary = recursive::RecursiveBoundary::new(&backend, &options, &context);
        let actual = prepared
            .evaluate(&epsilon, &options, &boundary, &context)
            .unwrap();
        assert!(
            precision.close(&actual[0], &expected, 20),
            "{:?}: {} != {expected}",
            options.mass_mode,
            actual[0]
        );
    }
}

#[test]
fn incomparable_top_sectors_keep_their_independent_normalizations() {
    let mut family = bubble();
    family.external_gram[0][0] = Atom::num(-2);
    family.propagators[0].constant = Atom::num(-1);
    family.propagators[1].constant = Atom::num(-5);
    let targets = [Integral(vec![1, 0]), Integral(vec![0, 1])];
    let options = FlowOptions::default();
    let context = RunContext::default();
    let backend = RustRedBackend::default();
    let epsilon = Rational::from((1, 10));
    let precision = Precision::decimal(60).unwrap();
    let prepared = PreparedFlow::new(
        &family,
        &targets,
        &KinematicPoint::default(),
        &backend,
        &options,
        &context,
    )
    .unwrap();
    assert_eq!(prepared.reduced.basis.len(), 2);
    let boundary = recursive::RecursiveBoundary::new(&backend, &options, &context);
    let actual = prepared
        .evaluate(&epsilon, &options, &boundary, &context)
        .unwrap();
    for (value, mass_squared) in actual.iter().zip([1, 3]) {
        let expected = vacuum::tadpole(
            1,
            &precision.i(mass_squared),
            &Rational::from((19, 5)),
            precision,
        )
        .unwrap();
        assert!(precision.close(value, &expected, 20));
    }
}

#[test]
fn massive_bubble_above_threshold_has_the_physical_discontinuity() {
    let mut family = bubble();
    family.external_gram[0][0] = Atom::num(5);
    family.propagators[0].constant = Atom::num(-1);
    family.propagators[1].constant = Atom::num(4);
    let values = solve_integrals(
        &family,
        &[Integral(vec![1, 1])],
        &KinematicPoint::default(),
        0,
        &FlowOptions::default(),
        &RustRedBackend::default(),
        &RunContext::default(),
    )
    .unwrap();
    let value = &values[0];
    assert_eq!(value.verified_digits, Some(20));
    let p = Precision::decimal(70).unwrap();
    let beta = p.pow(
        &p.scale(&p.i(1), 1, 5),
        &p.rational(&Rational::from((1, 2))),
    );
    // Gamma(eps) integral_0^1 (1-5*x*(1-x)-i0)^(-eps) dx:
    // finite part = 2-gamma_E-beta*log((1+beta)/(1-beta))+i*pi*beta.
    let base = p
        .parse(
            "1.4227843350984671393934879099175975689578406640600764011942327651",
            "0",
        )
        .unwrap();
    let ratio = p.div(&p.add(&p.i(1), &beta), &p.sub(&p.i(1), &beta));
    let expected = p.add(
        &p.sub(&base, &p.mul(&beta, &p.log(&ratio))),
        &p.mul(&beta, &ComplexFloat::new(p.real(0), p.real(1).pi())),
    );
    assert!(p.close(&value.coefficients[&-2], &p.zero(), 20));
    assert!(p.close(&value.coefficients[&-1], &p.i(1), 20));
    assert!(
        p.close(&value.coefficients[&0], &expected, 20),
        "{} != {expected}",
        value.coefficients[&0]
    );
}

/// A one-loop boundary that, like a recursive region solve, reports which
/// working precision it needs, or rejects the data outright.
struct PrecisionLimitedBoundary {
    minimum_bits: u32,
    reject: bool,
    calls: std::sync::atomic::AtomicUsize,
    precisions: std::sync::Mutex<Vec<u32>>,
}

impl PrecisionLimitedBoundary {
    fn new(minimum_bits: u32, reject: bool) -> Self {
        Self {
            minimum_bits,
            reject,
            calls: Default::default(),
            precisions: Default::default(),
        }
    }

    fn calls(&self) -> usize {
        self.calls.load(std::sync::atomic::Ordering::SeqCst)
    }
}

impl boundary::BoundaryProvider for PrecisionLimitedBoundary {
    fn constants_with_refinement(
        &self,
        family: &IntegralFamily,
        basis: &[Integral],
        shifted: &[bool],
        epsilon: &Rational,
        p: Precision,
        solutions: &mut frobenius::FrobeniusBasis,
        _refine: &dyn Fn(Precision) -> Result<frobenius::FrobeniusBasis>,
    ) -> Result<Vec<ComplexFloat>> {
        self.calls.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
        self.precisions.lock().unwrap().push(p.bits);
        if self.reject {
            return Err(Error::Numerical("inconsistent boundary data".into()));
        }
        if p.bits < self.minimum_bits {
            // Like a region solve, request a modest increase at a time.
            return Err(Error::InsufficientPrecision {
                minimum_bits: self.minimum_bits.min(p.bits + 64),
                context: "test boundary".into(),
            });
        }
        boundary::OneLoopBoundary
            .constants_with_deformation(family, basis, shifted, epsilon, p, solutions)
    }

    fn leading(
        &self,
        family: &IntegralFamily,
        basis: &[Integral],
        epsilon: &Rational,
        p: Precision,
    ) -> Result<Vec<boundary::LeadingBoundary>> {
        boundary::OneLoopBoundary.leading(family, basis, epsilon, p)
    }
}

#[test]
fn automatic_transport_precision_recovers_bounded_precision_failures() {
    let options = FlowOptions::default();
    let context = RunContext::default();
    let prepared = PreparedFlow::new(
        &bubble(),
        &[Integral(vec![1, 1])],
        &KinematicPoint::default(),
        &RustRedBackend::default(),
        &options,
        &context,
    )
    .unwrap();
    let eps = Rational::from((1, 10));
    let p = Precision::decimal(60).unwrap();
    let reference = prepared
        .evaluate(&eps, &options, &boundary::OneLoopBoundary, &context)
        .unwrap();
    // The automatic profile and an explicit 160-digit arithmetic guard agree.
    let explicit = prepared
        .evaluate(
            &eps,
            &FlowOptions {
                arithmetic_guard_digits: 160,
                ..options.clone()
            },
            &boundary::OneLoopBoundary,
            &context,
        )
        .unwrap();
    assert!(p.close(&reference[0], &explicit[0], 20));

    // One local retry with more arithmetic digits reaches the requested bits
    // at unchanged accuracy targets.
    let nominal = Precision::decimal(options.digits + options.guard_digits)
        .unwrap()
        .bits;
    let limited = PrecisionLimitedBoundary::new(nominal + 100, false);
    let recovered = prepared
        .evaluate(&eps, &options, &limited, &context)
        .unwrap();
    assert_eq!(limited.calls(), 2);
    let precisions = limited.precisions.lock().unwrap().clone();
    assert!(precisions[0] < nominal + 100 && precisions[1] >= nominal + 100);
    assert!(p.close(&recovered[0], &reference[0], 20));

    // A precision demand that is never met is reported after two retries.
    let unreachable = PrecisionLimitedBoundary::new(u32::MAX, false);
    assert!(matches!(
        prepared.evaluate(&eps, &options, &unreachable, &context),
        Err(Error::InsufficientPrecision { .. })
    ));
    assert_eq!(unreachable.calls(), 3);

    // A genuine rejection is returned without a retry.
    let rejected = PrecisionLimitedBoundary::new(0, true);
    assert!(matches!(
        prepared.evaluate(&eps, &options, &rejected, &context),
        Err(Error::Numerical(message)) if message.contains("inconsistent")
    ));
    assert_eq!(rejected.calls(), 1);
}
