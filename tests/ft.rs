use symbolica::prelude::*;
use symbolica_amflow::*;
fn bubble() -> IntegralFamily {
    IntegralFamily {
        name: "ft_bubble".into(),
        loops: vec!["l".into()],
        external: vec!["p".into()],
        external_gram: vec![vec![Atom::num(-2)]],
        propagators: vec![
            Propagator {
                constant: Atom::num(-1),
                scalar_products: vec![Atom::num(1), Atom::new()],
            },
            Propagator {
                constant: Atom::num(-5),
                scalar_products: vec![Atom::num(1), Atom::num(2)],
            },
        ],
        physical_propagators: 2,
        epsilon: symbol!("eps"),
        dimension: 4,
    }
}
#[test]
fn gaussian_tensor_terminal_includes_shift_and_wick_contractions() {
    let mut family = bubble();
    family.propagators[1] = family.propagators[0].clone();
    family.propagators[0] = Propagator {
        constant: Atom::num(-3),
        scalar_products: vec![Atom::num(1), Atom::num(1)],
    };
    family.physical_propagators = 1;
    let eps = Rational::from((1, 10));
    let p = Precision::decimal(60).unwrap();
    let d = Rational::from((19, 5));
    let m = p.scale(&p.i(1), 5, 2);
    let tad = |n| vacuum::tadpole(n, &m, &d, p).unwrap();
    let first = gaussian::terminal(&family, &Integral(vec![3, -1]), &eps, p).unwrap();
    assert!(p.close(&first, &p.add(&tad(2), &tad(3)), 40));
    let second = gaussian::terminal(&family, &Integral(vec![3, -2]), &eps, p).unwrap();
    let expected = p.add(
        &p.add(&tad(1), &p.add(&p.scale(&tad(2), 2, 1), &tad(3))),
        &p.scale(&p.add(&tad(2), &p.mul(&m, &tad(3))), -10, 19),
    );
    assert!(p.close(&second, &expected, 40), "{second} != {expected}");
}
#[test]
fn recursive_ft_agrees_with_direct_bubble_parameter_system() {
    let family = bubble();
    let target = Integral(vec![1, 1]);
    let eps = Rational::from((1, 10));
    let options = FlowOptions::default();
    let backend = RustRedBackend::default();
    let context = RunContext::default();
    let p = Precision::decimal(60).unwrap();
    let direct = ft::evaluate_bubble(&family, &target, &eps, &options, &context).unwrap();
    for (skip_reduction, refine_basis) in
        [(false, false), (true, false), (false, true), (true, true)]
    {
        let options = FlowOptions {
            skip_reduction,
            refine_basis,
            ..options.clone()
        };
        let general = ft::FtEvaluator::new(&backend, &context)
            .evaluate(&family, &target, &eps, &options)
            .unwrap();
        assert!(p.close(&general, &direct, 20), "{general} != {direct}");
    }
}

#[test]
fn stricter_ft_accuracy_recomputes_at_equal_precision_and_order() {
    use std::sync::{
        Arc,
        atomic::{AtomicUsize, Ordering},
    };

    let mut family = bubble();
    family.propagators[0].constant = Atom::new();
    family.propagators[1].constant = Atom::num(-2);
    let target = Integral(vec![1, 1]);
    let epsilon = Rational::from((1, 10));
    let loose = FlowOptions {
        digits: 10,
        guard_digits: 30,
        series_order: 64,
        ..Default::default()
    };
    let strict = FlowOptions {
        digits: 35,
        guard_digits: 5,
        ..loose.clone()
    };
    assert_eq!(
        Precision::decimal(loose.digits + loose.guard_digits)
            .unwrap()
            .bits,
        Precision::decimal(strict.digits + strict.guard_digits)
            .unwrap()
            .bits
    );
    let steps = Arc::new(AtomicUsize::new(0));
    let observed = steps.clone();
    let context = RunContext {
        progress: Some(Arc::new(move |event| {
            if matches!(event, Progress::Step { .. }) {
                observed.fetch_add(1, Ordering::Relaxed);
            }
        })),
        ..Default::default()
    };
    let backend = RustRedBackend::default();
    let evaluator = ft::FtEvaluator::new(&backend, &context);
    evaluator
        .evaluate(&family, &target, &epsilon, &loose)
        .unwrap();
    let initial_steps = steps.load(Ordering::Relaxed);
    assert!(initial_steps > 0);
    let value = evaluator
        .evaluate(&family, &target, &epsilon, &strict)
        .unwrap();
    let strict_steps = steps.load(Ordering::Relaxed);
    assert!(
        strict_steps > initial_steps,
        "a stricter requested tolerance must run numerical continuation again"
    );

    // Independent massless-bubble formula at higher arithmetic precision.
    let p = Precision::decimal(70).unwrap();
    let gamma = |argument: Rational| p.gamma_real(&p.rational(&argument).re).unwrap();
    let expected = p.mul(
        &p.div(
            &p.mul(
                &gamma(epsilon.clone()),
                &p.powi(&gamma(Rational::from(1) - &epsilon), 2),
            ),
            &gamma(Rational::from(2) - &epsilon * &Rational::from(2)),
        ),
        &p.pow(&p.i(2), &p.rational(&(-epsilon.clone()))),
    );
    assert!(p.close(&value, &expected, strict.digits));
    let repeated = evaluator
        .evaluate(&family, &target, &epsilon, &strict)
        .unwrap();
    assert_eq!(repeated, value);
    assert_eq!(steps.load(Ordering::Relaxed), strict_steps);
}

#[test]
fn recursive_ft_two_loop_sunset_matches_schwinger_parameters() {
    let family = IntegralFamily {
        name: "ft_sunset".into(),
        loops: vec!["l1".into(), "l2".into()],
        external: vec![],
        external_gram: vec![],
        propagators: vec![
            Propagator::quadratic(&[1, 0], &[], Atom::num(1), &[]).unwrap(),
            Propagator::quadratic(&[0, 1], &[], Atom::num(1), &[]).unwrap(),
            Propagator::quadratic(&[1, 1], &[], Atom::new(), &[]).unwrap(),
        ],
        physical_propagators: 3,
        epsilon: symbol!("eps"),
        dimension: 4,
    };
    let backend = RustRedBackend::default();
    let context = RunContext::default();
    let options = FlowOptions::default();
    let eps = Rational::from((3, 4));
    let p = Precision::decimal(60).unwrap();
    let answer = ft::FtEvaluator::new(&backend, &context)
        .evaluate(&family, &Integral(vec![1, 1, 1]), &eps, &options)
        .unwrap();
    let gamma = |n, d| {
        p.gamma_real(&p.rational(&Rational::from((n, d))).re)
            .unwrap()
    };
    let expected = p.neg(&p.div(
        &p.mul(&gamma(1, 2), &p.powi(&gamma(3, 4), 2)),
        &p.scale(&gamma(3, 2), 1, 4),
    ));
    assert!(p.close(&answer, &expected, 20), "{answer} != {expected}");
}

#[test]
fn high_level_ft_laurent_coefficients_match_massless_bubble() {
    let mut family = bubble();
    family.external_gram[0][0] = Atom::num(-1);
    family.propagators[0].constant = Atom::new();
    family.propagators[1].constant = Atom::num(-1);
    let options = FlowOptions {
        recursion: RecursionMode::Ft,
        ..Default::default()
    };
    let result = solve_integrals(
        &family,
        &[Integral(vec![1, 1])],
        &KinematicPoint::default(),
        0,
        &options,
        &RustRedBackend::default(),
        &RunContext::default(),
    )
    .unwrap()
    .remove(0);
    assert_eq!(result.verified_digits, Some(20));
    assert!(result.validation_samples > 0);
    assert!(result.refinements > 0);
    let p = Precision::decimal(70).unwrap();
    // Gamma(eps) Gamma(1-eps)^2 / Gamma(2-2eps) at -s=1.
    let euler_gamma = p
        .parse(
            "0.5772156649015328606065120900824024310421593359399235988057672348848677",
            "0",
        )
        .unwrap();
    for (power, expected) in [
        (-2, p.zero()),
        (-1, p.i(1)),
        (0, p.sub(&p.i(2), &euler_gamma)),
    ] {
        assert!(
            p.close(&result.coefficients[&power], &expected, 20),
            "epsilon^{power}: {} != {expected}",
            result.coefficients[&power]
        );
        assert!(result.comparison_errors.contains_key(&power));
    }
}

#[test]
fn ft_symbolic_system_restarts_without_reducer_and_separates_options() {
    use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
    struct RestartBackend {
        allowed: AtomicBool,
        calls: AtomicUsize,
    }
    impl ReductionBackend for RestartBackend {
        fn identity(&self) -> String {
            format!("ft-restart-test:{}", RustRedBackend::default().identity())
        }
        fn reduce(
            &self,
            family: &IntegralFamily,
            targets: &[Integral],
            context: &RunContext,
        ) -> Result<reduction::Reduction> {
            self.calls.fetch_add(1, Ordering::Relaxed);
            if !self.allowed.load(Ordering::Relaxed) {
                return Err(Error::Reduction("FT restart reducer disabled".into()));
            }
            RustRedBackend::default().reduce(family, targets, context)
        }
    }
    let directory = std::env::temp_dir().join(format!(
        "symbolica-amflow-ft-restart-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&directory);
    let options = FlowOptions {
        recursion: RecursionMode::Ft,
        cache_directory: Some(directory.clone()),
        ..Default::default()
    };
    let backend = RestartBackend {
        allowed: AtomicBool::new(true),
        calls: AtomicUsize::new(0),
    };
    let context = RunContext::default();
    let family = bubble();
    let target = Integral(vec![1, 1]);
    let epsilon = Rational::from((1, 10));
    let first = ft::FtEvaluator::new(&backend, &context)
        .evaluate(&family, &target, &epsilon, &options)
        .unwrap();
    let calls = backend.calls.load(Ordering::Relaxed);
    assert!(calls > 0);
    assert!(std::fs::read_dir(&directory).unwrap().any(|entry| {
        entry
            .unwrap()
            .file_name()
            .to_string_lossy()
            .starts_with("system-ft-")
    }));
    backend.allowed.store(false, Ordering::Relaxed);
    // A fresh evaluator has no in-memory systems or values.
    let restored = ft::FtEvaluator::new(&backend, &context)
        .evaluate(&family, &target, &epsilon, &options)
        .unwrap();
    assert_eq!(backend.calls.load(Ordering::Relaxed), calls);
    assert!(Precision::decimal(60).unwrap().close(&first, &restored, 35));
    let changed = FlowOptions {
        skip_reduction: true,
        ..options
    };
    assert!(matches!(
        ft::FtEvaluator::new(&backend, &context)
            .evaluate(&family, &target, &epsilon, &changed),
        Err(Error::Reduction(message)) if message == "FT restart reducer disabled"
    ));
    assert!(backend.calls.load(Ordering::Relaxed) > calls);
    std::fs::remove_dir_all(directory).unwrap();
}

/// A series order too low for the working precision: at an eighth of the
/// endpoint radius the omitted orders beyond 40 leave about 8^-40 = 7e-37
/// of the solution in the matched constants, so the value had about 36
/// correct digits although 40 were requested at 60 working digits. Matched
/// nearer the endpoint (at 0.02 of the radius), it has the requested digits.
#[test]
fn a_low_series_order_moves_the_endpoint_match_to_reach_the_working_precision() {
    let family = IntegralFamily {
        name: "ft_sunset_low_order".into(),
        loops: vec!["l1".into(), "l2".into()],
        external: vec![],
        external_gram: vec![],
        propagators: vec![
            Propagator::quadratic(&[1, 0], &[], Atom::num(1), &[]).unwrap(),
            Propagator::quadratic(&[0, 1], &[], Atom::num(1), &[]).unwrap(),
            Propagator::quadratic(&[1, 1], &[], Atom::new(), &[]).unwrap(),
        ],
        physical_propagators: 3,
        epsilon: symbol!("eps"),
        dimension: 4,
    };
    let backend = RustRedBackend::default();
    let context = RunContext::default();
    let options = FlowOptions {
        digits: 40,
        guard_digits: 20,
        series_order: 40,
        max_steps: 8192,
        ..FlowOptions::default()
    };
    let eps = Rational::from((3, 4));
    let p = Precision::decimal(80).unwrap();
    let answer = ft::FtEvaluator::new(&backend, &context)
        .evaluate(&family, &Integral(vec![1, 1, 1]), &eps, &options)
        .unwrap();
    let gamma = |n, d| {
        p.gamma_real(&p.rational(&Rational::from((n, d))).re)
            .unwrap()
    };
    let expected = p.neg(&p.div(
        &p.mul(&gamma(1, 2), &p.powi(&gamma(3, 4), 2)),
        &p.scale(&gamma(3, 2), 1, 4),
    ));
    assert!(p.close(&answer, &expected, 40), "{answer} != {expected}");
}

/// The four-loop vacuum integral of one massive line in d = 3 - 2 eps that
/// the recursive boundary of D2877 of L5_g8_lambda0 evaluates by Feynman
/// parameters (that family's child at its reference point x = 1/2; lines 4
/// and 5 are (k0+k1+k2)^2 and (k0+k2-k3)^2). Each endpoint basis has a
/// divergent x^0 log x column whose constant is analytically zero and alone
/// in its bucket. Matched from transported values, the constant stays about
/// a thousand times above the rounding of one sum at the working precision
/// (2.97e-42 against 2.09e-45 here), so the sealed endpoint check rejected
/// the integral at every precision. Repeated with more guard digits, the
/// bucket falls by more than half of them and is a numerical zero; the
/// value agrees with an evaluation at 110 more guard digits and order 200.
#[test]
fn an_endpoint_logarithm_at_the_rounding_of_its_constants_is_resolved_with_more_guard_digits() {
    use std::sync::{Arc, Mutex};
    let form = |entries: [(i64, i64); 10]| -> Vec<Atom> {
        entries
            .iter()
            .map(|&(n, d)| if n == 0 { Atom::new() } else { Atom::num((n, d)) })
            .collect()
    };
    let line = |entries, constant: i64| Propagator {
        constant: if constant == 0 { Atom::new() } else { Atom::num(constant) },
        scalar_products: form(entries),
    };
    let (z, one, half, two, minus_two) = ((0, 1), (1, 1), (1, 2), (2, 1), (-2, 1));
    // Scalar products in the order k0k0, k0k1, k0k2, k0k3, k1k1, k1k2,
    // k1k3, k2k2, k2k3, k3k3.
    let family = IntegralFamily {
        name: "d2877_boundary_ft".into(),
        loops: vec!["k0".into(), "k1".into(), "k2".into(), "k3".into()],
        external: vec![],
        external_gram: vec![],
        propagators: vec![
            line([half, z, z, z, half, z, z, z, z, z], 0),
            line([z, z, z, z, one, z, z, z, z, z], 0),
            line([z, z, z, z, z, z, z, z, z, one], 0),
            line([z, z, z, z, z, z, z, one, z, z], -1),
            line([one, two, two, z, one, two, z, one, z, z], 0),
            line([one, z, two, minus_two, z, z, z, one, minus_two, one], 0),
            line([z, one, z, z, z, z, z, z, z, z], 0),
            line([z, z, one, z, z, z, z, z, z, z], 0),
            line([z, z, z, one, z, z, z, z, z, z], 0),
            line([z, z, z, z, z, z, one, z, z, z], 0),
        ],
        physical_propagators: 10,
        epsilon: symbol!("eps"),
        dimension: 3,
    };
    let target = Integral(vec![1, 0, 1, 1, 1, 1, 0, 0, 0, 0]);
    let eps = Rational::from((-1, 50000));
    let backend = RustRedBackend::default();
    let stages = Arc::new(Mutex::new(Vec::<String>::new()));
    let sink = stages.clone();
    let context = RunContext {
        progress: Some(Arc::new(move |progress: Progress| {
            if let Progress::Stage { name } = progress {
                sink.lock().unwrap().push(name);
            }
        })),
        ..RunContext::default()
    };
    let options = |guard_digits, series_order| FlowOptions {
        digits: 20,
        guard_digits,
        series_order,
        ..FlowOptions::default()
    };
    let value = ft::FtEvaluator::new(&backend, &context)
        .evaluate(&family, &target, &eps, &options(30, 80))
        .unwrap();
    let retries = stages
        .lock()
        .unwrap()
        .iter()
        .filter(|s| s.starts_with("retrying the Feynman-parameter integral"))
        .count();
    assert!(retries >= 1, "{:?}", stages.lock().unwrap());
    let reference = ft::FtEvaluator::new(&backend, &RunContext::default())
        .evaluate(&family, &target, &eps, &options(140, 200))
        .unwrap();
    let p = Precision::decimal(50).unwrap();
    assert!(p.close(&value, &reference, 40), "{value} != {reference}");
}

/// The fit's concurrent samples share one evaluator and reach the same
/// Feynman-parameter systems together. A request for a system that another
/// worker is reducing waits for that reduction instead of repeating it next
/// to it (D2877 of L5_g8_lambda0 ran the same searches once per sample).
#[test]
fn concurrent_requests_reduce_a_feynman_parameter_system_once() {
    use std::sync::atomic::{AtomicUsize, Ordering};
    struct Counting {
        inner: RustRedBackend,
        calls: AtomicUsize,
    }
    impl reduction::ReductionBackend for Counting {
        fn identity(&self) -> String {
            self.inner.identity()
        }
        fn reduce(
            &self,
            family: &IntegralFamily,
            targets: &[Integral],
            context: &RunContext,
        ) -> Result<reduction::Reduction> {
            self.calls.fetch_add(1, Ordering::SeqCst);
            // Long enough for every thread to request the system meanwhile.
            std::thread::sleep(std::time::Duration::from_millis(300));
            self.inner.reduce(family, targets, context)
        }
    }
    let counting = || Counting {
        inner: RustRedBackend::default(),
        calls: AtomicUsize::new(0),
    };
    let family = bubble();
    let target = Integral(vec![1, 1]);
    let eps = Rational::from((1, 10));
    let options = FlowOptions::default();
    let context = RunContext::default();
    let alone = counting();
    let expected = ft::FtEvaluator::new(&alone, &context)
        .evaluate(&family, &target, &eps, &options)
        .unwrap();
    let single = alone.calls.load(Ordering::SeqCst);
    assert!(single > 0);

    let shared = counting();
    let evaluator = ft::FtEvaluator::new(&shared, &context);
    let values = std::thread::scope(|scope| {
        let handles = (0..8)
            .map(|_| {
                scope.spawn(|| {
                    evaluator
                        .evaluate(&family, &target, &eps, &options)
                        .unwrap()
                })
            })
            .collect::<Vec<_>>();
        handles
            .into_iter()
            .map(|handle| handle.join().unwrap())
            .collect::<Vec<_>>()
    });
    assert_eq!(shared.calls.load(Ordering::SeqCst), single);
    for value in values {
        assert_eq!(value.to_string(), expected.to_string());
    }
}
