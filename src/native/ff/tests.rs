use super::*;
use crate::reduction::ReductionBackend;
use crate::{IntegralFamily, Propagator, RustRedBackend};
use std::sync::{Arc, Mutex};

fn same(a: &Atom, b: &Atom) -> bool {
    let difference: RationalPolynomial<IntegerRing, u16> = (a - b)
        .try_to_rational_polynomial(&Q, &Z, None)
        .expect("rational difference");
    difference.numerator.is_zero()
}

#[test]
fn barrett_multiplication_matches_u128_remainder() {
    let mut rng = Rng::new(5);
    for from in [
        PROBE_PRIMES_FROM,
        VERIFICATION_PRIMES_FROM,
        RECONSTRUCTION_PRIMES_FROM,
        (1 << 62) - (1 << 20),
    ] {
        for p in primes(from, 3) {
            let f = Fp::new(p);
            let edges = [0, 1, 2, p / 2, p - 2, p - 1];
            let samples = (0..2000).map(|_| (rng.element(p), rng.element(p))).chain(
                edges
                    .iter()
                    .flat_map(|a| edges.iter().map(move |b| (*a, *b))),
            );
            for (a, b) in samples {
                let expected = ((a as u128 * b as u128) % p as u128) as u64;
                assert_eq!(f.mul(a, b), expected, "{a} * {b} mod {p}");
            }
            // Fused multiply-add as used by plan evaluation.
            let (s, c, v) = (p - 1, p - 1, p - 1);
            let expected = ((s as u128 + c as u128 * v as u128) % p as u128) as u64;
            assert_eq!(f.reduce(s as u128 + c as u128 * v as u128), expected);
        }
    }
}

#[test]
fn univariate_rational_interpolation_recovers_degrees_and_values() {
    let f = Fp::new(primes(RECONSTRUCTION_PRIMES_FROM, 1)[0]);
    // (3 x^3 - x + 5) / (x^2 + 2 x - 7), monic denominator.
    let num = [5, f.neg(1), 0, 3];
    let den = [f.neg(7), 2, 1];
    let mut rng = Rng::new(7);
    let xs = (0..12).map(|_| rng.element(f.p)).collect::<Vec<_>>();
    let ys = xs
        .iter()
        .map(|x| f.mul(poly_eval(f, &num, *x), f.inv(poly_eval(f, &den, *x))))
        .collect::<Vec<_>>();
    let image = interpolate(f, &xs, &ys).expect("enough points");
    assert_eq!(image.num, num);
    assert_eq!(image.den, den);
    // Too few points for a degree (3, 2) function: the held-out check fails.
    let rows = ys[..5].iter().map(|y| vec![*y]).collect::<Vec<_>>();
    let columns = interpolate_columns(f, &xs[..5], &rows, 1);
    assert!(columns[0].is_none());
}

/// Exact bivariate rational functions as a black box; `lie` corrupts one
/// entry at primes below the reconstruction range, i.e. at every fresh
/// verification prime, while it stays consistent at reconstruction primes.
struct Synthetic {
    lie: bool,
}
impl Synthetic {
    fn values(f: Fp, x: u64, y: u64) -> Option<Vec<u64>> {
        let half = f.inv(2);
        let third = f.inv(3);
        // f0 = (3 x^2 y + y/2 - x) / (x y^2 + 7)
        let n0 = f.sub(f.add(f.mul(3, f.mul(f.mul(x, x), y)), f.mul(half, y)), x);
        let d0 = f.add(f.mul(x, f.mul(y, y)), 7);
        // f1 = (x + 1) / (x - 2)
        let d1 = f.sub(x, 2);
        // f3 = y^3 / (1 + x^2 y)
        let d3 = f.add(1, f.mul(f.mul(x, x), y));
        if d0 == 0 || d1 == 0 || d3 == 0 {
            return None;
        }
        Some(vec![
            f.mul(n0, f.inv(d0)),
            f.mul(f.add(x, 1), f.inv(d1)),
            f.mul(5, third),
            f.mul(f.pow(y, 3), f.inv(d3)),
        ])
    }
    fn expected() -> Vec<Atom> {
        vec![
            parse!("(3*ff_test_x^2*ff_test_y+ff_test_y/2-ff_test_x)/(ff_test_x*ff_test_y^2+7)"),
            parse!("(ff_test_x+1)/(ff_test_x-2)"),
            parse!("5/3"),
            parse!("ff_test_y^3/(1+ff_test_x^2*ff_test_y)"),
        ]
    }
}
impl Oracle for Synthetic {
    fn entries(&self) -> usize {
        4
    }
    fn has_outer(&self) -> bool {
        true
    }
    fn has_inner(&self) -> bool {
        true
    }
    fn at_prime(&self, p: u64) -> PrimeEval<'_> {
        let f = Fp::new(p);
        let lie = self.lie && p < RECONSTRUCTION_PRIMES_FROM;
        Box::new(move |x, y| {
            let mut values = Self::values(f, x, y)?;
            if lie {
                values[0] = f.add(values[0], 1);
            }
            Some(values)
        })
    }
}

fn synthetic_free() -> Vec<Atom> {
    vec![parse!("ff_test_x"), parse!("ff_test_y")]
}

#[test]
fn bivariate_reconstruction_of_a_synthetic_black_box_is_exact() {
    let images = reconstruct(&Synthetic { lie: false }, &RunContext::default(), 11).unwrap();
    assert_eq!(images.values.len(), 4);
    let free = synthetic_free();
    for (entry, expected) in images.values.iter().zip(Synthetic::expected()) {
        let (atom, _) = entry.to_atom(&free, Some(0), Some(1)).unwrap();
        assert!(same(&atom, &expected), "{atom} != {expected}");
    }
    // Two reconstruction primes suffice for these small heights, plus the
    // stability prime.
    assert!(images.primes <= 4, "{} primes", images.primes);
}

#[test]
fn fresh_prime_verification_rejects_a_stable_but_wrong_reconstruction() {
    // Negative control: every reconstruction prime agrees (so the candidate
    // is stable), but fresh verification primes disagree. Nothing may be
    // accepted.
    let error = reconstruct(&Synthetic { lie: true }, &RunContext::default(), 11)
        .err()
        .expect("a lying black box must not verify");
    assert!(
        error.to_string().contains("no verified reconstruction"),
        "{error}"
    );
    // And directly: the honest reconstruction, perturbed in one coefficient,
    // fails verification against the honest box.
    let honest = Synthetic { lie: false };
    let mut exact = reconstruct(&honest, &RunContext::default(), 11)
        .unwrap()
        .values;
    let verification = primes(VERIFICATION_PRIMES_FROM, 8);
    let mut rng = Rng::new(3);
    assert!(
        verify(
            &honest,
            &exact,
            &verification,
            &mut rng,
            &RunContext::default()
        )
        .unwrap()
    );
    let coefficient = &mut exact[2].num[0].0[0];
    *coefficient = &*coefficient + &Rational::from((1, 1_000_003));
    assert!(
        !verify(
            &honest,
            &exact,
            &verification,
            &mut rng,
            &RunContext::default()
        )
        .unwrap()
    );
}

#[test]
fn ff_setup_changes_the_backend_identity() {
    // Plan caches and reduction caches key on the backend identity; a
    // finite-field reduction must never be served as an exact one.
    let exact = RustRedBackend::default();
    let ff = RustRedBackend {
        ff_setup: true,
        ..RustRedBackend::default()
    };
    assert_ne!(exact.identity(), ff.identity());
    assert!(ff.identity().ends_with(":ff-setup-v1"));
    assert!(!exact.identity().contains("ff-setup"));
}

/// Two-loop sunrise, s = 1/2, with a symbolic mass `eta` on line 1 and two
/// numerators: coefficient variables (eps, eta).
fn massive_sunrise(tag: &str) -> IntegralFamily {
    let gram = vec![vec![Atom::num((1, 2))]];
    let eta = parse!("ff_sunrise_eta");
    IntegralFamily {
        name: format!("ff_sunrise_{tag}"),
        loops: vec!["l1".into(), "l2".into()],
        external: vec!["p".into()],
        propagators: [
            ([1, 0], [0], eta.clone()),
            ([0, 1], [0], Atom::num(0)),
            ([1, 1], [1], Atom::num(1)),
            ([1, 0], [-1], Atom::num(0)),
            ([0, 1], [-1], Atom::num(0)),
        ]
        .iter()
        .map(|(l, e, m)| Propagator::quadratic(l, e, m.clone(), &gram).unwrap())
        .collect(),
        external_gram: gram,
        physical_propagators: 3,
        epsilon: symbol!("ff_sunrise_eps"),
        dimension: 4,
    }
}

fn sunrise_targets() -> Vec<Integral> {
    [
        [1, 1, 1, 0, 0],
        [2, 1, 1, 0, 0],
        [1, 2, 1, 0, 0],
        [1, 1, 2, 0, 0],
        [1, 1, 1, -1, 0],
        [1, 1, 1, 0, -1],
        [2, 1, 1, -1, -1],
        [2, 2, 1, 0, 0],
    ]
    .iter()
    .map(|i| Integral(i.to_vec()))
    .collect()
}

fn recording() -> (RunContext, Arc<Mutex<Vec<String>>>) {
    let stages = Arc::new(Mutex::new(Vec::new()));
    let sink = stages.clone();
    let context = RunContext {
        progress: Some(Arc::new(move |event| {
            if let Progress::Stage { name } = event {
                sink.lock().unwrap().push(name);
            }
        })),
        ..RunContext::default()
    };
    (context, stages)
}

fn assert_parity(exact: &Reduction, ff: &Reduction, targets: &[Integral]) {
    for target in targets {
        let a = exact.expand(target).unwrap();
        let b = ff.expand(target).unwrap();
        assert_eq!(
            a.keys().collect::<Vec<_>>(),
            b.keys().collect::<Vec<_>>(),
            "masters of {target:?}"
        );
        for (master, coefficient) in &a {
            assert!(
                same(coefficient, &b[master]),
                "{target:?} -> {master:?}: {coefficient} != {}",
                b[master]
            );
        }
    }
}

fn ff_stage(stages: &Mutex<Vec<String>>) -> String {
    let stages = stages.lock().unwrap();
    stages
        .iter()
        .find(|s| s.starts_with("ff-setup reconstruction"))
        .cloned()
        .inspect(|s| eprintln!("{s}"))
        .unwrap_or_else(|| panic!("no ff-setup reconstruction stage in {stages:?}"))
}

#[test]
fn ff_setup_matches_the_exact_two_loop_reduction_with_symbolic_epsilon() {
    let family = massive_sunrise("symbolic");
    let targets = sunrise_targets();
    let exact = RustRedBackend::default()
        .reduce(&family, &targets, &RunContext::default())
        .unwrap();
    let (context, stages) = recording();
    let ff = RustRedBackend {
        ff_setup: true,
        ..RustRedBackend::default()
    }
    .reduce(&family, &targets, &context)
    .unwrap();
    let stage = ff_stage(&stages);
    assert!(stage.contains("ff_sunrise_eps"), "{stage}");
    assert!(stage.contains("ff_sunrise_eta"), "{stage}");
    assert!(!stage.contains(" 0 traces"), "{stage}");
    assert_parity(&exact, &ff, &targets);
    // Denominators of the reconstructed coefficients guard every evaluation.
    assert!(!ff.nonzero_conditions.is_empty());
}

#[test]
fn ff_setup_matches_the_exact_two_loop_reduction_at_fixed_epsilon() {
    let family = massive_sunrise("fixed");
    let targets = sunrise_targets();
    let epsilon = Rational::from((3, 97));
    let exact = RustRedBackend::default()
        .reduce_at_epsilon(&family, &targets, &epsilon, &RunContext::default())
        .unwrap();
    let (context, stages) = recording();
    let ff = RustRedBackend {
        ff_setup: true,
        ..RustRedBackend::default()
    }
    .reduce_at_epsilon(&family, &targets, &epsilon, &context)
    .unwrap();
    let stage = ff_stage(&stages);
    assert!(!stage.contains("ff_sunrise_eps"), "{stage}");
    assert_parity(&exact, &ff, &targets);
}
