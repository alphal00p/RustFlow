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

thread_local! {
    /// (compiled, points compared, mismatches) of every trace pushed on this
    /// thread.
    static COMPILED_PARITY: std::cell::RefCell<Vec<(bool, usize, usize)>> =
        const { std::cell::RefCell::new(Vec::new()) };
}

/// Compare the compiled replay of `trace` with the sparse replay at random
/// points of two primes, bit for bit.
pub(super) fn record_compiled_parity(trace: &FfTrace, seed: u64) {
    let mut compared = 0;
    let mut mismatches = 0;
    if let Some(compiled) = &trace.compiled {
        let mut rng = Rng::new(seed);
        for p in primes(RECONSTRUCTION_PRIMES_FROM, 2) {
            let f = Fp::new(p);
            let reduced = Reduced {
                store: &trace.store,
                table: trace.store.reduce(f),
                f,
            };
            let mut lanes = Vec::new();
            for _ in 0..16 {
                let point = [rng.element(p), rng.element(p)];
                let Some(sparse) = trace.sparse_rules(&reduced, &point) else {
                    continue;
                };
                let powers = Powers::new(f, &point, &trace.store.degrees);
                let tables = reduced.tables(&powers).unwrap();
                let fast = compiled.run(trace, f, &tables.0, &tables.1);
                compared += 1;
                if fast.as_ref() != Some(&sparse) {
                    mismatches += 1;
                }
                lanes.push((tables, sparse));
            }
            // Batched replays: every lane against the sparse and the
            // one-point compiled replay (bit for bit), at 8 and 16 lanes.
            if lanes.len() >= 8 {
                let batch8: [&(Vec<u64>, Vec<u64>); 8] = std::array::from_fn(|l| &lanes[l].0);
                for (lane, out) in compiled
                    .run_batch::<8>(trace, f, &batch8)
                    .into_iter()
                    .enumerate()
                {
                    compared += 1;
                    if out.as_ref() != Some(&lanes[lane].1) {
                        mismatches += 1;
                    }
                }
                let batch16: [&(Vec<u64>, Vec<u64>); 16] =
                    std::array::from_fn(|l| &lanes[l % lanes.len()].0);
                for (lane, out) in compiled
                    .run_batch::<16>(trace, f, &batch16)
                    .into_iter()
                    .enumerate()
                {
                    compared += 1;
                    if out.as_ref() != Some(&lanes[lane % lanes.len()].1) {
                        mismatches += 1;
                    }
                }
            }
        }
    }
    COMPILED_PARITY.with(|c| {
        c.borrow_mut()
            .push((trace.compiled.is_some(), compared, mismatches))
    });
}

thread_local! {
    /// (lanes, compared lanes, mismatches) of every batched plan evaluation
    /// checked by the reconstruction probe.
    static BATCH_PARITY: std::cell::RefCell<Vec<(usize, usize, usize)>> =
        const { std::cell::RefCell::new(Vec::new()) };
}

pub(super) fn record_batch_parity(
    width: usize,
    batched: &[Option<Vec<Vec<u64>>>],
    single: &[Option<Vec<Vec<u64>>>],
) {
    let n = batched.len().min(single.len());
    let bad = (0..n).filter(|k| batched[*k] != single[*k]).count();
    BATCH_PARITY.with(|c| c.borrow_mut().push((width, n, bad)));
}

#[test]
fn batched_plan_evaluation_is_bit_exact_against_one_point_evaluations() {
    BATCH_PARITY.with(|c| c.borrow_mut().clear());
    COMPILED_PARITY.with(|c| c.borrow_mut().clear());
    let family = massive_sunrise("batched");
    let targets = sunrise_targets();
    let exact = RustRedBackend::default()
        .reduce(&family, &targets, &RunContext::default())
        .unwrap();
    let ff = RustRedBackend {
        ff_setup: true,
        ..RustRedBackend::default()
    }
    .reduce(&family, &targets, &RunContext::default())
    .unwrap();
    assert_parity(&exact, &ff, &targets);
    let parity = BATCH_PARITY.with(|c| c.borrow().clone());
    for width in [4, 8, 16] {
        assert!(
            parity
                .iter()
                .any(|(w, n, _)| *w == width && *n == width.min(16)),
            "{parity:?}"
        );
    }
    assert!(
        parity.iter().all(|(_, n, bad)| *n > 0 && *bad == 0),
        "{parity:?}"
    );
    // Trace level: batched lanes against the sparse replay (8 and 16 lanes).
    let traces = COMPILED_PARITY.with(|c| c.borrow().clone());
    assert!(
        traces
            .iter()
            .all(|(_, n, bad)| *n >= 8 + 8 + 16 && *bad == 0),
        "{traces:?}"
    );
}

#[test]
fn signed_montgomery_products_match_u128_remainders() {
    let mut rng = Rng::new(17);
    for p in primes(RECONSTRUCTION_PRIMES_FROM, 2)
        .into_iter()
        .chain(primes(PROBE_PRIMES_FROM, 1))
    {
        let m = Montgomery::new(p);
        let edges = [0, 1, 2, p / 2, p - 2, p - 1];
        let mut samples = (0..2000)
            .map(|_| (rng.element(p), rng.element(p), rng.element(p)))
            .collect::<Vec<_>>();
        for a in edges {
            for b in edges {
                for x in edges {
                    samples.push((a, b, x));
                }
            }
        }
        let r_inv = Fp::new(p).inv(((1u128 << 64) % p as u128) as u64);
        for (a, b, x) in samples {
            // x - a b R^-1 mod p.
            let ab = ((a as u128 * b as u128) % p as u128) as u64;
            let abr = ((ab as u128 * r_inv as u128) % p as u128) as u64;
            let expected = ((x as u128 + p as u128 - abr as u128) % p as u128) as u64;
            assert_eq!(m.sub_mul(x, a, b), expected, "{x} - {a} {b} / R mod {p}");
            assert_eq!(m.mul(a, b), abr, "{a} {b} / R mod {p}");
            if a != 0 {
                // Montgomery inverse: (a R^-1)^-1 in Montgomery form.
                assert_eq!(m.mul(m.inv(a), a), m.to(1), "inverse of {a} mod {p}");
            }
        }
    }
}

#[test]
fn a_common_denominator_hint_lowers_the_reconstruction_height() {
    // Coefficients n_i / D with a 460-bit D and 30-bit numerators modulo 8
    // primes (496 bits): plain reconstruction needs about 30 + 460 + 21 bits
    // and fails; with D as the hint each needs only its numerator.
    let d = Integer::from(3).pow(290) + Integer::from(7);
    let modulus = primes(RECONSTRUCTION_PRIMES_FROM, 8)
        .into_iter()
        .fold(Integer::one(), |m, p| &m * &Integer::from(p as i64));
    let entry = |numerators: &[i64]| {
        let inverse = d.mod_inverse(&modulus);
        let residues = numerators
            .iter()
            .map(|n| {
                let v = (&Integer::from(*n) * &inverse) % &modulus;
                if v < Integer::zero() {
                    &v + &modulus
                } else {
                    v
                }
            })
            .collect::<Vec<_>>();
        let expected = numerators
            .iter()
            .map(|n| Rational::from((Integer::from(*n), d.clone())))
            .collect::<Vec<_>>();
        (residues, expected)
    };
    let (residues, expected) = entry(&[987_654_321, -876_543_211, 765_432_199]);
    assert_eq!(
        reconstruct_entry(&residues, &modulus, &Integer::one()),
        None
    );
    assert_eq!(reconstruct_entry(&residues, &modulus, &d), Some(expected));
    // Without an outside hint, a coefficient of the same entry that does
    // reconstruct (a small numerator) supplies the denominator.
    let (residues, expected) = entry(&[5, 987_654_321, -876_543_211]);
    assert_eq!(
        reconstruct_entry(&residues, &modulus, &Integer::one()),
        Some(expected)
    );
}

#[test]
fn compiled_trace_replay_is_bit_exact_against_the_sparse_replay() {
    COMPILED_PARITY.with(|c| c.borrow_mut().clear());
    let family = massive_sunrise("compiled");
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
    assert_parity(&exact, &ff, &targets);
    let parity = COMPILED_PARITY.with(|c| c.borrow().clone());
    assert!(!parity.is_empty());
    assert!(
        parity.iter().all(|(compiled, _, _)| *compiled),
        "{parity:?}"
    );
    assert!(
        parity
            .iter()
            .all(|(_, n, bad)| *n >= 8 + 8 + 16 && *bad == 0),
        "{parity:?}"
    );
    let stages = stages.lock().unwrap();
    assert!(
        stages
            .iter()
            .any(|s| s.contains("traces compiled") && !s.contains(" 0 of ")),
        "{stages:?}"
    );
}

/// A black box with its outer variable fixed at an exact rational.
struct FixedOuter {
    inner: Synthetic,
    x: Rational,
}
impl Oracle for FixedOuter {
    fn entries(&self) -> usize {
        4
    }
    fn has_outer(&self) -> bool {
        false
    }
    fn has_inner(&self) -> bool {
        true
    }
    fn at_prime(&self, p: u64) -> PrimeEval<'_> {
        let f = Fp::new(p);
        let x = f.rational(&self.x);
        let eval = self.inner.at_prime(p);
        Box::new(move |_, y| eval(x?, y))
    }
}

#[test]
fn univariate_reconstruction_at_a_fixed_rational_is_exact_and_verified() {
    let x = Rational::from((7, 3));
    let free = synthetic_free();
    let honest = FixedOuter {
        inner: Synthetic { lie: false },
        x: x.clone(),
    };
    let images = reconstruct(&honest, &RunContext::default(), 13).unwrap();
    let rules = BTreeMap::from([(free[0].clone(), Atom::num(x.clone()))]);
    for (entry, expected) in images.values.iter().zip(Synthetic::expected()) {
        let (atom, _) = entry.to_atom(&free, None, Some(1)).unwrap();
        let expected = crate::family::substitute(&expected, &rules);
        assert!(same(&atom, &expected), "{atom} != {expected}");
    }
    // Negative control: consistent at every reconstruction prime, wrong at
    // fresh primes.
    let error = reconstruct(
        &FixedOuter {
            inner: Synthetic { lie: true },
            x,
        },
        &RunContext::default(),
        13,
    )
    .err()
    .expect("a lying fixed-outer black box must not verify");
    assert!(
        error.to_string().contains("no verified reconstruction"),
        "{error}"
    );
}

/// Two-loop sunrise, s = 1/2, masses 1, 0, 1 (numerical kinematics).
fn numeric_sunrise(tag: &str) -> IntegralFamily {
    let gram = vec![vec![Atom::num((1, 2))]];
    IntegralFamily {
        name: format!("ff_numeric_sunrise_{tag}"),
        loops: vec!["l1".into(), "l2".into()],
        external: vec!["p".into()],
        propagators: [
            ([1, 0], [0], Atom::num(1)),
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
        epsilon: symbol!("ff_numeric_sunrise_eps"),
        dimension: 4,
    }
}

#[test]
fn per_epsilon_shared_search_matches_the_exact_reduction() {
    // An auxiliary-mass-like family: symbolic eta on line 1, numerical
    // kinematics; two epsilon samples share one symbolic-epsilon search.
    let family = massive_sunrise("per-eps");
    let targets = sunrise_targets();
    let (context, stages) = recording();
    let backend = RustRedBackend {
        ff_setup: true,
        ff_per_eps: true,
        ..RustRedBackend::default()
    };
    for epsilon in [Rational::from((3, 97)), Rational::from((-5, 1003))] {
        let exact = RustRedBackend::default()
            .reduce_at_epsilon(&family, &targets, &epsilon, &RunContext::default())
            .unwrap();
        let ff = backend
            .clone()
            .reduce_at_epsilon(&family, &targets, &epsilon, &context)
            .unwrap();
        assert_parity(&exact, &ff, &targets);
        // Reconstructed in eta only.
        for terms in ff.rules.values() {
            for c in terms.values() {
                assert!(!c.to_canonical_string().contains("ff_sunrise_eps"), "{c}");
            }
        }
    }
    let stages = stages.lock().unwrap();
    let shared = stages
        .iter()
        .filter(|s| s.starts_with("ff-per-eps: shared symbolic-epsilon search"))
        .collect::<Vec<_>>();
    assert_eq!(shared.len(), 1, "{stages:?}");
    assert!(shared[0].contains(" done "), "{stages:?}");
    assert_eq!(
        stages
            .iter()
            .filter(|s| s.starts_with("ff-per-eps: epsilon ="))
            .count(),
        2,
        "{stages:?}"
    );
    assert!(
        !stages.iter().any(|s| s.contains("per-sample finite-field")),
        "{stages:?}"
    );
    assert_ne!(
        backend.identity(),
        RustRedBackend {
            ff_setup: true,
            ..RustRedBackend::default()
        }
        .identity()
    );
}

#[test]
fn per_epsilon_prepared_flow_matches_the_exact_prepared_flow() {
    let family = numeric_sunrise("flow");
    let targets = vec![Integral(vec![1, 1, 1, 0, 0]), Integral(vec![2, 1, 1, 0, 0])];
    let point = crate::KinematicPoint::default();
    let epsilon = Rational::from((1, 37));
    let options = crate::FlowOptions {
        sampled_reduction: true,
        ..crate::FlowOptions::default()
    };
    let exact = crate::PreparedFlow::new_at_epsilon(
        &family,
        &targets,
        &point,
        &RustRedBackend::default(),
        &options,
        &RunContext::default(),
        &epsilon,
    )
    .unwrap();
    let (context, stages) = recording();
    let backend = RustRedBackend {
        ff_setup: true,
        ff_per_eps: true,
        ..RustRedBackend::default()
    };
    let ff = crate::PreparedFlow::new_at_epsilon(
        &family, &targets, &point, &backend, &options, &context, &epsilon,
    )
    .unwrap();
    assert_eq!(exact.reduced.basis, ff.reduced.basis);
    for (a, b) in exact
        .reduced
        .matrix
        .iter()
        .flatten()
        .zip(ff.reduced.matrix.iter().flatten())
    {
        assert!(same(a, b), "{a} != {b}");
    }
    let stages = stages.lock().unwrap();
    assert!(
        stages
            .iter()
            .any(|s| s.starts_with("ff-per-eps: epsilon =")),
        "{stages:?}"
    );
}

#[test]
fn montgomery_multiplication_matches_u128_remainder() {
    let mut rng = Rng::new(9);
    for from in [
        PROBE_PRIMES_FROM,
        VERIFICATION_PRIMES_FROM,
        RECONSTRUCTION_PRIMES_FROM,
    ] {
        for p in primes(from, 3) {
            let m = Montgomery::new(p);
            let edges = [0, 1, 2, p / 2, p - 2, p - 1];
            let samples = (0..2000).map(|_| (rng.element(p), rng.element(p))).chain(
                edges
                    .iter()
                    .flat_map(|a| edges.iter().map(move |b| (*a, *b))),
            );
            for (a, b) in samples {
                let expected = ((a as u128 * b as u128) % p as u128) as u64;
                assert_eq!(
                    m.from(m.mul(m.to(a), m.to(b))),
                    expected,
                    "{a} * {b} mod {p}"
                );
                assert_eq!(m.from(m.to(a)), a);
            }
        }
    }
}
