use super::backend::{MAGIC, PlanEntry, SCHEMA, validate};
use super::*;
use crate::cache::StoredReduction;
use crate::recursive::RecursiveBoundary;
use crate::reduction::{Reduction, ReductionBackend, RustRedBackend};
use crate::{
    Error, FlowOptions, Integral, IntegralFamily, KinematicPoint, PreparedFlow, Propagator,
    RunContext,
};
use serde_json::json;
use std::sync::atomic::{AtomicUsize, Ordering};
use symbolica::prelude::*;

static NEXT: AtomicUsize = AtomicUsize::new(0);

fn directory(tag: &str) -> PathBuf {
    std::env::temp_dir().join(format!(
        "rustflow-plan-cache-{tag}-{}-{}",
        std::process::id(),
        NEXT.fetch_add(1, Ordering::Relaxed)
    ))
}

/// One-loop bubble, p^2 = s, masses m1^2 and m2^2.
fn bubble(s: (i64, i64), m1: i64, m2: i64) -> IntegralFamily {
    let gram = vec![vec![Atom::num(s)]];
    IntegralFamily {
        name: "plan_bubble".into(),
        loops: vec!["k".into()],
        external: vec!["p".into()],
        propagators: vec![
            Propagator::quadratic(&[1], &[0], Atom::num(m1), &gram).unwrap(),
            Propagator::quadratic(&[1], &[1], Atom::num(m2), &gram).unwrap(),
        ],
        external_gram: gram,
        physical_propagators: 2,
        epsilon: symbol!("plan_bubble_eps"),
        dimension: 4,
    }
}

fn integrals(list: &[&[i16]]) -> Vec<Integral> {
    list.iter().map(|i| Integral(i.to_vec())).collect()
}

/// Exact, process-independent text of a reduction.
fn text(r: &Reduction) -> String {
    let mut out = String::new();
    for (lhs, terms) in &r.rules {
        out.push_str(&format!("{:?} ->", lhs.0));
        for (i, c) in terms {
            out.push_str(&format!(" {:?}:{}", i.0, c.to_canonical_string()));
        }
        out.push('\n');
    }
    out.push_str(&format!("residuals {:?}\n", r.residuals));
    for c in &r.nonzero_conditions {
        out.push_str(&format!("nonzero {}\n", c.to_canonical_string()));
    }
    out
}

fn files(directory: &Path) -> Vec<PathBuf> {
    let mut out = std::fs::read_dir(directory)
        .map(|d| {
            d.map(|e| e.unwrap().path())
                .filter(|p| p.extension().is_some_and(|e| e == "bin"))
                .collect::<Vec<_>>()
        })
        .unwrap_or_default();
    out.sort();
    out
}

#[test]
fn a_plan_is_computed_once_and_served_bit_exactly() {
    let backend = RustRedBackend::default();
    let context = RunContext::default();
    let family = bubble((1, 3), 1, 2);
    let targets = integrals(&[&[2, 1], &[1, 2], &[1, 1], &[1, -1]]);
    let uncached = backend.reduce(&family, &targets, &context).unwrap();
    let dir = directory("hit");

    let cold = PlanCache::new(&dir);
    let first = PlanCachedBackend::new(&cold, &backend, json!("test"))
        .reduce(&family, &targets, &context)
        .unwrap();
    let s = cold.statistics();
    assert_eq!(
        (s.hits, s.misses, s.stored, s.invalid),
        (0, 1, 1, 0),
        "{s:?}"
    );
    assert_eq!(files(&dir).len(), 1);

    // A new cache object (a new run) on the same directory.
    let warm = PlanCache::new(&dir);
    let wrapped = PlanCachedBackend::new(&warm, &backend, json!("test"));
    assert_eq!(wrapped.identity(), backend.identity());
    let second = wrapped.reduce(&family, &targets, &context).unwrap();
    let s = warm.statistics();
    assert_eq!(
        (s.hits, s.misses, s.stored, s.invalid),
        (1, 0, 0, 0),
        "{s:?}"
    );

    // Bit-exact: the same Atoms, not only the same printed values.
    for r in [&first, &second] {
        assert_eq!(r.rules, uncached.rules);
        assert_eq!(r.residuals, uncached.residuals);
        assert_eq!(r.nonzero_conditions, uncached.nonzero_conditions);
        assert_eq!(text(r), text(&uncached));
    }
    assert!(!uncached.rules.is_empty());
    validate(&uncached, &family, &targets).unwrap();
}

#[test]
fn a_prepared_flow_reuses_every_plan_and_evaluates_bit_exactly() {
    let backend = RustRedBackend::default();
    let context = RunContext::default();
    let family = bubble((1, 3), 1, 2);
    let targets = integrals(&[&[1, 1], &[2, 1]]);
    let point = KinematicPoint::default();
    let eps = Rational::from((1, 97));
    let dir = directory("flow");
    let run = |cache: Option<PlanCache>| {
        let options = FlowOptions {
            sampled_reduction: false,
            plan_cache: cache,
            ..FlowOptions::default()
        };
        let flow =
            PreparedFlow::new(&family, &targets, &point, &backend, &options, &context).unwrap();
        let provider = RecursiveBoundary::new(&backend, &options, &context);
        let values = flow.evaluate(&eps, &options, &provider, &context).unwrap();
        let matrix = flow
            .reduced
            .matrix
            .iter()
            .flatten()
            .map(|a| a.to_canonical_string())
            .collect::<Vec<_>>();
        let values = values
            .iter()
            .map(|v| format!("{} {}", v.re, v.im))
            .collect::<Vec<_>>();
        (flow.reduced.basis.clone(), matrix, values)
    };
    let reference = run(None);
    let cold = PlanCache::new(&dir);
    let first = run(Some(cold.clone()));
    let c = cold.statistics();
    assert!(
        c.misses >= 2 && c.stored == c.misses && c.hits == 0,
        "{c:?}"
    );
    let warm = PlanCache::new(&dir);
    let second = run(Some(warm.clone()));
    let w = warm.statistics();
    // Every reduction of the second preparation is a validated hit.
    assert_eq!((w.misses, w.stored, w.invalid), (0, 0, 0), "{w:?}");
    assert_eq!(w.hits, c.misses, "{w:?}");
    assert_eq!(first, reference);
    assert_eq!(second, reference);
}

#[test]
fn changed_problems_never_reuse_a_plan() {
    let backend = RustRedBackend::default();
    let symmetric = RustRedBackend {
        symmetry_rules: true,
        ..RustRedBackend::default()
    };
    let context = RunContext::default();
    let dir = directory("keys");
    let cache = PlanCache::new(&dir);
    let base = bubble((1, 3), 1, 2);
    let targets = integrals(&[&[1, 1], &[2, 1]]);
    let mode = json!({"mass_mode": "All"});
    let reduce = |b: &dyn ReductionBackend, f: &IntegralFamily, t: &[Integral], m| {
        PlanCachedBackend::new(&cache, b, m)
            .reduce(f, t, &context)
            .unwrap()
    };
    let reference = reduce(&backend, &base, &targets, mode.clone());
    let mut one_scale = base.clone();
    one_scale.physical_propagators = 1;
    let mut renamed_epsilon = base.clone();
    renamed_epsilon.epsilon = symbol!("plan_other_eps");
    let mutations: Vec<(
        &str,
        &dyn ReductionBackend,
        IntegralFamily,
        Vec<Integral>,
        _,
    )> = vec![
        (
            "kinematics",
            &backend,
            bubble((1, 5), 1, 2),
            targets.clone(),
            mode.clone(),
        ),
        (
            "mass",
            &backend,
            bubble((1, 3), 1, 3),
            targets.clone(),
            mode.clone(),
        ),
        (
            "signed power",
            &backend,
            base.clone(),
            integrals(&[&[1, 1], &[2, -1]]),
            mode.clone(),
        ),
        (
            "target set",
            &backend,
            base.clone(),
            integrals(&[&[1, 1]]),
            mode.clone(),
        ),
        (
            "mode",
            &backend,
            base.clone(),
            targets.clone(),
            json!({"mass_mode": "Propagators([0])"}),
        ),
        (
            "numerator powers",
            &backend,
            base.clone(),
            integrals(&[&[1, 0], &[2, -1]]),
            mode.clone(),
        ),
        (
            "numerator structure",
            &backend,
            one_scale,
            integrals(&[&[1, 0], &[2, -1]]),
            mode.clone(),
        ),
        (
            "convention",
            &backend,
            renamed_epsilon,
            targets.clone(),
            mode.clone(),
        ),
        (
            "engine",
            &symmetric,
            base.clone(),
            targets.clone(),
            mode.clone(),
        ),
    ];
    let count = mutations.len();
    for (n, (what, b, f, t, m)) in mutations.into_iter().enumerate() {
        reduce(b, &f, &t, m);
        let s = cache.statistics();
        assert_eq!((s.hits, s.misses), (0, n + 2), "{what}: {s:?}");
    }
    assert_eq!(files(&dir).len(), count + 1);
    // The unchanged problem is still served, unchanged.
    let again = reduce(&backend, &base, &targets, mode);
    assert_eq!(cache.statistics().hits, 1);
    assert_eq!(text(&again), text(&reference));
}

#[test]
fn numerical_epsilon_reductions_are_never_cached() {
    let backend = RustRedBackend::default();
    let context = RunContext::default();
    let dir = directory("epsilon");
    let cache = PlanCache::new(&dir);
    let wrapped = PlanCachedBackend::new(&cache, &backend, json!("test"));
    let family = bubble((1, 3), 1, 2);
    let targets = integrals(&[&[2, 1]]);
    let eps = Rational::from((1, 7));
    let a = wrapped
        .reduce_at_epsilon(&family, &targets, &eps, &context)
        .unwrap();
    let b = backend
        .reduce_at_epsilon(&family, &targets, &eps, &context)
        .unwrap();
    assert_eq!(text(&a), text(&b));
    let s = cache.statistics();
    assert_eq!(
        (s.hits, s.misses, s.stored, s.bypassed),
        (0, 0, 0, 1),
        "{s:?}"
    );
    assert!(files(&dir).is_empty());
}

fn encode_entry(entry: &PlanEntry) -> Vec<u8> {
    let mut bytes = MAGIC.to_vec();
    bytes.extend(bincode::serde::encode_to_vec(entry, bincode::config::standard()).unwrap());
    bytes
}

fn decode_entry(bytes: &[u8]) -> PlanEntry {
    bincode::serde::decode_from_slice(&bytes[MAGIC.len()..], bincode::config::standard())
        .unwrap()
        .0
}

/// A self-consistent entry (correct key, material and digest) holding `r`.
fn reseal(original: &[u8], r: &Reduction) -> Vec<u8> {
    let mut entry = decode_entry(original);
    entry.payload = bincode::serde::encode_to_vec(
        StoredReduction::encode(r).unwrap(),
        bincode::config::standard(),
    )
    .unwrap();
    entry.digest = blake3::hash(&entry.payload).to_hex().to_string();
    entry.rules = r.rules.len();
    entry.residuals = r.residuals.len();
    encode_entry(&entry)
}

#[test]
fn corrupt_or_incompatible_entries_fail_loudly_or_are_recomputed() {
    let backend = RustRedBackend::default();
    let context = RunContext::default();
    let family = bubble((1, 3), 1, 2);
    let targets = integrals(&[&[2, 1], &[1, 1]]);
    let dir = directory("corrupt");
    let fresh = PlanCachedBackend::new(&PlanCache::new(&dir), &backend, json!("test"))
        .reduce(&family, &targets, &context)
        .unwrap();
    let path = files(&dir).remove(0);
    let good = std::fs::read(&path).unwrap();

    let mut flipped = good.clone();
    *flipped.last_mut().unwrap() ^= 1;
    let mut tampered = decode_entry(&good);
    tampered.material = tampered.material.replace("plan_bubble", "plan_other");
    let mut schema = decode_entry(&good);
    schema.schema = "rustflow-presample-plan-v0".into();
    let mut summary = decode_entry(&good);
    summary.rules += 1;
    let mut no_residuals = fresh.clone();
    no_residuals.residuals.clear();
    let mut foreign = fresh.clone();
    foreign
        .nonzero_conditions
        .push(Atom::var(symbol!("plan_foreign_mass")));
    let mut dropped_rule = fresh.clone();
    assert!(dropped_rule.rules.remove(&targets[0]).is_some());
    let mut wrong_arity = fresh.clone();
    wrong_arity.residuals.push(Integral(vec![1, 1, 1]));
    let corruptions: Vec<(&str, Vec<u8>, &str)> = vec![
        ("payload bit flip", flipped, "digest"),
        ("truncated", good[..good.len() / 2].to_vec(), "undecodable"),
        ("foreign codec", b"not a plan".to_vec(), "codec"),
        (
            "tampered key material",
            encode_entry(&tampered),
            "key material",
        ),
        ("old schema", encode_entry(&schema), "schema"),
        ("summary mismatch", encode_entry(&summary), "count"),
        (
            "undeclared leaves",
            reseal(&good, &no_residuals),
            "undeclared leaf",
        ),
        ("foreign symbol", reseal(&good, &foreign), "foreign"),
        (
            "dropped target rule",
            reseal(&good, &dropped_rule),
            "neither reduced nor a residual",
        ),
        ("wrong arity", reseal(&good, &wrong_arity), "indices"),
    ];
    for (what, bytes, reason) in corruptions {
        // Strict: the entry is reported, never used.
        std::fs::write(&path, &bytes).unwrap();
        let strict = PlanCache::new(&dir).with_policy(PlanCachePolicy::Strict);
        let result = PlanCachedBackend::new(&strict, &backend, json!("test"))
            .reduce(&family, &targets, &context);
        match result {
            Err(Error::Cache(m)) => assert!(m.contains(reason), "{what}: {m}"),
            other => panic!("{what}: strict policy accepted the entry: {other:?}"),
        }
        let s = strict.statistics();
        assert_eq!((s.hits, s.invalid), (0, 1), "{what}: {s:?}");
        assert_eq!(
            std::fs::read(&path).unwrap(),
            bytes,
            "{what}: strict rewrote"
        );

        // Recompute: a clean recomputation replaces the entry.
        let lenient = PlanCache::new(&dir);
        let wrapped = PlanCachedBackend::new(&lenient, &backend, json!("test"));
        let r = wrapped.reduce(&family, &targets, &context).unwrap();
        assert_eq!(text(&r), text(&fresh), "{what}");
        let s = lenient.statistics();
        assert_eq!(
            (s.hits, s.misses, s.invalid, s.stored),
            (0, 0, 1, 1),
            "{what}: {s:?}"
        );
        assert!(s.invalid_reasons[0].contains(reason), "{what}: {s:?}");
        assert_eq!(std::fs::read(&path).unwrap().len(), good.len(), "{what}");
        let again = wrapped.reduce(&family, &targets, &context).unwrap();
        assert_eq!(text(&again), text(&fresh));
        assert_eq!(lenient.statistics().hits, 1, "{what}");
    }
    assert_eq!(SCHEMA, "rustflow-presample-plan-v1");
}

#[test]
fn a_flow_prepared_at_a_numerical_epsilon_writes_no_plan() {
    let backend = RustRedBackend::default();
    let context = RunContext::default();
    let family = bubble((1, 3), 1, 2);
    let targets = integrals(&[&[1, 1], &[2, 1]]);
    let point = KinematicPoint::default();
    let eps = Rational::from((1, 97));
    let dir = directory("new-at-epsilon");
    let cache = PlanCache::new(&dir);
    let options = FlowOptions {
        sampled_reduction: true,
        plan_cache: Some(cache.clone()),
        ..FlowOptions::default()
    };
    let flow = PreparedFlow::new_at_epsilon(
        &family, &targets, &point, &backend, &options, &context, &eps,
    )
    .unwrap();
    let plain = FlowOptions {
        plan_cache: None,
        ..options.clone()
    };
    let reference =
        PreparedFlow::new_at_epsilon(&family, &targets, &point, &backend, &plain, &context, &eps)
            .unwrap();
    let s = cache.statistics();
    assert_eq!(
        (s.hits, s.misses, s.stored, s.invalid),
        (0, 0, 0, 0),
        "{s:?}"
    );
    assert_eq!(s.bypassed, 1, "{s:?}");
    assert!(files(&dir).is_empty(), "{:?}", files(&dir));
    assert_eq!(flow.reduced.basis, reference.reduced.basis);
    assert_eq!(flow.reduced.matrix, reference.reduced.matrix);
}

/// The bubble with the complex mass squared 1 - i/10 on line 2.
fn complex_bubble() -> IntegralFamily {
    let mut family = bubble((1, 3), 1, 0);
    let gram = family.external_gram.clone();
    let mass = Atom::num(Complex::new(Rational::from(1), Rational::from((-1, 10))));
    family.propagators[1] = Propagator::quadratic(&[1], &[1], mass, &gram).unwrap();
    family
}

#[test]
fn complex_mass_plans_are_cached_and_served() {
    let backend = RustRedBackend::default();
    let context = RunContext::default();
    let family = complex_bubble();
    let targets = integrals(&[&[2, 1], &[1, 2], &[1, 1]]);
    let uncached = backend.reduce(&family, &targets, &context).unwrap();
    // The reduction carries the reserved imaginary-unit parameter.
    let imaginary = crate::family::imaginary_parameter();
    assert!(
        uncached
            .rules
            .values()
            .flat_map(|t| t.values())
            .chain(&uncached.nonzero_conditions)
            .any(|a| a.as_view().get_all_symbols(true).contains(&imaginary)),
        "{}",
        text(&uncached)
    );
    validate(&uncached, &family, &targets).unwrap();
    let dir = directory("complex");
    let cold = PlanCache::new(&dir);
    PlanCachedBackend::new(&cold, &backend, json!("test"))
        .reduce(&family, &targets, &context)
        .unwrap();
    let c = cold.statistics();
    assert_eq!((c.misses, c.stored, c.bypassed), (1, 1, 0), "{c:?}");
    let warm = PlanCache::new(&dir);
    let served = PlanCachedBackend::new(&warm, &backend, json!("test"))
        .reduce(&family, &targets, &context)
        .unwrap();
    let w = warm.statistics();
    assert_eq!(
        (w.hits, w.misses, w.bypassed, w.invalid),
        (1, 0, 0, 0),
        "{w:?}"
    );
    assert_eq!(text(&served), text(&uncached));
}

#[test]
fn target_order_does_not_change_the_key() {
    let backend = RustRedBackend::default();
    let family = bubble((1, 3), 1, 2);
    let cache = PlanCache::new(directory("order"));
    let wrapped = PlanCachedBackend::new(&cache, &backend, json!("test"));
    let a = wrapped
        .material(&family, &integrals(&[&[2, 1], &[1, 1]]))
        .unwrap();
    let b = wrapped
        .material(&family, &integrals(&[&[1, 1], &[2, 1], &[1, 1]]))
        .unwrap();
    assert_eq!(a, b);
}

#[test]
fn max_targets_is_honoured_at_the_default_and_when_raised() {
    let context = RunContext::default();
    let family = bubble((1, 3), 1, 2);
    let targets = integrals(&[&[3, 2], &[2, 3], &[2, 2], &[2, 1], &[1, 2]]);
    let default = RustRedBackend::default();
    assert_eq!(default.max_targets, crate::reduction::DEFAULT_MAX_TARGETS);
    assert_eq!(default.max_targets, 4096);
    let reference = default.reduce(&family, &targets, &context).unwrap();

    // A closure larger than the limit is a typed resource limit naming it.
    let tight = RustRedBackend {
        max_targets: 2,
        ..RustRedBackend::default()
    };
    match tight.reduce(&family, &targets, &context) {
        Err(Error::Limit(message)) => {
            assert!(
                message.starts_with("Laporta RHS closure exceeds max_targets=2 ("),
                "{message}"
            );
            assert!(message.contains(" visited + ") && message.ends_with(" pending)"));
        }
        other => panic!("expected Error::Limit, got {other:?}"),
    }

    // Raising the limit changes nothing but the limit: the same exact rules.
    let raised = RustRedBackend {
        max_targets: 32768,
        ..RustRedBackend::default()
    };
    let wide = raised.reduce(&family, &targets, &context).unwrap();
    assert_eq!(text(&wide), text(&reference));
    // The limit is part of the backend identity (plan-cache key).
    assert_ne!(raised.identity(), default.identity());
    assert_ne!(tight.identity(), default.identity());
}
