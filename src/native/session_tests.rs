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
/// The portable backend supports exactly one native worker.
fn worker_counts() -> &'static [usize] {
    if cfg!(feature = "native") {
        &[1, 4]
    } else {
        &[1]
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
    for &workers in worker_counts() {
        let backend = RustRedBackend {
            native_workers: workers,
            ..plain()
        };
        let targets = [Integral(vec![2])];
        let context = RunContext::default();
        let fresh_x = backend.reduce(&fx, &targets, &context).unwrap();
        let fresh_y = backend.reduce(&fy, &targets, &context).unwrap();
        let session = ReductionSession::new(&backend);
        assert_same(&session.reduce(&fx, &targets, &context).unwrap(), &fresh_x);
        assert_same(&session.reduce(&fy, &targets, &context).unwrap(), &fresh_y);
        assert_same(&session.reduce(&fx, &targets, &context).unwrap(), &fresh_x);
    }
}

use crate::CancellationToken;
use std::sync::{Arc, Mutex};
/// A massive bubble with symbolic masses: multi-rule batches with guards.
fn bubble(name: &str) -> IntegralFamily {
    let m = Atom::var(symbol!("session_tests::bubble_m"));
    IntegralFamily {
        name: name.into(),
        loops: vec!["l".into()],
        external: vec!["p".into()],
        external_gram: vec![vec![Atom::num(-2)]],
        propagators: vec![
            Propagator {
                constant: -m.clone(),
                scalar_products: vec![Atom::num(1), Atom::new()],
            },
            Propagator {
                constant: -Atom::num(5) - m,
                scalar_products: vec![Atom::num(1), Atom::num(2)],
            },
        ],
        physical_propagators: 2,
        epsilon: symbol!("session_tests::bubble_eps"),
        dimension: 4,
    }
}

/// Counts fresh searches and session replays among completed batches.
fn counting(token: CancellationToken) -> (RunContext, Arc<Mutex<Vec<Progress>>>) {
    let events = Arc::new(Mutex::new(Vec::new()));
    let sink = Arc::clone(&events);
    (
        RunContext {
            cancellation: token,
            progress: Some(Arc::new(move |event| {
                if matches!(
                    event,
                    Progress::SectorReduction { .. } | Progress::SectorReduced { .. }
                ) {
                    sink.lock().unwrap().push(event);
                }
            })),
        },
        events,
    )
}

fn replays(events: &[Progress]) -> (usize, usize) {
    events
        .iter()
        .fold((0, 0), |(fresh, reused), event| match event {
            Progress::SectorReduced { seeds: 0, .. } => (fresh, reused + 1),
            Progress::SectorReduced { .. } => (fresh + 1, reused),
            _ => (fresh, reused),
        })
}

/// Run only in a child process: it changes the process environment.
#[test]
#[ignore = "spawned by probe_point_override_never_replays_stale_batches"]
fn probe_point_override_child() {
    if std::env::var_os("RUSTFLOW_PROBE_CHILD").is_none() {
        return;
    }
    let set = |_: Option<&str>| unsafe { std::env::remove_var("RUSTRED_PROBE_POINT") };
    if cfg!(windows) {
        // On Windows flattened session caching stays conservatively disabled
        // until RustRed exposes probe provenance: a repeat searches again.
        let tadpole_family = tadpole(
            "session_probe_child_win_tadpole",
            Atom::num(2),
            symbol!("session_tests::win_probe_eps"),
        );
        let backend = plain();
        let session = ReductionSession::new(&backend);
        let (ctx1, ev1) = counting(CancellationToken::default());
        session
            .reduce(&tadpole_family, &[Integral(vec![3])], &ctx1)
            .unwrap();
        assert!(replays(&ev1.lock().unwrap()).0 > 0);
        let (ctx2, ev2) = counting(CancellationToken::default());
        session
            .reduce(&tadpole_family, &[Integral(vec![3])], &ctx2)
            .unwrap();
        assert!(replays(&ev2.lock().unwrap()).0 > 0);
        println!("probe-point-child-ok");
        return;
    }
    // Public two-session flattened-table write regression: setting
    // `RUSTRED_PROBE_POINT=1,0,0,0` on every `SectorReduction` and clearing it
    // on every `SectorReduced` leaves the env clean at entry and exit of
    // `ReductionSession::reduce`, yet must not publish the probe-overridden
    // reduction into the flattened table.
    let flat_backend = RustRedBackend {
        max_depth: 0,
        native_workers: 1,
        ..plain()
    };
    let flat_family = bubble("session_probe_child_flat_bubble");
    let flat_targets = [
        Integral(vec![2, 1]),
        Integral(vec![1, 2]),
        Integral(vec![3, 1]),
        Integral(vec![1, 3]),
    ];
    let control = ReductionSession::new(&flat_backend);
    let warmed = ReductionSession::new(&flat_backend);
    control
        .reduce(&flat_family, &flat_targets, &RunContext::default())
        .unwrap();
    let starts = Arc::new(std::sync::atomic::AtomicUsize::new(0));
    let starts_cb = Arc::clone(&starts);
    let cb_context = RunContext {
        progress: Some(Arc::new(move |event| match event {
            // SAFETY: single-threaded child process; no worker searches during callbacks.
            Progress::SectorReduction { .. } => {
                starts_cb.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                unsafe { std::env::set_var("RUSTRED_PROBE_POINT", "1,0,0,0") };
            }
            Progress::SectorReduced { .. } => unsafe {
                std::env::remove_var("RUSTRED_PROBE_POINT")
            },
            _ => {}
        })),
        ..Default::default()
    };
    warmed
        .reduce(&flat_family, &flat_targets, &cb_context)
        .unwrap();
    set(None);
    assert!(starts.load(std::sync::atomic::Ordering::Relaxed) >= 3);
    // Clean second call for `[3, 1]`: control reuses clean flattened rules;
    // the callback-warmed session must NOT have published the overridden basis,
    // so it runs a fresh clean reduction matching the bare backend (no `[1, 2]`
    // term leaked from the overridden call).
    let target = [Integral(vec![3, 1])];
    let bare_single = flat_backend
        .reduce(&flat_family, &target, &RunContext::default())
        .unwrap();
    let (ctrl_ctx, ctrl_events) = counting(CancellationToken::default());
    let ctrl_res = control.reduce(&flat_family, &target, &ctrl_ctx).unwrap();
    assert_eq!(ctrl_events.lock().unwrap().len(), 0);
    let (warm_ctx, warm_events) = counting(CancellationToken::default());
    let warm_res = warmed.reduce(&flat_family, &target, &warm_ctx).unwrap();
    assert!(
        replays(&warm_events.lock().unwrap()).0 > 0,
        "callback-overridden reduce must not populate flattened session cache"
    );
    assert_eq!(
        warm_res.expand(&target[0]).unwrap(),
        bare_single.expand(&target[0]).unwrap()
    );
    assert_eq!(warm_res.residuals, bare_single.residuals);
    assert!(
        !warm_res
            .expand(&target[0])
            .unwrap()
            .contains_key(&Integral(vec![1, 2]))
    );
    // And a subsequent clean 4-target call on a callback-warmed session
    // matches the control session's exact expansion and residuals.
    let warmed_full = ReductionSession::new(&flat_backend);
    warmed_full
        .reduce(&flat_family, &flat_targets, &cb_context)
        .unwrap();
    set(None);
    warmed_full
        .reduce(&flat_family, &flat_targets, &RunContext::default())
        .unwrap();
    let (wf_ctx, wf_events) = counting(CancellationToken::default());
    let wf_res = warmed_full.reduce(&flat_family, &target, &wf_ctx).unwrap();
    assert_eq!(wf_events.lock().unwrap().len(), 0);
    assert_eq!(
        wf_res.expand(&target[0]).unwrap(),
        ctrl_res.expand(&target[0]).unwrap()
    );
    assert_eq!(wf_res.residuals, ctrl_res.residuals);

    // Nested `ReductionSession` composition (as in `PreparedFlow::new` wrapping
    // a session): the outer session must also observe the inner callback
    // override and refuse flattened publication.
    let inner_session = ReductionSession::new(&flat_backend);
    let outer_session = ReductionSession::new(&inner_session);
    outer_session
        .reduce(&flat_family, &flat_targets, &cb_context)
        .unwrap();
    set(None);
    let (outer_ctx, outer_events) = counting(CancellationToken::default());
    let outer_res = outer_session
        .reduce(&flat_family, &target, &outer_ctx)
        .unwrap();
    assert!(
        replays(&outer_events.lock().unwrap()).0 > 0,
        "callback-overridden nested session must not publish into outer flattened cache"
    );
    assert_eq!(
        outer_res.expand(&target[0]).unwrap(),
        bare_single.expand(&target[0]).unwrap()
    );
    assert_eq!(outer_res.residuals, bare_single.residuals);
    assert!(
        !outer_res
            .expand(&target[0])
            .unwrap()
            .contains_key(&Integral(vec![1, 2]))
    );
    // Repeat with a fresh nested pair and query the inner session directly
    // first, confirming neither the outer nor the inner session published the
    // callback-overridden run.
    let inner_only = ReductionSession::new(&flat_backend);
    let outer_only = ReductionSession::new(&inner_only);
    outer_only
        .reduce(&flat_family, &flat_targets, &cb_context)
        .unwrap();
    set(None);
    let (inner_ctx, inner_events) = counting(CancellationToken::default());
    let inner_res = inner_only
        .reduce(&flat_family, &target, &inner_ctx)
        .unwrap();
    assert!(
        replays(&inner_events.lock().unwrap()).0 > 0,
        "callback-overridden nested session must not publish into inner flattened cache"
    );
    assert_eq!(
        inner_res.expand(&target[0]).unwrap(),
        bare_single.expand(&target[0]).unwrap()
    );
    assert_eq!(inner_res.residuals, bare_single.residuals);
    println!("probe-point-child-ok");
}

#[test]
fn probe_point_override_never_replays_stale_batches() {
    let output = std::process::Command::new(std::env::current_exe().unwrap())
        .args([
            "--ignored",
            "--exact",
            "native::session_tests::probe_point_override_child",
            "--test-threads=1",
            "--nocapture",
        ])
        .env("RUSTFLOW_PROBE_CHILD", "1")
        .env_remove("RUSTRED_PROBE_POINT")
        .output()
        .unwrap();
    let stdout = String::from_utf8_lossy(&output.stdout);
    assert!(
        output.status.success() && stdout.contains("probe-point-child-ok"),
        "{stdout}\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
}
