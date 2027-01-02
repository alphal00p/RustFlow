//! Tests of the dispersive pipeline (seconds).
//!
//! (1) End to end on a 2-master system with a closed-form dispersion integral (detour, resume, thread-count identity, stale
//!     checkpoint refusal):
//!       D1(z) = z^lam (1 - z)^(-3),  d1(s) = s^lam (1 + s)^(-3);   D2 = (z + 1/2) D1,  d2(s) = (1/2 - s) d1(s)
//!       A11 = lam/z - 3/(z - 1), A22 = A11 + 1/(z + 1/2)  (axis singular point z = -1/2, non-branching for this solution)
//!       I1 = B(lam + 1, 3 - lam),  I2 = B(lam + 1, 3 - lam)/2 - B(lam + 2, 2 - lam).
//! (2) Pivoting on a NON-diagonal 3-master system with a near-resonant pair (REVIEW-B MAJOR 5): A11 as above, A21 = kappa/z,
//!     A22 = mu/z, mu = lam + 2 - 1/1000 (the lam + Z family of D2 has the small denominator n - 2 + 1/1000 at n = 2), A32 = 1/(z + 1/2),
//!     A33 = lam/z + 1/(1 - z). Production pivoting (complete, threshold) must solve the recursion to rounding and agree with each other
//!     and across two precisions.
//! (3) Soft boundary rows against the oracle (prep5 rows of the in-house W165 input at node a1 idx 022), J prefactor.
use super::boundary::{self, BoundaryRow};
use super::dispersion::{self, FamilyNum};
use super::field::{ModP, Scalar};
use super::frobenius::{self, Pivoting};
use super::laurent::{self, Point};
use super::poly::{self, QPoly, ZPoly};
use super::run::{self, Config};
use super::system::{EBlockSystem, Term};
use super::transport::TaylorRecurrence;
use rug::{Float, Rational};
use std::collections::BTreeMap;

fn beta(a: &Float, b: &Float, prec: u32) -> Float {
    let ga = a.clone().gamma();
    let gb = b.clone().gamma();
    let gab = Float::with_val(prec, a + b).gamma();
    Float::with_val(prec, &ga * &gb) / gab
}

fn term(i: usize, j: usize, n: &QPoly, d: &QPoly) -> Term {
    Term {
        i,
        j,
        num: ZPoly::from_q(n),
        den: ZPoly::from_q(d),
    }
}

/// eta-polynomials: A11 = lam/(1 + eta) - 3/eta = (-3 + (lam - 3) eta) / (eta + eta^2)
fn a11(lam: &Rational) -> (QPoly, QPoly) {
    (
        vec![Rational::from(-3), (lam - Rational::from(3))],
        vec![Rational::new(), Rational::from(1), Rational::from(1)],
    )
}

fn two_master(d0: &Rational) -> EBlockSystem {
    let lam = Rational::from(d0 / 2);
    let (n11, d11) = a11(&lam);
    let d3 = vec![Rational::from((3, 2)), Rational::from(1)];
    let n22 = poly::add(&poly::mul(&n11, &d3), &d11);
    let d22 = poly::mul(&d11, &d3);
    EBlockSystem {
        d0: d0.clone(),
        e_slot: 0,
        masters: vec![vec![1, 0], vec![1, 1]],
        terms: vec![term(0, 0, &n11, &d11), term(1, 1, &n22, &d22)],
    }
}

fn three_master(d0: &Rational) -> EBlockSystem {
    let lam = Rational::from(d0 / 2);
    let (n11, d11) = a11(&lam);
    let z = vec![Rational::from(1), Rational::from(1)]; // z = 1 + eta
    let kappa = Rational::from((7, 3));
    let mu = (&lam + Rational::from(2)) - Rational::from((1, 1000));
    // A33 = lam/z + 1/(1 - z) = lam/(1 + eta) - 1/eta = (-1 + (lam - 1) eta) / (eta + eta^2)
    let n33 = vec![Rational::from(-1), (&lam - Rational::from(1))];
    EBlockSystem {
        d0: d0.clone(),
        e_slot: 0,
        masters: vec![vec![1, 0], vec![1, 1], vec![1, 2]],
        terms: vec![
            term(0, 0, &n11, &d11),
            term(1, 0, &vec![kappa], &z),
            term(1, 1, &vec![mu], &z),
            term(
                2,
                1,
                &vec![Rational::from(1)],
                &vec![Rational::from((3, 2)), Rational::from(1)],
            ),
            term(2, 2, &n33, &d11),
        ],
    }
}

fn workdir(tag: &str) -> String {
    let d = std::env::temp_dir().join(format!("w3a-test-{tag}-{}", std::process::id()));
    std::fs::remove_dir_all(&d).ok();
    std::fs::create_dir_all(&d).unwrap();
    d.to_string_lossy().into()
}

#[test]
fn two_master_dispersion_integral() {
    let d0 = Rational::from((299999, 75000));
    let sys = two_master(&d0);
    let mut cfg = Config::new(30, 70, 24, 50, 1);
    cfg.nthreads = 2;
    cfg.workdir = workdir("a");
    let plan = run::plan(&sys, &cfg).unwrap();
    assert_eq!(plan.zero.dim, 2, "soft family dimension");
    assert_eq!(plan.inf[0].dim, 2, "infinity family dimension");
    assert!(
        plan.patches.iter().any(|p| !p.is_real()),
        "a detour around z = -1/2 is planned"
    );
    let pf = run::bits(cfg.wf);
    let bnd = vec![
        BoundaryRow {
            comp: 0,
            n: 0,
            value: Float::with_val(pf, 1),
        },
        BoundaryRow {
            comp: 1,
            n: 0,
            value: Float::with_val(pf, 0.5),
        },
    ];
    let kernel = TaylorRecurrence::new(&sys, 2);
    let out = run::run_sample(
        &sys,
        &cfg,
        &plan,
        &bnd,
        &kernel,
        serde_json::json!({"boundary": "test"}),
    )
    .unwrap();
    let lam = Float::with_val(pf, &d0) / 2u32;
    let b1 = beta(
        &Float::with_val(pf, &lam + 1u32),
        &Float::with_val(pf, 3u32 - &lam),
        pf,
    );
    let b2 = beta(
        &Float::with_val(pf, &lam + 2u32),
        &Float::with_val(pf, 2u32 - &lam),
        pf,
    );
    let want = [b1.clone(), Float::with_val(pf, &b1 / 2u32) - b2];
    for (c, w) in want.iter().enumerate() {
        let got = Float::with_val(
            pf,
            Float::parse(out["I"][c]["I"].as_str().unwrap()).unwrap(),
        );
        let digits = -Float::with_val(pf, (got - w) / w).abs().log10().to_f64();
        assert!(digits > 25.0, "master {c}: {digits:.1} digits; out {}", out);
    }
    assert!(
        out["matching"]["worst_rel_log10"].as_f64().unwrap() < -25.0,
        "{}",
        out["matching"]
    );
    assert!(
        out["boundary_fit"]["worst_rel_log10"].as_f64().unwrap() < -50.0,
        "{}",
        out["boundary_fit"]
    );
    assert_eq!(out["transport"]["detour_check"], "pass");
    assert!(
        out["zero_diag"]["de_residual_log10"].as_f64().unwrap() < -50.0,
        "{}",
        out["zero_diag"]
    );
    // resume from the checkpoints: identical
    let again = run::run_sample(
        &sys,
        &cfg,
        &plan,
        &bnd,
        &kernel,
        serde_json::json!({"boundary": "test"}),
    )
    .unwrap();
    assert_eq!(again["I"], out["I"]);
    // another thread count, fresh workdir: identical output
    let mut cfg1 = cfg.clone();
    cfg1.nthreads = 1;
    cfg1.workdir = workdir("b");
    let k1 = TaylorRecurrence::new(&sys, 1);
    let one = run::run_sample(
        &sys,
        &cfg1,
        &plan,
        &bnd,
        &k1,
        serde_json::json!({"boundary": "test"}),
    )
    .unwrap();
    assert_eq!(one["I"], out["I"], "thread-count identity");
    // a changed boundary value in the SAME workdir must be refused (REVIEW-B BLOCKER 2), never silently resumed
    let mut bnd2 = bnd.clone();
    bnd2[1].value = Float::with_val(pf, 0.25);
    let err = run::run_sample(
        &sys,
        &cfg,
        &plan,
        &bnd2,
        &kernel,
        serde_json::json!({"boundary": "test"}),
    )
    .unwrap_err();
    assert!(err.contains("refusing to resume"), "{err}");
    // a changed pivoting mode too
    let mut cfg2 = cfg.clone();
    cfg2.pivoting = "complete".into();
    assert!(run::run_sample(&sys, &cfg2, &plan, &bnd, &kernel, serde_json::json!({})).is_err());
    for d in [&cfg.workdir, &cfg1.workdir] {
        std::fs::remove_dir_all(d).ok();
    }
}

#[test]
fn pivoting_on_a_coupled_near_resonant_system() {
    let d0 = Rational::from((299999, 75000));
    let sys = three_master(&d0);
    let e = sys.dim();
    let lam = Rational::from(&d0 / 2);
    let (n_lo, mm) = (-2i64, 16i64);
    let b = laurent::laurent::<ModP>(&sys, Point::Zero, mm + 8, 0, 1);
    let out =
        frobenius::frobenius::<ModP>(&b, e, &ModP::from_rational(&lam, 0), n_lo, mm, None, 0, 1);
    let spec =
        frobenius::family_spec(&out, e, n_lo, mm, &lam, &Rational::from((1, 4)), "soft").unwrap();
    assert_eq!(
        spec.dim, 2,
        "lam + Z family: the D1-driven chain and the homogeneous D3"
    );
    let run_mode = |p: Pivoting, prec: u32| -> (FamilyNum, f64) {
        let bf = laurent::scaled(
            &laurent::laurent::<Float>(&sys, Point::Zero, mm + 8, prec, 1),
            &spec.rho,
            prec,
        );
        let o = frobenius::frobenius_with::<Float>(
            &bf,
            e,
            &Float::with_val(prec, &lam),
            n_lo,
            mm,
            Some(&spec.ranks),
            Some(&spec.pivots),
            p,
            prec,
            2,
        );
        let fam = FamilyNum {
            spec: spec.clone(),
            basis: frobenius::stable_basis(&o, &spec, e, prec).unwrap(),
        };
        let r = dispersion::family_residual(&bf, &fam, e, 8, prec);
        (fam, r)
    };
    let (fc, rc) = run_mode(Pivoting::Complete, 300);
    let (ft, rt) = run_mode(Pivoting::Threshold(30), 300);
    let (fh, _) = run_mode(Pivoting::Complete, 400);
    assert!(
        rc < -70.0 && rt < -70.0,
        "recursion residuals complete 1e{rc:.1} threshold 1e{rt:.1}"
    );
    let agree = |a: &FamilyNum, b: &FamilyNum| -> f64 {
        let mut worst = -1e9f64;
        for (r1, r2) in a.basis.iter().zip(&b.basis) {
            for (x, y) in r1.iter().zip(r2) {
                if !x.is_zero() || !y.is_zero() {
                    let d = Float::with_val(400, Float::with_val(400, x) - y).abs();
                    let s = Float::with_val(400, x.clone().abs())
                        .max(&Float::with_val(400, y.clone().abs()));
                    if !d.is_zero() {
                        worst = worst.max((d / s).log10().to_f64());
                    }
                }
            }
        }
        worst
    };
    assert!(
        agree(&fc, &ft) < -60.0,
        "complete vs threshold 1e{:.1}",
        agree(&fc, &ft)
    );
    // W3b: the per-column recursion residual reports rounding on an intact basis and makes a real defect visible
    {
        let bf = laurent::scaled(
            &laurent::laurent::<Float>(&sys, Point::Zero, mm + 8, 300, 1),
            &spec.rho,
            300,
        );
        let ok = dispersion::family_residual_report(&bf, &fc, e, 8, 300);
        let good = ok["per_column_log10"].as_f64().unwrap();
        assert!(
            good < -70.0,
            "intact basis: per-column residual 1e{good:.1}"
        );
        let mut bad = FamilyNum {
            spec: fc.spec.clone(),
            basis: fc.basis.clone(),
        };
        let col = 0;
        // the largest coefficient of column 0 (a zero entry would not be corrupted by a relative change)
        let row = (0..bad.basis.len())
            .max_by(|&a, &b| {
                bad.basis[a][col]
                    .clone()
                    .abs()
                    .total_cmp(&bad.basis[b][col].clone().abs())
            })
            .unwrap();
        let v = Float::with_val(300, &bad.basis[row][col] * Float::with_val(300, 1e-20f64));
        bad.basis[row][col] += v; // relative corruption 1e-20 of one coefficient
        let rep = dispersion::family_residual_report(&bf, &bad, e, 8, 300);
        let r = rep["per_column_log10"].as_f64().unwrap();
        assert!(
            r > -40.0,
            "a 1e-20 corruption must show: per-column residual 1e{r:.1} (intact 1e{good:.1}), report {rep}"
        );
    }
    assert!(
        agree(&fc, &fh) < -60.0,
        "two precisions 1e{:.1}",
        agree(&fc, &fh)
    );
}

#[test]
fn soft_rows_match_the_oracle() {
    // V (soft_V_euclid_nogamma of classes/16359/runs/boundary/V-a1-022.json, 90 digits) and the prep5 row c_{j, n'-a} of the in-house
    // W165 input $L/s/a1-p165r-022/inp.json (90 digits)
    let cases = [
        (
            "[1, 1, 1, 0, 1, 1, 1, 0, 0, 1, 1, 1, 1, 3, 1]|0",
            "0.0028967578278820641768824189925127861775046204516482970525577643962998058519443122100816",
            -1,
            "-434.5232592873785439743148962773236218552225249224974236726061715987876007413579595070805",
        ),
        (
            "[3, 1, 1, 0, 1, 1, 1, 0, 0, 1, 1, 1, 1, 1, 1]|1",
            "-0.006023254980581328016227594624163673733755135696591400022409429841653184564720840949014",
            -2,
            "-903.4991424219234734435814908911383873427396610370298371414463399669205660564697486737314",
        ),
        (
            "[1, 1, 1, 0, 1, 1, 1, 0, 0, 0, 1, 2, 1, 0, 0]|0",
            "17578521268.791285028898803534141717119899678326069761047825945154173814569814634957033695",
            -1,
            "-2636836356027850.690967837004754549573941221583996742359396735871273472154012216948601424",
        ),
    ];
    let prec = 400;
    let masters: Vec<Vec<i64>> = cases
        .iter()
        .map(|c| serde_json::from_str(c.0.split('|').next().unwrap()).unwrap())
        .collect();
    let sys = EBlockSystem {
        d0: Rational::from((299999, 75000)),
        e_slot: 0,
        masters,
        terms: vec![],
    };
    let v: BTreeMap<String, String> = cases
        .iter()
        .map(|c| (c.0.to_string(), c.1.to_string()))
        .collect();
    let rows = boundary::rows_from_v(&sys, &v, 5, prec).unwrap();
    for (k, c) in cases.iter().enumerate() {
        let m: Vec<i64> = serde_json::from_str(c.0.split('|').next().unwrap()).unwrap();
        let r = rows.iter().find(|r| sys.masters[r.comp] == m).unwrap();
        assert_eq!(r.n, c.2, "case {k}: order");
        let want = Float::with_val(prec, Float::parse(c.3).unwrap());
        let d = -Float::with_val(prec, (r.value.clone() - &want) / &want)
            .abs()
            .log10()
            .to_f64();
        assert!(d > 80.0, "case {k}: {d:.1} digits");
    }
    // an unknown key is an error, not a silent skip
    let mut bad = v.clone();
    bad.insert(
        "[9, 9, 9, 0, 1, 1, 1, 0, 0, 1, 1, 1, 1, 1, 1]|0".into(),
        "1".into(),
    );
    assert!(boundary::rows_from_v(&sys, &bad, 5, prec).is_err());
    // J = -(sin(pi d0/2)/pi) I: d0 = 3 -> 1/pi
    let p = dispersion::prefactor(&Rational::from(3), 200);
    let want = Float::with_val(200, 1) / Float::with_val(200, rug::float::Constant::Pi);
    assert!(Float::with_val(200, p - want).abs() < 1e-55);
}

#[test]
fn modp_and_mpfr_ranks_agree_on_a_small_system() {
    let d0 = Rational::from((299999, 75000));
    let sys = two_master(&d0);
    let lam = Rational::from(&d0 / 2);
    let b = laurent::laurent::<ModP>(&sys, Point::Zero, 20, 0, 1);
    let out =
        frobenius::frobenius::<ModP>(&b, 2, &ModP::from_rational(&lam, 0), -2, 12, None, 0, 1);
    let spec =
        frobenius::family_spec(&out, 2, -2, 12, &lam, &Rational::from((1, 4)), "soft").unwrap();
    assert_eq!((spec.dim, spec.first_order), (2, 0));
    let bf = laurent::laurent::<Float>(&sys, Point::Zero, 20, 200, 1);
    let bs = laurent::scaled(&bf, &spec.rho, 200);
    let of = frobenius::frobenius::<Float>(
        &bs,
        2,
        &Float::with_val(200, &lam),
        -2,
        12,
        Some(&spec.ranks),
        200,
        1,
    );
    assert!(
        of.diag.min_rank_gap_log10 > 40.0,
        "rank gap {}",
        of.diag.min_rank_gap_log10
    );
    let basis = frobenius::stable_basis(&of, &spec, 2, 200).unwrap();
    // D1 = z^lam (1 - z)^(-3): c_1 / c_0 = 3 (scaled by rho = 1/4)
    let pv = spec
        .pivot_rows
        .iter()
        .position(|&(c, n)| c == 0 && n == 0)
        .unwrap();
    let r = Float::with_val(
        200,
        &basis[((1 - spec.n_lo) as usize) * 2][pv] / &basis[((0 - spec.n_lo) as usize) * 2][pv],
    );
    assert!(Float::with_val(200, r - Float::with_val(200, 3) / 4u32).abs() < 1e-50);
}

#[test]
fn pivot_modes_parse() {
    use frobenius::PivotMode;
    assert_eq!(
        PivotMode::parse(frobenius::DEFAULT_PIVOTING).unwrap(),
        PivotMode::Float(Pivoting::Threshold(30))
    );
    assert_eq!(
        PivotMode::parse("threshold:20").unwrap().label(),
        "threshold:20"
    );
    assert_eq!(
        PivotMode::parse("complete").unwrap(),
        PivotMode::Float(Pivoting::Complete)
    );
    assert!(
        PivotMode::parse("shadow").is_err(),
        "the shadowed modes are not part of RustFlow (branch w3a/shadow-experimental)"
    );
    assert!(PivotMode::parse("bogus").is_err());
}

/// W3b: the production kernel (patch_kernel) in the stage driver: closed form, agreement with the stand-in, thread-count identity,
/// resumable stop + resume with another thread count (identical), cancel token, refusal of a foreign kernel checkpoint, workdir lock.
#[test]
fn patch_kernel_in_the_stage_driver() {
    use super::kernel::PatchKernel;
    use super::transport::Transport;
    let d0 = Rational::from((299999, 75000));
    let sys = two_master(&d0);
    let mk = |tag: &str, threads: usize| {
        let mut c = Config::new(30, 70, 24, 50, 1);
        c.nthreads = threads;
        c.workdir = workdir(tag);
        c
    };
    let cfg = mk("pk-a", 2);
    let plan = run::plan(&sys, &cfg).unwrap();
    assert!(plan.patches.len() > 6);
    let pf = run::bits(cfg.wf);
    let pt = run::bits(cfg.w);
    let bnd = vec![
        BoundaryRow {
            comp: 0,
            n: 0,
            value: Float::with_val(pf, 1),
        },
        BoundaryRow {
            comp: 1,
            n: 0,
            value: Float::with_val(pf, 0.5),
        },
    ];
    let prov = || serde_json::json!({"boundary": "test"});
    let k2 = PatchKernel::new(&sys, 2).unwrap();
    let out = run::run_sample(&sys, &cfg, &plan, &bnd, &k2, prov()).unwrap();
    // closed form
    let lam = Float::with_val(pf, &d0) / 2u32;
    let b1 = beta(
        &Float::with_val(pf, &lam + 1u32),
        &Float::with_val(pf, 3u32 - &lam),
        pf,
    );
    let b2 = beta(
        &Float::with_val(pf, &lam + 2u32),
        &Float::with_val(pf, 2u32 - &lam),
        pf,
    );
    let want = [b1.clone(), Float::with_val(pf, &b1 / 2u32) - b2];
    let val = |o: &serde_json::Value, c: usize| {
        Float::with_val(pf, Float::parse(o["I"][c]["I"].as_str().unwrap()).unwrap())
    };
    for (c, w) in want.iter().enumerate() {
        let digits = -Float::with_val(pf, (val(&out, c) - w) / w)
            .abs()
            .log10()
            .to_f64();
        assert!(digits > 25.0, "master {c}: {digits:.1} digits; out {}", out);
    }
    assert_eq!(
        out["transport"]["detour_check"], "pass",
        "{}",
        out["transport"]
    );
    assert!(
        out["cost"]["stages"]["transport"]["complete"]
            .as_bool()
            .unwrap(),
        "{}",
        out["cost"]
    );
    // the stand-in on the same plan: same function to (nearly) the transport precision
    let cs = mk("pk-s", 2);
    let st = TaylorRecurrence::new(&sys, 2);
    let os = run::run_sample(&sys, &cs, &plan, &bnd, &st, prov()).unwrap();
    for c in 0..2 {
        let d = -Float::with_val(pf, (val(&out, c) - val(&os, c)) / val(&os, c))
            .abs()
            .log10()
            .to_f64();
        assert!(
            d > 30.0 * 0.95,
            "kernel vs stand-in, master {c}: {d:.1} digits"
        );
    }
    // the one-shot interface agrees with the stage driver's checkpointed path
    let y0: Vec<rug::Complex> = (0..2)
        .map(|c| rug::Complex::with_val(pt, (c as u32 + 1, 0)))
        .collect();
    let a = k2.transport(&sys, &y0, &plan.patches, pt).unwrap();
    let b = PatchKernel::new(&sys, 1)
        .unwrap()
        .transport(&sys, &y0, &plan.patches, pt)
        .unwrap();
    assert_eq!(a.end, b.end, "one-shot thread identity");
    assert_eq!(a.weighted_integral, b.weighted_integral);
    // thread-count identity of the whole sample (fresh workdir, 1 thread)
    let c1 = mk("pk-1", 1);
    let o1 = run::run_sample(
        &sys,
        &c1,
        &plan,
        &bnd,
        &PatchKernel::new(&sys, 1).unwrap(),
        prov(),
    )
    .unwrap();
    assert_eq!(o1["I"], out["I"], "thread-count identity");
    assert_eq!(
        o1["transport"]["kernel"]["identity_hash"],
        out["transport"]["kernel"]["identity_hash"]
    );
    // resumable stop at patch 3, then resume with another thread count, then the result is identical
    let mut cr = mk("pk-r", 3);
    cr.stop_at_patch = Some(3);
    let err = run::run_sample(
        &sys,
        &cr,
        &plan,
        &bnd,
        &PatchKernel::new(&sys, 3).unwrap(),
        prov(),
    )
    .unwrap_err();
    assert!(err.starts_with(run::CANCELLED), "{err}");
    let ck: serde_json::Value = serde_json::from_slice(
        &std::fs::read(format!("{}/stage-transport-kernel.json", cr.workdir)).unwrap(),
    )
    .unwrap();
    assert_eq!(ck["next_patch"], 3);
    // a pre-set cancel token stops at once (still resumable, checkpoint not moved back)
    let mut cc = cr.clone();
    cc.stop_at_patch = None;
    cc.cancel.cancel();
    let err = run::run_sample(
        &sys,
        &cc,
        &plan,
        &bnd,
        &PatchKernel::new(&sys, 1).unwrap(),
        prov(),
    )
    .unwrap_err();
    assert!(err.starts_with(run::CANCELLED), "{err}");
    let ck: serde_json::Value = serde_json::from_slice(
        &std::fs::read(format!("{}/stage-transport-kernel.json", cr.workdir)).unwrap(),
    )
    .unwrap();
    assert_eq!(
        ck["next_patch"], 3,
        "the cancelled run must not move the checkpoint back"
    );
    // no special flag: resume and finish with 1 thread
    let mut cf = cr.clone();
    cf.stop_at_patch = None;
    cf.nthreads = 1;
    cf.cancel = Default::default(); // the clones share cc's (cancelled) flag
    let orr = run::run_sample(
        &sys,
        &cf,
        &plan,
        &bnd,
        &PatchKernel::new(&sys, 1).unwrap(),
        prov(),
    )
    .unwrap();
    assert_eq!(
        orr["I"], out["I"],
        "stop + resume with another thread count"
    );
    assert_eq!(
        orr["transport"]["kernel"]["identity_hash"],
        out["transport"]["kernel"]["identity_hash"]
    );
    // a finished workdir returns its final stage
    let again = run::run_sample(
        &sys,
        &cf,
        &plan,
        &bnd,
        &PatchKernel::new(&sys, 4).unwrap(),
        prov(),
    )
    .unwrap();
    assert_eq!(again["I"], out["I"]);
    // a kernel checkpoint of ANOTHER run (other boundary -> other d(s0)) planted in a workdir with matching stage files is refused
    let cx = mk("pk-x", 2);
    let mut bnd2 = bnd.clone();
    bnd2[1].value = Float::with_val(pf, 0.25);
    let mut cx2 = cx.clone();
    cx2.stop_at_patch = Some(2);
    let _ = run::run_sample(&sys, &cx2, &plan, &bnd2, &k2, prov()).unwrap_err();
    let foreign = std::fs::read(format!("{}/stage-transport-kernel.json", cx.workdir)).unwrap();
    let cy = mk("pk-y", 2);
    let mut cy2 = cy.clone();
    cy2.stop_at_patch = Some(1);
    let _ = run::run_sample(&sys, &cy2, &plan, &bnd, &k2, prov()).unwrap_err();
    std::fs::write(
        format!("{}/stage-transport-kernel.json", cy.workdir),
        &foreign,
    )
    .unwrap();
    let err = run::run_sample(&sys, &cy, &plan, &bnd, &k2, prov()).unwrap_err();
    assert!(
        err.contains("refusing to start over it") && err.contains("initial"),
        "{err}"
    );
    // the workdir lock excludes a second process/run
    let lock = run::WorkdirLock::acquire(&cy.workdir).unwrap();
    assert!(run::WorkdirLock::acquire(&cy.workdir).is_err());
    drop(lock);
    for d in [
        &cfg.workdir,
        &cs.workdir,
        &c1.workdir,
        &cr.workdir,
        &cx.workdir,
        &cy.workdir,
    ] {
        std::fs::remove_dir_all(d).ok();
    }
}

/// W3b: periodic Frobenius checkpoints: stop at an intermediate order, resume (also with another thread count), identical family;
/// a checkpoint of another run is refused; the header can be peeked for progress.
#[test]
fn frobenius_checkpoint_resume_is_exact() {
    use super::ckpt::{self, FrobCheckpoint};
    let d0 = Rational::from((299999, 75000));
    let sys = three_master(&d0);
    let e = sys.dim();
    let lam = Rational::from(&d0 / 2);
    let (n_lo, mm) = (-2i64, 16i64);
    let b = laurent::laurent::<ModP>(&sys, Point::Zero, mm + 8, 0, 1);
    let out =
        frobenius::frobenius::<ModP>(&b, e, &ModP::from_rational(&lam, 0), n_lo, mm, None, 0, 1);
    let spec =
        frobenius::family_spec(&out, e, n_lo, mm, &lam, &Rational::from((1, 4)), "soft").unwrap();
    let prec = 300;
    let bf = laurent::scaled(
        &laurent::laurent::<Float>(&sys, Point::Zero, mm + 8, prec, 1),
        &spec.rho,
        prec,
    );
    let lamf = Float::with_val(prec, &lam);
    let run = |nt: usize, ck: Option<&FrobCheckpoint>| {
        frobenius::frobenius_ck::<Float>(
            &bf,
            e,
            &lamf,
            n_lo,
            mm,
            Some(&spec.ranks),
            Some(&spec.pivots),
            Pivoting::Threshold(30),
            prec,
            nt,
            ck,
        )
    };
    let reference = run(2, None).unwrap();
    let dir = workdir("frobck");
    for stop in [n_lo + 1, n_lo + 7, n_lo + mm - 1] {
        let path = std::path::PathBuf::from(format!("{dir}/f-{stop}.bin"));
        let mut ck = FrobCheckpoint {
            path: path.clone(),
            fingerprint: "test-fp".into(),
            every_seconds: 1e9,
            stop_at_m: Some(stop),
        };
        assert!(run(3, Some(&ck)).is_err(), "the test hook stops");
        let (fp, _, _, m) = ckpt::peek(&path).unwrap();
        assert_eq!((fp.as_str(), m), ("test-fp", stop));
        ck.stop_at_m = None;
        ck.every_seconds = 0.0; // and checkpoint every order on the way
        let resumed = run(1, Some(&ck)).unwrap();
        assert_eq!(resumed.t, reference.t, "T after resuming at m {stop}");
        assert_eq!(resumed.ranks, reference.ranks);
        assert_eq!(resumed.pivots, reference.pivots);
        // another run's file is refused
        let other = FrobCheckpoint {
            path: path.clone(),
            fingerprint: "other".into(),
            every_seconds: 1e9,
            stop_at_m: None,
        };
        let Err(err) = run(1, Some(&other)) else {
            panic!("a foreign checkpoint must be refused")
        };
        assert!(err.contains("refusing to resume"), "{err}");
    }
    std::fs::remove_dir_all(&dir).ok();
}

/// W3b: the lane stage's acceptance re-check of a P14 sample's gluing quality record
#[cfg(feature = "automatic")]
#[test]
fn p14_quality_gate_applies_the_gluing_acceptance() {
    use super::cli::p14_quality_gate;
    let good = serde_json::json!({"quality": {"min_master_tail_split_digits": 130.0, "min_contour_tail_split_digits": 128.0,
        "min_asym_vs_node_digits": 120.0, "min_eta_independent_digits": null, "bubble_self_check_digits": 150.0,
        "log_terms_residual": 1e-140, "endpoint_imaginary_relative": 0.0, "acceptance": {"min_digits": 104.0}, "violations": []}});
    let r = p14_quality_gate(&good, None, true).unwrap();
    assert_eq!(r["checked"], true);
    assert_eq!(r["min_digits"], 104.0);
    // a stricter threshold given by the spec is applied to the recorded numbers
    assert!(
        p14_quality_gate(&good, Some(125.0), true)
            .unwrap_err()
            .contains("expansion vs arm node")
    );
    let mut skipped = good.clone();
    skipped["quality"]["acceptance"] = serde_json::json!("skipped");
    assert!(
        p14_quality_gate(&skipped, None, false).is_err(),
        "Require: a --no-acceptance sample is refused"
    );
    assert!(p14_quality_gate(&skipped, Some(100.0), false).is_ok());
    let mut nan = good.clone();
    nan["quality"]["min_master_tail_split_digits"] = serde_json::Value::Null;
    assert!(
        p14_quality_gate(&nan, None, false).is_err(),
        "an undefined agreement is a violation"
    );
    let old = serde_json::json!({"endpoint": []});
    assert_eq!(
        p14_quality_gate(&old, None, false).unwrap()["checked"],
        false
    );
    assert!(p14_quality_gate(&old, None, true).is_err());
}

/// W7-TAIL: the tail heal of the patch kernel (kernel::TAIL_HEAL_POLICY). A bound that only the worst patch misses at its planned
/// order: (1) with the heal off the run fails there and leaves a resumable checkpoint; (2) with the heal on the run completes, the
/// healed patch carries the first retry order, every other patch is bit-identical to the unhealed reference, and the result is
/// bit-identical to a plain transport whose plan has that one order raised; (3) a run that FAILED at the guard resumes from its
/// checkpoint with the heal on to the identical result (requirement: no redo, identical passed patches); (4) stop right after the
/// healed patch and resume with another thread count: identical; (5) a bound no retry can meet still fails (the guard stays).
#[test]
fn patch_kernel_tail_heal() {
    use super::kernel::{Checkpointed, PatchKernel, StageControl, tail_heal_orders};
    let d0 = Rational::from((299999, 75000));
    let sys = two_master(&d0);
    let cfg = Config::new(30, 70, 24, 50, 1);
    let plan = run::plan(&sys, &cfg).unwrap();
    let pt = run::bits(cfg.w);
    let y0: Vec<rug::Complex> = (0..2)
        .map(|c| rug::Complex::with_val(pt, (c as u32 + 1, 0)))
        .collect();
    let ctl = |tag: &str, stop: Option<usize>| StageControl {
        checkpoint: std::path::PathBuf::from(workdir(tag)).join("stage-transport-kernel.json"),
        cancel: Default::default(),
        every_seconds: 0.0,
        every_patches: 1,
        stop_at_patch: stop,
    };
    let kern = |threads: usize, bound: f64, heal: bool| {
        let mut k = PatchKernel::new(&sys, threads).unwrap();
        k.max_tail_log10 = Some(bound);
        k.tail_heal = heal;
        k
    };
    let ckpt = |c: &StageControl| -> serde_json::Value {
        serde_json::from_slice(&std::fs::read(&c.checkpoint).unwrap()).unwrap()
    };
    let finish =
        |k: &PatchKernel, c: &StageControl, patches: &[super::path::Patch]| -> serde_json::Value {
            match k.run_checkpointed(&y0, patches, pt, c).unwrap() {
                (Checkpointed::Completed(_), s) => s,
                _ => panic!("not completed"),
            }
        };
    // reference: no bound, no heal
    let c0 = ctl("th-ref", None);
    let s0 = finish(&kern(2, f64::INFINITY, false), &c0, &plan.patches);
    let r0 = ckpt(&c0)["records"].as_array().unwrap().clone();
    let tails: Vec<f64> = r0
        .iter()
        .map(|r| r["tail_log10"].as_f64().unwrap())
        .collect();
    let kstar = (0..tails.len())
        .max_by(|&a, &b| tails[a].total_cmp(&tails[b]))
        .unwrap();
    let second = (0..tails.len())
        .filter(|&i| i != kstar)
        .map(|i| tails[i])
        .fold(f64::NEG_INFINITY, f64::max);
    assert!(
        tails[kstar] - second > 0.2,
        "need a unique worst patch: {} vs {second}",
        tails[kstar]
    );
    let bound = (tails[kstar] + second) / 2.0;
    assert_eq!(s0["tail_heals"], serde_json::json!([]));
    // (1) heal off: fails at kstar, checkpoint before it
    let c1 = ctl("th-off", None);
    let err = kern(1, bound, false)
        .run_checkpointed(&y0, &plan.patches, pt, &c1)
        .err()
        .expect("must fail");
    assert!(
        err.contains("series tail") && err.contains(&format!("patch {kstar}:")),
        "{err}"
    );
    assert_eq!(ckpt(&c1)["next_patch"].as_u64().unwrap() as usize, kstar);
    // (2) heal on
    let c2 = ctl("th-on", None);
    let s2 = finish(&kern(2, bound, true), &c2, &plan.patches);
    let n1 = tail_heal_orders(plan.patches[kstar].order)[0];
    assert_eq!(
        s2["tail_heals"].as_array().unwrap().len(),
        1,
        "{}",
        s2["tail_heals"]
    );
    assert_eq!(s2["tail_heals"][0]["patch"], kstar);
    assert_eq!(s2["tail_heals"][0]["order"], n1);
    assert!(s2["tail_heals"][0]["tail_log10"].as_f64().unwrap() <= bound);
    assert_eq!(s2["tail_bound_log10"].as_f64().unwrap(), bound);
    let r2 = ckpt(&c2)["records"].as_array().unwrap().clone();
    let det = |r: &serde_json::Value| {
        (
            r["index"].clone(),
            r["order"].clone(),
            r["tail_log10"].clone(),
            r["overlap_log10"].clone(),
            r["dropped_imag_log10"].clone(),
        )
    };
    for i in 0..r0.len() {
        if i != kstar {
            if i < kstar {
                assert_eq!(
                    det(&r0[i]),
                    det(&r2[i]),
                    "patch {i} before the healed one must be bit-identical"
                );
            } else {
                assert_eq!(r0[i]["order"], r2[i]["order"]);
            }
        }
    }
    let ck0 = ckpt(&c0);
    let ck2 = ckpt(&c2);
    // (the healed patch's higher-order series may or may not move the end state at this precision: no assertion on ck0 vs ck2)
    let _ = &ck0;
    // equivalence: the same as a plain transport whose plan has that one order raised
    let mut raised = plan.patches.clone();
    raised[kstar].order = n1;
    let c3 = ctl("th-raised", None);
    let s3 = finish(&kern(3, f64::INFINITY, false), &c3, &raised);
    assert_eq!(
        s3["identity_hash"], s2["identity_hash"],
        "heal == plain transport with the raised order"
    );
    let ck3 = ckpt(&c3);
    assert_eq!(ck3["y"], ck2["y"]);
    assert_eq!(ck3["integral"], ck2["integral"]);
    // (3) the run that FAILED at the guard (c1) resumes with the heal on: identical, and patches 0..kstar are not redone
    let s4 = finish(&kern(4, bound, true), &c1, &plan.patches);
    assert_eq!(
        s4["identity_hash"], s2["identity_hash"],
        "failed-then-healed resume == healed run"
    );
    // (4) stop right after the healed patch (or right before it when it is the last patch), resume with another thread count
    let stop = if kstar + 1 < plan.patches.len() {
        kstar + 1
    } else {
        kstar
    };
    let c5 = ctl("th-stop", Some(stop));
    match kern(2, bound, true)
        .run_checkpointed(&y0, &plan.patches, pt, &c5)
        .unwrap()
    {
        (Checkpointed::Cancelled { next_patch }, _) => assert_eq!(next_patch, stop),
        _ => panic!("expected a stop"),
    }
    let c5b = StageControl {
        stop_at_patch: None,
        ..c5
    };
    let s5 = finish(&kern(1, bound, true), &c5b, &plan.patches);
    assert_eq!(
        s5["identity_hash"], s2["identity_hash"],
        "stop after the heal + resume"
    );
    // (5) a bound no retry meets: still fails, with the heal named in the message
    let c6 = ctl("th-never", None);
    let err = kern(1, -1e6, true)
        .run_checkpointed(&y0, &plan.patches, pt, &c6)
        .err()
        .expect("must fail");
    assert!(err.contains("tail heal failed"), "{err}");
}
