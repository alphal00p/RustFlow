//! Explicit chart benchmark on captured production transports (never part of
//! the default test run).
//!
//! `RUSTFLOW_CHART_CAPTURES` names a directory of snapshots written by
//! [`super::transport_capture::write`]. Each snapshot is replayed once to
//! collect its accepted charts; every chart is then rebuilt piece by piece and
//! each piece is timed on the thread CPU clock (best of
//! `RUSTFLOW_CHART_REPS`, default 3):
//!
//! - `rows`: translating and normalizing the source rows to the center;
//! - `kernel`: the Taylor recurrence on those rows (MPFR kernel);
//! - `fixed`: the same recurrence in fixed-width arithmetic, including the
//!   conversions from and to MPFR numbers;
//! - `cert`: the recurrence certificate (`recurrence::Certificate::new`);
//! - `cond`: the conditioning chart;
//! - `trial`: one complete trial (tail, endpoint and midpoint defects, the
//!   whole-segment bound and the conditioning check) at the accepted step.
//!
//! `transport_s` replays the whole transport with the fixed-width generator,
//! `mpfr_transport_s` with the MPFR kernel. With `RUSTFLOW_CHART_ONLY=kernel`
//! (or `fixed`) only that recurrence runs, repeatedly, for a clean profile of
//! the generator; `cert` does the same for the recurrence certificate.
//! `RUSTFLOW_CHART_ORDER` replays the transports at another Taylor order,
//! `RUSTFLOW_BALL_CERTIFICATE=1` keeps the certificate's Taylor shifts and
//! tails in MPFR balls, and `RUSTFLOW_SKIP_CERT_PROPOSAL=1` starts each chart
//! from the tail and pole proposals only, while `RUSTFLOW_PREDICTION_MARGIN`
//! (such as `-16`) aims the high-order tail of the certificate's prediction
//! at that log2 fraction of the budget; `RUSTFLOW_MPFR_CONDITIONING=1`
//! evaluates the conditioning check in MPFR balls and
//! `RUSTFLOW_MPFR_HORNER=1` the Taylor values and derivatives of the trials
//! in the MPFR kernel. `RUSTFLOW_CHART_VALUES`
//! names a directory for the transported endpoint values, one
//! `<capture>.values` file of `re im` lines per capture, to compare two
//! replays.
use super::*;

fn thread_seconds() -> f64 {
    let mut t = libc::timespec {
        tv_sec: 0,
        tv_nsec: 0,
    };
    // SAFETY: a valid out-pointer for the calling thread's CPU clock.
    unsafe { libc::clock_gettime(libc::CLOCK_THREAD_CPUTIME_ID, &mut t) };
    t.tv_sec as f64 + t.tv_nsec as f64 * 1e-9
}

fn best<R>(reps: usize, mut f: impl FnMut() -> R) -> (f64, R) {
    let mut best = f64::INFINITY;
    let mut last = None;
    for _ in 0..reps.max(1) {
        let start = thread_seconds();
        let r = f();
        best = best.min(thread_seconds() - start);
        last = Some(r);
    }
    (best, last.unwrap())
}

/// Complex multiply-adds of the recurrence at this order, split by whether
/// either factor is real (two real products instead of four).
fn kernel_terms(rows: &[NormalizedTaylorRow], y: &[Vec<C>], order: usize) -> (u64, u64) {
    let (mut real, mut complex) = (0u64, 0u64);
    for k in 0..order {
        for row in rows {
            let row = &row.polynomials;
            for (column, coefficients) in &row.entries {
                for (l, a) in coefficients.iter().enumerate().take(k + 1) {
                    if a.re.is_zero() && a.im.is_zero() {
                        continue;
                    }
                    let b = &y[k - l][*column];
                    if a.im.is_zero() || b.im.is_zero() {
                        real += 1;
                    } else {
                        complex += 1;
                    }
                }
            }
            for a in row.denominator.iter().skip(1).take(k) {
                if !(a.re.is_zero() && a.im.is_zero()) {
                    if a.im.is_zero() {
                        real += 1;
                    } else {
                        complex += 1;
                    }
                }
            }
        }
    }
    (real, complex)
}

#[derive(Default)]
struct Split {
    charts: usize,
    rows: f64,
    kernel: f64,
    fixed: f64,
    cert: f64,
    cond: f64,
    trial: f64,
    transport: f64,
    mpfr_transport: f64,
    real_terms: u64,
    complex_terms: u64,
    order: usize,
    /// Charts the fixed-width generator declined (left to the MPFR kernel).
    declined: usize,
}

fn replay(path: &std::path::Path, reps: usize, only: Option<&str>) -> Result<(usize, u32, Split)> {
    let captured = transport_capture::read(path)?;
    let system = &captured.system;
    let p = system.p;
    let n = system.dimension();
    // `RUSTFLOW_CHART_ORDER` replays the transport at another Taylor order.
    let mut options = captured.options.clone();
    if let Some(order) = std::env::var("RUSTFLOW_CHART_ORDER")
        .ok()
        .and_then(|o| o.parse().ok())
    {
        options.series_order = order;
    }
    let options = &options;
    // `RUSTFLOW_BALL_CERTIFICATE=1` keeps the certificate in MPFR balls.
    let balls = std::env::var("RUSTFLOW_BALL_CERTIFICATE").is_ok_and(|v| v == "1");
    recurrence::FORCE_BALL_CERTIFICATE.with(|force| force.set(balls));
    // `RUSTFLOW_SKIP_CERT_PROPOSAL=1` keeps the tail and pole proposals only.
    let skip = std::env::var("RUSTFLOW_SKIP_CERT_PROPOSAL").is_ok_and(|v| v == "1");
    SKIP_CERTIFIED_PROPOSAL.with(|flag| flag.set(skip));
    // `RUSTFLOW_PREDICTION_MARGIN=-16` predicts at 2^-16 of the budget.
    let margin = std::env::var("RUSTFLOW_PREDICTION_MARGIN")
        .ok()
        .and_then(|v| v.parse::<f64>().ok());
    recurrence::PREDICTION_MARGIN.with(|cell| cell.set(margin));
    // `RUSTFLOW_MPFR_CONDITIONING=1` keeps the conditioning check in MPFR balls.
    let mpfr = std::env::var("RUSTFLOW_MPFR_CONDITIONING").is_ok_and(|v| v == "1");
    conditioning::FORCE_MPFR_CONDITIONING.with(|force| force.set(mpfr));
    // `RUSTFLOW_MPFR_HORNER=1` keeps the Taylor values and derivatives in MPFR.
    let mpfr = std::env::var("RUSTFLOW_MPFR_HORNER").is_ok_and(|v| v == "1");
    FORCE_MPFR_HORNER.with(|force| force.set(mpfr));
    let context = RunContext::default();
    let transport = |mpfr: bool| -> Result<(f64, Vec<TaylorSegment>)> {
        let mut segments = Vec::new();
        FORCE_MPFR_RECURRENCE.with(|force| force.set(mpfr));
        let start = thread_seconds();
        let result = transport_series(
            system,
            &captured.boundary,
            &captured.waypoints,
            options,
            &context,
            Some(&mut segments),
        );
        let seconds = thread_seconds() - start;
        FORCE_MPFR_RECURRENCE.with(|force| force.set(false));
        let result = result?;
        if let Ok(directory) = std::env::var("RUSTFLOW_CHART_VALUES") {
            let stem = path
                .file_stem()
                .and_then(|s| s.to_str())
                .unwrap_or("capture");
            let suffix = if mpfr { "-mpfr" } else { "" };
            let lines = result
                .values
                .iter()
                .map(|v| {
                    let digits = |x: &Float| x.as_raw().to_string_radix(10, None);
                    format!("{} {}\n", digits(&v.re), digits(&v.im))
                })
                .collect::<String>();
            std::fs::write(format!("{directory}/{stem}{suffix}.values"), lines)
                .map_err(|e| crate::Error::InvalidInput(format!("chart values: {e}")))?;
        }
        Ok((seconds, segments))
    };
    let (mpfr_transport, _) = if only.is_none() {
        transport(true)?
    } else {
        (0.0, Vec::new())
    };
    let (seconds, segments) = transport(false)?;
    let mut split = Split {
        transport: seconds,
        mpfr_transport,
        ..Default::default()
    };
    let tolerance = p.tolerance(transport_check_digits(p, options));
    for segment in &segments {
        if !matches!(segment.coordinate, TaylorCoordinate::Identity) || segment.pade.is_some() {
            continue;
        }
        let center = &segment.center;
        let values = &segment.coefficients[0];
        let order = segment.coefficients.len() - 1;
        split.charts += 1;
        split.order += order;
        let (t, rows) = best(reps, || system.normalized_rows(center, order).unwrap());
        split.rows += t;
        if only == Some("cert") {
            let generated = system.taylor_recurrence(center, values, order, 1)?;
            let (t, _) = best(reps, || {
                recurrence::Certificate::new(
                    p,
                    &system.exact_source_rows,
                    center,
                    &generated,
                    &context.cancellation,
                )
                .unwrap()
            });
            split.cert += t;
            continue;
        }
        if only != Some("fixed") {
            let (t, _) = best(reps, || {
                let zero = p.zero();
                let mut y = vec![vec![zero.clone(); n]; order + 1];
                let mut derivative = vec![vec![zero; n]; order];
                y[0] = values.to_vec();
                recurrence_kernel(p, &rows, n, 1, order, &mut y, &mut derivative);
                (y, derivative)
            });
            split.kernel += t;
        }
        if only != Some("kernel") {
            let (t, fixed) = best(reps, || fixed_recurrence(p, &rows, n, 1, order, values));
            split.fixed += t;
            split.declined += usize::from(fixed.is_none());
        }
        if only.is_some() {
            continue;
        }
        let y = &segment.coefficients;
        let (real, complex) = kernel_terms(&rows, y, order);
        split.real_terms += real;
        split.complex_terms += complex;
        let generated = system.taylor_recurrence(center, values, order, 1)?;
        let (t, _) = best(reps, || {
            recurrence::Certificate::new(
                p,
                &system.exact_source_rows,
                center,
                &generated,
                &context.cancellation,
            )
            .unwrap()
        });
        split.cert += t;
        let (t, conditioning) = best(reps, || ConditioningChart::new(p, y).unwrap());
        split.cond += t;
        let delta = p.sub(&segment.end, center);
        // A fresh chart per repetition, since trials cache their complete
        // residual; only the trial itself is timed.
        let mut trial_best = f64::INFINITY;
        for _ in 0..reps.max(1) {
            let (coefficients, chart) =
                system.identity_transport_chart(center, values, order, &(), options, &context)?;
            let trial = StepTrial {
                system,
                chart: &chart,
                coordinate: &TaylorCoordinate::Identity,
                center,
                delta: &delta,
                target: &segment.end,
                coefficients: &coefficients,
                tolerance: &tolerance,
                conditioning: &conditioning,
                conditioning_digits: options.digits,
                pade: None,
                context: &context,
                retained_bytes: 0,
            };
            let mut rejection = String::new();
            let mut diagnostics = FlowDiagnostics::default();
            let start = thread_seconds();
            trial.evaluate(&delta, &mut rejection, &mut diagnostics, false)?;
            trial_best = trial_best.min(thread_seconds() - start);
        }
        split.trial += trial_best;
    }
    Ok((n, p.bits, split))
}

#[test]
#[ignore = "benchmark: set RUSTFLOW_CHART_CAPTURES to a directory of transport snapshots"]
fn chart_split_on_captured_transports() {
    let Ok(directory) = std::env::var("RUSTFLOW_CHART_CAPTURES") else {
        return;
    };
    let reps = std::env::var("RUSTFLOW_CHART_REPS")
        .ok()
        .and_then(|r| r.parse().ok())
        .unwrap_or(3);
    let only = std::env::var("RUSTFLOW_CHART_ONLY").ok();
    let mut paths = std::fs::read_dir(&directory)
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .filter(|path| path.extension().is_some_and(|e| e == "json"))
        .collect::<Vec<_>>();
    paths.sort();
    println!(
        "file n bits charts order transport_s mpfr_transport_s rows_ms kernel_ms fixed_ms cert_ms cond_ms trial_ms real_terms complex_terms declined (per chart)"
    );
    for path in paths {
        match replay(&path, reps, only.as_deref()) {
            Ok((n, bits, s)) => {
                let c = s.charts.max(1) as f64;
                println!(
                    "{} {n} {bits} {} {:.1} {:.3} {:.3} {:.3} {:.3} {:.3} {:.3} {:.3} {:.3} {:.0} {:.0} {}",
                    path.file_name().unwrap().to_string_lossy(),
                    s.charts,
                    s.order as f64 / c,
                    s.transport,
                    s.mpfr_transport,
                    1e3 * s.rows / c,
                    1e3 * s.kernel / c,
                    1e3 * s.fixed / c,
                    1e3 * s.cert / c,
                    1e3 * s.cond / c,
                    1e3 * s.trial / c,
                    s.real_terms as f64 / c,
                    s.complex_terms as f64 / c,
                    s.declined,
                );
            }
            Err(error) => println!("{} failed: {error}", path.display()),
        }
    }
}
