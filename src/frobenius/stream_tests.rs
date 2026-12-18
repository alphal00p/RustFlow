//! A streamed basis gives its consumers what the full basis gives them: the
//! same exponents, the same prefix and the same point values bit for bit
//! with the MPFR digest sums (within their bound with the fixed-width sums
//! of real orders, and at real coordinates in `(0, 1]`, where the full basis
//! takes its real Horner form), and a source-defect check with the same
//! omitted powers whose evaluated parts agree to the working precision.
use super::*;
use crate::frobenius::defect::{DefectRows, defect_report};
pub(crate) use stream::fixed::tests::assert_point_sums;

pub(crate) fn same(a: &C, b: &C) -> bool {
    a.re == b.re && a.im == b.im && a.re.prec() == b.re.prec() && a.im.prec() == b.im.prec()
}

pub(crate) fn same_matrix(a: &[Vec<C>], b: &[Vec<C>]) -> bool {
    a.len() == b.len()
        && a.iter()
            .zip(b)
            .all(|(x, y)| x.len() == y.len() && x.iter().zip(y).all(|(u, v)| same(u, v)))
}

/// Systems with a nontrivial basis transformation, resonances, Jordan
/// blocks and eigenspaces of several columns.
pub(crate) fn systems() -> Vec<(DifferentialSystem, Option<Symbol>)> {
    let mut systems = super::super::reuse_tests::fixtures();
    systems.extend(super::super::recurrence::stepped_tests::fixtures());
    systems
}

pub(crate) fn samples(parameter: Option<Symbol>, p: Precision) -> Vec<ahash::HashMap<Atom, C>> {
    super::super::recurrence::stepped_tests::samples(parameter, p)
}

/// Run `body` with real orders summed in the MPFR digest registers.
pub(crate) fn with_mpfr_digest<T>(body: impl FnOnce() -> T) -> T {
    stream::hooks::MPFR_DIGEST.with(|switch| switch.set(true));
    let out = body();
    stream::hooks::MPFR_DIGEST.with(|switch| switch.set(false));
    out
}

pub(crate) fn fixed_terms() -> usize {
    stream::hooks::FIXED_TERMS.with(std::cell::Cell::get)
}

#[test]
fn streamed_consumers_see_the_full_basis() -> Result<()> {
    with_mpfr_digest(|| consumers(false))
}

#[test]
fn fixed_width_digest_sums_are_within_their_bound_of_the_full_basis() -> Result<()> {
    consumers(true)
}

/// Point values against the full basis: the same bits for the MPFR digest,
/// the bound of [`stream::fixed::tests::assert_point_sums`] for the
/// fixed-width one.
#[allow(clippy::too_many_arguments)]
pub(crate) fn assert_points(
    fixed: bool,
    label: &str,
    q: Precision,
    values: &[Vec<C>],
    expected: &[Vec<C>],
    basis: &FrobeniusBasis,
    z: &C,
    parameters: &ahash::HashMap<Atom, C>,
    orders: std::ops::Range<usize>,
) {
    if fixed {
        stream::fixed::tests::assert_point_sums(label, q, values, basis, z, parameters, orders);
    } else {
        assert!(same_matrix(values, expected), "{label}");
    }
}

fn consumers(fixed: bool) -> Result<()> {
    let context = RunContext::default();
    let mut transformed = 0;
    let mut defects = 0;
    let mut horner = 0;
    for (index, (system, parameter)) in systems().into_iter().enumerate() {
        let prepared = system.prepare_frobenius(&context)?;
        for (digits, order) in [(40, 8), (60, 24)] {
            let p = Precision::decimal(digits)?;
            let w = Precision { bits: p.bits + 64 };
            for values in samples(parameter, p) {
                let label = format!("system {index}, {digits} digits, order {order}, {values:?}");
                let full = prepared.evaluate_with_fixed_sums(p, &values, order, &context)?;
                let stream = prepared
                    .stream(p, &values, order, &context)?
                    .expect("the transformation evaluates");
                let exponents = stream.exponents();
                assert_eq!(
                    exponents,
                    full.columns.iter().map(|c| c.exponent.clone()).collect::<Vec<_>>(),
                    "{label}"
                );
                assert!(full.columns.iter().all(|c| c.coefficients.len() == stream.len()), "{label}");
                if stream.len() > order + 1 {
                    transformed += 1;
                }
                let wide = values
                    .iter()
                    .map(|(k, v)| (k.clone(), C::new(w.real(0) + &v.re, w.real(0) + &v.im)))
                    .collect::<ahash::HashMap<_, _>>();
                let z = C::new(p.real(1) / 7, p.real(1) / 11);
                let far = C::new(p.real(-1) / 5, p.real(1) / 9);
                // Real coordinates where the full basis takes its real
                // Horner form, inside the unit disk and on its edge.
                let real = C::new(p.real(1) / 3, p.real(0));
                let one = C::new(p.real(1), p.real(0));
                let cut = order / 2;
                let compiled = system.compile(p, &values)?;
                let top = DefectRows::top_orders_at_origin(&compiled.polynomial_rows);
                assert_eq!(top, DefectRows::at_origin(p, &compiled.polynomial_rows).top_orders());
                let mut digest = stream::Digest::new(
                    exponents,
                    3,
                    vec![
                        stream::PointRequest {
                            precision: p,
                            parameters: values.clone(),
                            z: z.clone(),
                            cut: None,
                        },
                        stream::PointRequest {
                            precision: p,
                            parameters: values.clone(),
                            z: far.clone(),
                            cut: Some(cut),
                        },
                        stream::PointRequest {
                            precision: w,
                            parameters: wide.clone(),
                            z: C::new(w.real(0) + &z.re, w.real(0) + &z.im),
                            cut: None,
                        },
                        stream::PointRequest {
                            precision: p,
                            parameters: values.clone(),
                            z: real.clone(),
                            cut: None,
                        },
                        stream::PointRequest {
                            precision: p,
                            parameters: values.clone(),
                            z: one.clone(),
                            cut: Some(cut),
                        },
                    ],
                    vec![
                        stream::DefectRequest {
                            precision: p,
                            parameters: values.clone(),
                            z: z.clone(),
                            top,
                        },
                        stream::DefectRequest {
                            precision: p,
                            parameters: values.clone(),
                            z: real.clone(),
                            top,
                        },
                    ],
                );
                let before = fixed_terms();
                stream.run(&mut digest)?;
                assert_eq!(fixed_terms() > before, fixed, "{label}: the fixed-width sums ran");
                digest.validate()?;
                let orders = digest.len();
                assert_eq!(orders, full.columns[0].coefficients.len(), "{label}");
                // Point values: the same operations in the same order, or
                // the fixed-width sums within their bound.
                let check = |q: Precision,
                             values: &[Vec<C>],
                             expected: &[Vec<C>],
                             basis: &FrobeniusBasis,
                             at: &C,
                             parameters: &ahash::HashMap<Atom, C>,
                             range: std::ops::Range<usize>| {
                    assert_points(fixed, &label, q, values, expected, basis, at, parameters, range)
                };
                check(p, &digest.matrix(0)?, &full.evaluate(&z, &values)?, &full, &z, &values, 0..orders);
                let (low, high) = full.evaluate_split(&far, &values, cut)?;
                let (a, b) = digest.split(1)?;
                check(p, &a, &low, &full, &far, &values, 0..cut);
                check(p, &b, &high, &full, &far, &values, cut..orders);
                let mut fine = full.clone();
                fine.precision = w;
                let lifted = C::new(w.real(0) + &z.re, w.real(0) + &z.im);
                check(w, &digest.matrix(2)?, &fine.evaluate(&lifted, &wide)?, &fine, &lifted, &wide, 0..orders);
                // At real coordinates both digests sum the power form, not
                // the full basis' Horner form: the streamed values and the
                // Horner values are each within the bound of the exact sum.
                let bound = |sums: &[Vec<C>], at: &C, range: std::ops::Range<usize>| {
                    stream::fixed::tests::assert_point_sums(&label, p, sums, &full, at, &values, range)
                };
                bound(&digest.matrix(3)?, &real, 0..orders);
                // The full basis took its real Horner form there.
                let log = p.log(&real);
                if full.columns.iter().all(|column| {
                    let power = p.exp(&p.mul(&log, &p.eval(&column.exponent, &values).unwrap()));
                    super::super::evaluate::real_column(p, &real, &log, &power, column).is_some()
                }) {
                    horner += 1;
                }
                bound(&full.evaluate(&real, &values)?, &real, 0..orders);
                let (a, b) = digest.split(4)?;
                let (low, high) = full.evaluate_split(&one, &values, cut)?;
                bound(&a, &one, 0..cut);
                bound(&b, &one, cut..orders);
                bound(&low, &one, 0..cut);
                bound(&high, &one, cut..orders);
                // The prefix: the first orders of every column.
                let prefix = digest.prefix(p);
                for (x, y) in prefix.columns.iter().zip(&full.columns) {
                    assert_eq!(x.exponent, y.exponent, "{label}");
                    assert_eq!(x.coefficients.len(), 3.min(y.coefficients.len()), "{label}");
                    for (u, v) in x.coefficients.iter().zip(&y.coefficients) {
                        assert!(same_matrix(u, v), "{label}");
                    }
                }
                // The source defect of the solution matched to unit values
                // at the point, and of a sparse set of constants, at a
                // complex and at a real coordinate.
                let rows = DefectRows::at_origin(p, &compiled.polynomial_rows);
                let ones = vec![p.i(1); full.columns.len()];
                for (index, at) in [(0, &z), (1, &real)] {
                let matched = full.match_values(at, &ones, &values)?;
                let mut sparse = vec![p.zero(); full.columns.len()];
                sparse[0] = p.i(3);
                for constants in [matched, sparse] {
                    for tolerance in [p.tolerance(digits / 2), p.tolerance(4)] {
                        let expected =
                            defect_report(&rows, &full, &values, &constants, at, &tolerance)?;
                        let streamed = digest.defect(index, &rows, &constants, &tolerance)?;
                        assert_eq!(expected.rows.len(), streamed.rows.len());
                        for (e, s) in expected.rows.iter().zip(&streamed.rows) {
                            assert!(e.omitted == s.omitted, "{label}: {e:?} {s:?}");
                            let floor = p.tolerance(digits);
                            let scale = if e.budget > floor { e.budget.clone() } else { floor };
                            let close = |a: &symbolica::domains::float::Float,
                                         b: &symbolica::domains::float::Float| {
                                let difference = a.clone() - b;
                                let difference = if difference < p.real(0) { -difference } else { difference };
                                difference <= p.tolerance(digits * 4 / 5) * &scale
                                    + p.tolerance(digits * 4 / 5) * a.clone()
                            };
                            // Both residuals are within their rounding bounds
                            // of the exact one.
                            let difference = e.residual.clone() - &s.residual;
                            let difference =
                                if difference < p.real(0) { -difference } else { difference };
                            assert!(
                                difference <= e.noise.clone() + &s.noise,
                                "{label}: {e:?} {s:?}"
                            );
                            assert!(close(&e.budget, &s.budget), "{label}: {e:?} {s:?}");
                            // The per-column rounding bound is never smaller.
                            assert!(
                                s.noise.clone() * (p.real(1) + p.tolerance(digits / 2))
                                    >= e.noise,
                                "{label}: {e:?} {s:?}"
                            );
                        }
                        let (e, s) = (expected.deficit(), streamed.deficit());
                        match (&e, &s) {
                            // A residual at the rounding level rounds
                            // differently; a decision away from zero agrees.
                            (Ok(e), Ok(s)) if e.abs() > 1.0 || s.abs() > 1.0 => {
                                assert_eq!(*e > 0.0, *s > 0.0, "{label}: {e} {s}");
                            }
                            _ => assert_eq!(e.is_ok(), s.is_ok(), "{label}: {e:?} {s:?}"),
                        }
                        defects += 1;
                    }
                }
                }
            }
        }
    }
    assert!(transformed > 0, "a fixture has a nontrivial transformation span");
    assert!(defects > 50);
    assert!(horner > 10, "{horner} real Horner evaluations");
    Ok(())
}

#[test]
fn a_failing_column_is_reported_like_the_full_basis() -> Result<()> {
    // A dimension or finiteness failure surfaces at the first read, as
    // `FrobeniusBasis::validate` does in `evaluate`.
    let p = Precision::decimal(30)?;
    let mut digest = stream::Digest::new(
        vec![Atom::num(0), Atom::num(1)],
        2,
        vec![stream::PointRequest {
            precision: p,
            parameters: Default::default(),
            z: C::new(p.real(1) / 3, p.real(1) / 3),
            cut: None,
        }],
        Vec::new(),
    );
    use stream::BasisSink;
    digest.order(0, 0, &[vec![p.i(1), p.zero()]])?;
    digest.column(0)?;
    // The second column never finishes.
    digest.order(1, 0, &[vec![p.zero(), p.i(1)]])?;
    assert!(matches!(digest.matrix(0), Err(Error::InvalidInput(_))));
    digest.column(1)?;
    assert!(digest.matrix(0).is_ok());
    let nan = C::new(p.real(0) / 0, p.real(0));
    digest.order(1, 1, &[vec![nan, p.zero()]])?;
    assert!(matches!(digest.matrix(0), Err(Error::Numerical(_))));
    Ok(())
}

/// The digest's running sums are the allocating `p.add(&sum, &p.mul(a, b))`
/// bit for bit, signed zeros included, for operands of the basis precision
/// summed at a wider request precision as for operands of the request
/// precision.
#[test]
fn digest_sums_are_the_allocating_sums() -> Result<()> {
    let identical = |a: &C, b: &C| {
        same(a, b)
            && a.re.is_sign_negative() == b.re.is_sign_negative()
            && a.im.is_sign_negative() == b.im.is_sign_negative()
    };
    for digits in [20, 40] {
        let p = Precision::decimal(digits)?;
        for w in [p, Precision { bits: p.bits + 64 }] {
            let zero = p.real(0);
            let negative_zero = -p.real(0);
            let real = |x: i64, y: i64| p.real(x) / y;
            let operands = [
                C::new(real(1, 3), real(-2, 7)),
                C::new(real(-5, 11), zero.clone()),
                C::new(zero.clone(), real(3, 13)),
                C::new(negative_zero.clone(), negative_zero.clone()),
                C::new(zero.clone(), negative_zero.clone()),
                C::new(real(7, 1), real(-1, 1)),
                C::new(real(-1, 3), real(1, 3)),
            ];
            let n = 3;
            let mut sums = Sums::new(w, n);
            let mut expected = vec![w.zero(); n];
            for (step, a) in operands.iter().enumerate() {
                for (offset, b) in operands.iter().enumerate() {
                    let i = (step + offset) % n;
                    sums.mul_add(i, a, b);
                    expected[i] = w.add(&expected[i], &w.mul(a, b));
                    assert!(identical(&sums.get(i), &expected[i]), "{digits} digits at {} bits", w.bits);
                }
            }
            // A sum of signed zero products only stays the zero the allocating sum is.
            let mut zeros = Sums::new(w, 1);
            let mut zero_sum = w.zero();
            for a in &operands[3..5] {
                zeros.mul_add(0, a, &operands[1]);
                zero_sum = w.add(&zero_sum, &w.mul(a, &operands[1]));
            }
            assert!(identical(&zeros.get(0), &zero_sum));
        }
    }
    Ok(())
}

/// `Digest::held_values` counts every defect column's retained top orders
/// (`TopOrder::Complex` and fixed-width `TopOrder::Real`), so shrinking a
/// finished infinity stream's charge never undercounts its digest (Review D1 M1),
/// a real one as the complex values its words take, so it does not
/// overcount either (D0471's endpoint digests).
#[test]
fn digest_held_values_includes_retained_defect_top_orders() -> Result<()> {
    let p = Precision::decimal(30)?;
    let n = 3usize;
    let top = 4usize;
    let exponents = vec![Atom::num(0); n];
    let z = C::new(p.real(1) / 4, p.real(0));
    let mut complex_digest = stream::Digest::new(
        exponents.clone(),
        0,
        Vec::new(),
        vec![stream::DefectRequest {
            precision: p,
            parameters: Default::default(),
            z: z.clone(),
            top,
        }],
    );
    let mut no_top_digest = stream::Digest::new(
        exponents.clone(),
        0,
        Vec::new(),
        vec![stream::DefectRequest {
            precision: p,
            parameters: Default::default(),
            z: z.clone(),
            top: 0,
        }],
    );
    use stream::BasisSink;
    let logs = 2usize;
    let rows = vec![vec![p.i(1); n]; logs];
    for col in 0..n {
        for k in 0..7 {
            complex_digest.order(col, k, &rows)?;
            no_top_digest.order(col, k, &rows)?;
        }
        complex_digest.column(col)?;
        no_top_digest.column(col)?;
    }
    let expected_top = (n * top * logs * n) as u128;
    assert_eq!(
        complex_digest.held_values(),
        no_top_digest.held_values() + expected_top
    );
    assert_eq!(
        complex_digest.held_values(),
        n as u128 * (4 * n as u128 + 6) + expected_top
    );

    #[cfg(feature = "native")]
    {
        let limbs = (p.bits as usize).div_ceil(64);
        let words = vec![0u64; logs * n * (limbs + 2)];
        let real_rows = stream::RealRows::new(limbs, p.bits, n, logs, &words);
        let mut real_digest = stream::Digest::new(
            exponents,
            0,
            Vec::new(),
            vec![stream::DefectRequest {
                precision: p,
                parameters: Default::default(),
                z,
                top,
            }],
        );
        for col in 0..n {
            for k in 0..7 {
                real_digest.real_order(col, k, &real_rows)?;
            }
            real_digest.column(col)?;
        }
        // A real top order counts the complex values its words take.
        let per_order = (words.len() as u128 * 8).div_ceil(crate::series_limits::complex_bytes(p));
        assert_eq!(
            real_digest.held_values(),
            n as u128 * (4 * n as u128 + 6) + (n * top) as u128 * per_order
        );
        assert!(per_order < (logs * n) as u128);
        assert!(real_digest.held_values() < complex_digest.held_values());
    }
    Ok(())
}

/// Offline: where the time of an infinity stream of a cached system goes.
/// `RUSTFLOW_STREAM_PROFILE` names the system file (`system-<key>.json`);
/// `..._ORDERS` (`8,80`) and `..._BITS` (`1016`) choose the streams. Each
/// stream is set up (`PreparedFrobenius::stream`: the rows, the transform
/// terms) and run into a sink that only records when each order arrives;
/// a second set-up at the same order shows what the preparation keeps.
#[test]
#[ignore = "offline timing; set RUSTFLOW_STREAM_PROFILE"]
fn stream_profile_on_a_cached_system() -> Result<()> {
    let Some(file) = std::env::var_os("RUSTFLOW_STREAM_PROFILE") else {
        return Ok(());
    };
    struct Arrivals {
        started: std::time::Instant,
        last: Vec<f64>,
        calls: usize,
    }
    impl Arrivals {
        fn record(&mut self, k: usize) {
            if self.last.len() <= k {
                self.last.resize(k + 1, 0.0);
            }
            self.last[k] = self.started.elapsed().as_secs_f64();
            self.calls += 1;
        }
    }
    impl stream::BasisSink for Arrivals {
        fn order(&mut self, _: usize, k: usize, _: &[Vec<C>]) -> Result<()> {
            self.record(k);
            Ok(())
        }
        #[cfg(feature = "native")]
        fn real_order(&mut self, _: usize, k: usize, _: &stream::RealRows<'_>) -> Result<()> {
            self.record(k);
            Ok(())
        }
    }
    let file = std::path::PathBuf::from(file);
    let key = file
        .file_name()
        .and_then(|n| n.to_str())
        .and_then(|n| n.strip_prefix("system-")?.strip_suffix(".json"))
        .unwrap()
        .to_owned();
    let env = |name: &str, default: &str| std::env::var(name).unwrap_or_else(|_| default.into());
    let bits: u32 = env("RUSTFLOW_STREAM_PROFILE_BITS", "1016").parse().unwrap();
    let p = Precision { bits };
    let system = super::super::prep_bench::load_cached_system(&file, &key).unwrap();
    let context = RunContext::default();
    let values = ahash::HashMap::default();
    let clock = std::time::Instant::now();
    let prepared = system
        .invert_variable(symbol!("symbolica_amflow::z"))
        .prepare_frobenius(&context)?;
    println!(
        "{:.12}: {} masters at infinity, prepared in {:.2} s",
        key,
        system.matrix.len(),
        clock.elapsed().as_secs_f64()
    );
    for order in env("RUSTFLOW_STREAM_PROFILE_ORDERS", "8,80").split(',') {
        let order: usize = order.parse().unwrap();
        for pass in 0..2 {
            let clock = std::time::Instant::now();
            let Some(stream) = prepared.stream(p, &values, order, &context)? else {
                println!("order {order}: the stream was declined");
                break;
            };
            let setup = clock.elapsed().as_secs_f64();
            let mut sink = Arrivals {
                started: std::time::Instant::now(),
                last: Vec::new(),
                calls: 0,
            };
            stream.run(&mut sink)?;
            let total = sink.started.elapsed().as_secs_f64();
            let at = |k: usize| sink.last.get(k).copied().unwrap_or(f64::NAN);
            let marks = [0, 1, 2, 4, 8, 16, 32, 64, order]
                .into_iter()
                .filter(|&k| k <= order)
                .map(|k| format!("k{k}@{:.1}", at(k)))
                .collect::<Vec<_>>()
                .join(" ");
            println!(
                "order {order} pass {pass}: set-up {setup:.2} s, run {total:.2} s ({} orders received; last arrival of {marks})",
                sink.calls
            );
        }
    }
    Ok(())
}

/// Offline profile of a cached system's physical endpoint basis (at the
/// origin, as a flow's endpoint expansion evaluates it): the exact
/// preparation, then each run of `RUSTFLOW_ENDPOINT_PROFILE_RUNS`
/// (`stream:BITS:ORDER` streams the basis into a sink that only records
/// arrivals, `full:BITS:ORDER` evaluates the whole basis with fixed-width
/// sums, `refined:BITS:ORDER` on the MPFR sums, as the refinement of a
/// divergent power does, and reports what the governor admits it for), with
/// its time, the
/// stages that took longer than a fifth of a second, and the peak resident
/// growth over the run (Linux).
#[test]
#[ignore = "offline timing; set RUSTFLOW_ENDPOINT_PROFILE"]
fn endpoint_profile_on_a_cached_system() -> Result<()> {
    let Some(file) = std::env::var_os("RUSTFLOW_ENDPOINT_PROFILE") else {
        return Ok(());
    };
    struct Arrivals(usize);
    impl stream::BasisSink for Arrivals {
        fn order(&mut self, _: usize, _: usize, _: &[Vec<C>]) -> Result<()> {
            self.0 += 1;
            Ok(())
        }
        #[cfg(feature = "native")]
        fn real_order(&mut self, _: usize, _: usize, _: &stream::RealRows<'_>) -> Result<()> {
            self.0 += 1;
            Ok(())
        }
    }
    let status = |field: &str| -> f64 {
        std::fs::read_to_string("/proc/self/status")
            .ok()
            .and_then(|s| {
                s.lines().find(|l| l.starts_with(field)).and_then(|l| {
                    l.split_whitespace()
                        .nth(1)
                        .and_then(|v| v.parse::<f64>().ok())
                })
            })
            .unwrap_or(f64::NAN)
            / 1024.0
    };
    let reset_peak = || {
        let _ = std::fs::write("/proc/self/clear_refs", "5");
    };
    // The bytes glibc has handed out and not taken back (in use in every
    // arena, and mapped), sampled while a run goes on: the live working
    // set, whatever the arenas keep of what was freed.
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    let allocated = || -> f64 {
        #[repr(C)]
        struct Mallinfo2 {
            arena: usize,
            ordblks: usize,
            smblks: usize,
            hblks: usize,
            hblkhd: usize,
            usmblks: usize,
            fsmblks: usize,
            uordblks: usize,
            fordblks: usize,
            keepcost: usize,
        }
        unsafe extern "C" {
            fn mallinfo2() -> Mallinfo2;
        }
        // SAFETY: mallinfo2 only reads the allocator's statistics.
        let info = unsafe { mallinfo2() };
        (info.uordblks + info.hblkhd) as f64 / (1024.0 * 1024.0)
    };
    #[cfg(not(all(target_os = "linux", target_env = "gnu")))]
    let allocated = || f64::NAN;
    let live_peak = std::sync::Arc::new(std::sync::Mutex::new(0.0f64));
    let sampling = std::sync::Arc::new(std::sync::atomic::AtomicBool::new(true));
    let sampler = {
        let (peak, sampling) = (live_peak.clone(), sampling.clone());
        std::thread::spawn(move || {
            while sampling.load(std::sync::atomic::Ordering::Relaxed) {
                let now = allocated();
                let mut peak = peak.lock().unwrap();
                *peak = peak.max(now);
                drop(peak);
                std::thread::sleep(std::time::Duration::from_millis(25));
            }
        })
    };
    let file = std::path::PathBuf::from(file);
    let key = file
        .file_name()
        .and_then(|n| n.to_str())
        .and_then(|n| n.strip_prefix("system-")?.strip_suffix(".json"))
        .unwrap()
        .to_owned();
    let system = super::super::prep_bench::load_cached_system(&file, &key).unwrap();
    let stages = std::sync::Arc::new(std::sync::Mutex::new(Vec::<(String, std::time::Instant)>::new()));
    let log = stages.clone();
    let context = RunContext {
        progress: Some(std::sync::Arc::new(move |progress| {
            if let crate::Progress::Stage { name } = progress {
                log.lock()
                    .unwrap()
                    .push((name.chars().take(140).collect(), std::time::Instant::now()));
            }
        })),
        ..Default::default()
    };
    let report = |started: std::time::Instant, ended: std::time::Instant| {
        let stages = std::mem::take(&mut *stages.lock().unwrap());
        for (index, (name, at)) in stages.iter().enumerate() {
            let next = stages.get(index + 1).map_or(ended, |(_, at)| *at);
            let seconds = next.duration_since(*at).as_secs_f64();
            if seconds >= 0.2 {
                println!(
                    "    stage at {:.2} s for {seconds:.2} s: {name}",
                    at.duration_since(started).as_secs_f64()
                );
            }
        }
    };
    let values = ahash::HashMap::default();
    reset_peak();
    let base = status("VmRSS:");
    let clock = std::time::Instant::now();
    // `RUSTFLOW_ENDPOINT_PROFILE_SIDE=infinity` profiles the infinity basis.
    let infinity = std::env::var("RUSTFLOW_ENDPOINT_PROFILE_SIDE").is_ok_and(|side| side == "infinity");
    let prepared = if infinity {
        system
            .invert_variable(symbol!("symbolica_amflow::z"))
            .prepare_frobenius(&context)?
    } else {
        system.prepare_frobenius(&context)?
    };
    let ended = std::time::Instant::now();
    println!(
        "{:.12}: {} masters at {}, prepared in {:.2} s (peak +{:.0} MB); {} eigenspaces, {} columns, widest {}; {} blocks, largest {}",
        key,
        system.matrix.len(),
        if infinity { "infinity" } else { "the origin" },
        ended.duration_since(clock).as_secs_f64(),
        status("VmHWM:") - base,
        prepared.eigenspaces.len(),
        prepared.eigenspaces.iter().map(|s| s.leading.len()).sum::<usize>(),
        prepared.eigenspaces.iter().map(|s| s.leading.len()).max().unwrap_or(0),
        prepared.blocks.len(),
        prepared.blocks.iter().map(Vec::len).max().unwrap_or(0),
    );
    report(clock, ended);
    // Exponent classes (exponents a whole number apart, or within 1/1024
    // of it) and the eigenspaces with a resonant order up to 128.
    {
        use super::super::recurrence::{RationalDifference, RationalExponent};
        let exponents = prepared
            .eigenspaces
            .iter()
            .map(|space| RationalExponent::read(&space.exponent))
            .collect::<Vec<_>>();
        let count = exponents.len();
        let mut class = (0..count).collect::<Vec<_>>();
        let mut resonant = vec![false; count];
        for i in 0..count {
            for j in 0..count {
                let (near, ahead) = match (&exponents[i], &exponents[j]) {
                    (Some(a), Some(b)) => (
                        (0..=128).any(|k| {
                            a.shifted_difference(k, b) != RationalDifference::Far
                                || b.shifted_difference(k, a) != RationalDifference::Far
                        }),
                        (1..=128).any(|k| a.shifted_difference(k, b) != RationalDifference::Far),
                    ),
                    _ => (true, true),
                };
                if near {
                    let (a, b) = (class[i], class[j]);
                    for c in class.iter_mut() {
                        if *c == b {
                            *c = a;
                        }
                    }
                }
                resonant[i] |= ahead;
            }
        }
        let mut sizes = std::collections::BTreeMap::<usize, usize>::new();
        for (i, c) in class.iter().enumerate() {
            *sizes.entry(*c).or_default() += prepared.eigenspaces[i].leading.len();
        }
        let mut columns = sizes.values().copied().collect::<Vec<_>>();
        columns.sort_unstable_by(|a, b| b.cmp(a));
        println!(
            "  {} exponent classes, columns per class (largest first) {:?}; {} of {count} eigenspaces resonant up to order 128 ({} columns)",
            columns.len(),
            &columns[..columns.len().min(24)],
            resonant.iter().filter(|r| **r).count(),
            resonant
                .iter()
                .zip(&prepared.eigenspaces)
                .filter(|(r, _)| **r)
                .map(|(_, s)| s.leading.len())
                .sum::<usize>(),
        );
    }
    let runs = std::env::var("RUSTFLOW_ENDPOINT_PROFILE_RUNS")
        .unwrap_or_else(|_| "stream:884:112,stream:884:81,full:1326:9".into());
    for run in runs.split(',') {
        let fields = run.split(':').collect::<Vec<_>>();
        let (kind, bits, order) = (fields[0], fields[1].parse::<u32>().unwrap(), fields[2].parse::<usize>().unwrap());
        let p = Precision { bits };
        reset_peak();
        let base = status("VmRSS:");
        let live_base = allocated();
        *live_peak.lock().unwrap() = live_base;
        let clock = std::time::Instant::now();
        let detail = match kind {
            "stream" => {
                let Some(stream) = prepared.stream(p, &values, order, &context)? else {
                    println!("{run}: the stream was declined");
                    continue;
                };
                let setup = clock.elapsed().as_secs_f64();
                let mut sink = Arrivals(0);
                stream.run(&mut sink)?;
                format!("set-up {setup:.2} s, {} orders received", sink.0)
            }
            // `digest:bits:order:projection`: what an endpoint stream's
            // digest keeps (the engine's `StreamedEndpoint`): the orders a
            // projection through `projection` reads, and one point and one
            // defect request at a quarter of the nearest singular point.
            "digest" => {
                let projection = fields[3].parse::<usize>().unwrap();
                let compiled = system.compile(p, &values)?;
                let top = DefectRows::top_orders_at_origin(&compiled.polynomial_rows);
                let nearest = compiled
                    .singular_points()
                    .iter()
                    .map(|pole| p.norm(pole))
                    .filter(|r| *r > p.real(0))
                    .min_by(|a, b| a.partial_cmp(b).unwrap())
                    .unwrap_or_else(|| p.real(1));
                let z = C::new(nearest / 4, p.real(0));
                drop(compiled);
                let Some(stream) = prepared.stream(p, &values, order, &context)? else {
                    println!("{run}: the stream was declined");
                    continue;
                };
                let orders = stream.len();
                let prefix = (projection + 1 + orders - (order + 1)).min(orders);
                let mut digest = stream::Digest::new(
                    stream.exponents(),
                    prefix,
                    vec![stream::PointRequest {
                        precision: p,
                        parameters: values.clone(),
                        z: z.clone(),
                        cut: Some(orders / 2),
                    }],
                    vec![stream::DefectRequest {
                        precision: p,
                        parameters: values.clone(),
                        z,
                        top,
                    }],
                );
                stream.run(&mut digest)?;
                let live = allocated() - live_base;
                let held = digest.held_values();
                let kept = digest.prefix(p);
                let prefix_values = kept
                    .columns
                    .iter()
                    .flat_map(|c| &c.coefficients)
                    .flatten()
                    .map(Vec::len)
                    .sum::<usize>();
                drop(kept);
                let without_prefix = allocated() - live_base;
                drop(digest);
                format!(
                    "{orders} orders, prefix {prefix} orders ({prefix_values} values), top {top}; held {held} values \
                     ({:.0} MB at {} B); allocated with the digest +{live:.0} MiB, without its prefix \
                     +{without_prefix:.0} MiB, after it +{:.0} MiB",
                    held as f64 * crate::series_limits::complex_bytes(p) as f64 / 1e6,
                    crate::series_limits::complex_bytes(p),
                    allocated() - live_base,
                )
            }
            "full" => {
                let basis = prepared.evaluate_with_fixed_sums(p, &values, order, &context)?;
                let values = basis
                    .columns
                    .iter()
                    .flat_map(|c| &c.coefficients)
                    .flatten()
                    .map(Vec::len)
                    .sum::<usize>();
                format!("{} columns, {values} complex values", basis.columns.len())
            }
            // `refined:bits:order`: the basis a refined endpoint check reads
            // (`evaluate_refined`, on the MPFR sums), and what the governor
            // admits its evaluation for (`estimate::evaluated_basis`).
            "refined" => {
                let basis = prepared.evaluate_refined(p, &values, order, &context)?;
                let held = basis
                    .columns
                    .iter()
                    .flat_map(|c| &c.coefficients)
                    .flatten()
                    .map(Vec::len)
                    .sum::<usize>();
                let mib = |bytes: f64| bytes / (1024.0 * 1024.0);
                let complex = crate::series_limits::complex_bytes(p) as f64;
                let eliminations = crate::frobenius::resonant_cache_bytes(system.matrix.len(), p) as f64;
                let admitted =
                    crate::governor::estimate::evaluated_basis(held as u128, system.matrix.len(), p) as f64;
                format!(
                    "{} columns, {held} complex values ({:.0} MiB at {complex} B); admitted for {:.0} MiB, \
                     of which the resonant eliminations at most {:.0} MiB",
                    basis.columns.len(),
                    mib(held as f64 * complex),
                    mib(admitted),
                    mib(eliminations),
                )
            }
            other => panic!("unknown run kind {other}"),
        };
        let ended = std::time::Instant::now();
        // What stays resident once the run's values are dropped, and after
        // the allocator returns its free pages: the preparation's caches.
        let after = status("VmRSS:");
        crate::allocator::trim();
        println!(
            "{run}: {:.2} s ({detail}); peak +{:.0} MB over {:.0} MB; resident after +{:.0} MB, trimmed +{:.0} MB; allocated at most +{:.0} MiB",
            ended.duration_since(clock).as_secs_f64(),
            status("VmHWM:") - base,
            base,
            after - base,
            status("VmRSS:") - base,
            *live_peak.lock().unwrap() - live_base,
        );
        report(clock, ended);
    }
    sampling.store(false, std::sync::atomic::Ordering::Relaxed);
    let _ = sampler.join();
    Ok(())
}
