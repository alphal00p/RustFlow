//! The recurrence certificate on long sources, high orders, many entries and
//! wide limbs: the shapes of five-loop boundary systems that the earlier
//! fixed limits (25 source coefficients, order 256 and a work limit that
//! charged ball operations against a storage cap) refused.
//!
//! Every certificate here is checked against the exact defect over Gaussian
//! rationals on a grid of the step disk, with the fixed-width shifts and
//! tails and with the MPFR balls, and against the complete residual the
//! chart builds when the certificate is refused.
use super::*;
use crate::ode::{CompiledSystem, DifferentialSystem};
use crate::FlowOptions;

fn compile(p: Precision, x: Symbol, matrix: Vec<Vec<Atom>>) -> Result<CompiledSystem> {
    DifferentialSystem {
        variable: x,
        matrix,
    }
    .compile(p, &Default::default())
}

fn certificate(
    system: &CompiledSystem,
    center: &C,
    values: &[C],
    order: usize,
) -> Result<(TaylorRecurrence, Option<Certificate>)> {
    let generated = system.taylor_recurrence(center, values, order, 1)?;
    let certificate = Certificate::new(
        system.p,
        &system.exact_source_rows,
        center,
        &generated,
        &CancellationToken::default(),
    )?;
    Ok((generated, certificate))
}

/// The same certificate in the MPFR balls.
fn ball_certificate(
    system: &CompiledSystem,
    center: &C,
    generated: &TaylorRecurrence,
) -> Result<Option<Certificate>> {
    FORCE_BALL_CERTIFICATE.with(|force| force.set(true));
    let certificate = Certificate::new(
        system.p,
        &system.exact_source_rows,
        center,
        generated,
        &CancellationToken::default(),
    );
    FORCE_BALL_CERTIFICATE.with(|force| force.set(false));
    certificate
}

/// A complex two-by-two system whose source numerators have `degree + 2`
/// coefficients over a factored denominator of degree two.
fn long_fixture(p: Precision, degree: i64) -> Result<CompiledSystem> {
    let x = symbol!("recurrence_admission_long::x");
    let z = Atom::var(x);
    let i = Atom::var(crate::family::imaginary_parameter());
    let one = Atom::num(1);
    compile(
        p,
        x,
        vec![
            vec![
                (one.clone() + &i * &z + z.pow(degree) / Atom::num(3))
                    / (one.clone() - Atom::num(2) * &z),
                z.pow(degree - 3) * (z.clone() - &i) / Atom::num(5) + one.clone() / Atom::num(7),
            ],
            vec![
                (Atom::num(2) * &z - &i) / Atom::num(7) + z.pow(degree) / Atom::num(11),
                one / (Atom::num(2) - z),
            ],
        ],
    )
}

/// A dense `n` by `n` system with one simple pole per row and numerators of
/// `degree + 1` coefficients: `n²` entries, far above the old work limit.
fn dense_fixture(p: Precision, n: i64, degree: i64) -> Result<CompiledSystem> {
    let x = symbol!("recurrence_admission_dense::x");
    let z = Atom::var(x);
    let i = Atom::var(crate::family::imaginary_parameter());
    let matrix = (0..n)
        .map(|r| {
            (0..n)
                .map(|c| {
                    let numerator = (0..=degree).fold(Atom::num(0), |sum, k| {
                        let q = Atom::num(Rational::from((1 + r + 2 * c + k, 7 + k)));
                        let q = if (r + c + k) % 3 == 0 { q * &i } else { q };
                        sum + q * z.pow(k)
                    });
                    numerator / (Atom::num(r + 3) - &z)
                })
                .collect()
        })
        .collect();
    compile(p, x, matrix)
}

/// `bounds[i] >= |defect_i(c + h)| r` for every grid point `h` with
/// `|h| <= r`, the one-norm radius of `step`, where the defect is that of
/// the stored Taylor polynomial in the exact rational source.
fn assert_bounds_exact_defect(
    system: &CompiledSystem,
    center: &C,
    generated: &TaylorRecurrence,
    step: &C,
    bounds: &[Float],
    points: i32,
) {
    let n = system.exact_source_rows.len();
    let dyadic = |a: &C| Gaussian::new(a.re.to_rational(), a.im.to_rational());
    let zero = Gaussian::new(Rational::zero(), Rational::zero());
    let ring = FloatField::from_rep(zero);
    let variable = Arc::new(PolyVariable::Temporary(0));
    let polynomial = |a| UnivariatePolynomial::from_coefficients(&ring, a, variable.clone());
    let solutions = (0..n)
        .map(|j| polynomial(generated.coefficients.iter().map(|v| dyadic(&v[j])).collect()))
        .collect::<Vec<_>>();
    let derivatives = solutions.iter().map(|s| s.derivative()).collect::<Vec<_>>();
    let modulus_squared = |a: &Gaussian| &a.re * &a.re + &a.im * &a.im;
    let radius = step.re.to_rational().abs() + step.im.to_rational().abs();
    let radius_squared = &radius * &radius;
    let c = dyadic(center);
    for a in -points..=points {
        for b in -points..=points {
            if a * a + b * b > points * points {
                continue;
            }
            let h = Gaussian::new(
                &radius * &Rational::from((a as i64, points as i64)),
                &radius * &Rational::from((b as i64, points as i64)),
            );
            let x = c.clone() + &h;
            let values = solutions.iter().map(|s| s.evaluate(&h)).collect::<Vec<_>>();
            for (index, row) in system.exact_source_rows.iter().enumerate() {
                let denominator = polynomial(row.denominator.clone()).evaluate(&x);
                let mut defect = derivatives[index].evaluate(&h);
                for (j, a) in &row.entries {
                    let numerator = polynomial(a.clone()).evaluate(&x);
                    defect -= numerator / &denominator * &values[*j];
                }
                let upper = bounds[index].to_rational();
                assert!(
                    &upper * &upper >= modulus_squared(&defect) * &radius_squared,
                    "row {index} at ({a}, {b})/{points}: bound below the exact defect"
                );
            }
        }
    }
}

/// The complete residual chart's bounds at `step`.
fn residual_bounds(
    system: &CompiledSystem,
    center: &C,
    generated: &TaylorRecurrence,
    step: &C,
) -> Result<Vec<Float>> {
    source::ExactSourceResidual::new(
        system.p,
        &system.exact_source_rows,
        center,
        &generated.coefficients,
        1,
    )?
    .defect_bounds(system.p, step, None)
}

/// The work of the earlier admission, which charged ball operations
/// against `min(4,000,000 / limbs, 64 MiB / ball bytes)`.
fn old_work_limit(p: Precision) -> usize {
    let unit_bytes = 4 * (p.bits.div_ceil(8) as usize + 64) + 64;
    (MAX_WORD_WORK / p.bits.div_ceil(64) as usize).min((64 << 20) / unit_bytes)
}

/// Longer sources than the old 25 coefficients at an order above the old
/// 256, at the production limb widths and with both shift arithmetics: the
/// certificate is admitted, bounds the exact defect, stays within a few
/// bits of the complete residual chart, and both arithmetics agree.
#[test]
fn long_sources_above_the_old_order_bound_the_exact_defect() -> Result<()> {
    for bits in [890, 933, 1024] {
        let p = Precision { bits };
        let system = long_fixture(p, 33)?;
        let longest = system
            .exact_source_rows
            .iter()
            .flat_map(|row| {
                std::iter::once(row.denominator.len())
                    .chain(row.entries.iter().map(|(_, a)| a.len()))
            })
            .max()
            .unwrap();
        assert!(longest > 25 && longest <= MAX_SOURCE_LEN, "{longest}");
        let center = p.scale(&p.complex(1, -1), 1, 31);
        let initial = [p.scale(&p.complex(2, 1), 1, 7), p.complex(-3, 2)];
        let order = 300;
        let (generated, fixed) = certificate(&system, &center, &initial, order)?;
        let fixed = fixed.expect("a long source must be admitted");
        assert_eq!(fixed.max_source_len, longest);
        assert_eq!(fixed.order, order);
        let balls = ball_certificate(&system, &center, &generated)?
            .expect("the ball certificate must be admitted");
        let step = p.scale(&p.complex(1, -1), 1, 16);
        let fixed_bounds = fixed.bounds(p, &step).unwrap();
        let ball_bounds = balls.bounds(p, &step).unwrap();
        assert_bounds_exact_defect(&system, &center, &generated, &step, &fixed_bounds, 3);
        assert_bounds_exact_defect(&system, &center, &generated, &step, &ball_bounds, 3);
        let residual = residual_bounds(&system, &center, &generated, &step)?;
        for ((fixed, balls), residual) in fixed_bounds.iter().zip(&ball_bounds).zip(&residual) {
            let ratio = (fixed.clone() / balls.clone()).to_f64();
            assert!((0.5..=1.01).contains(&ratio), "{bits} bits: fixed / ball {ratio}");
            // Both bound the same defect; the certificate's whole-disk
            // majorant is looser than the complete residual by a bounded
            // factor, not by orders of magnitude.
            let looser = (fixed.clone() / residual.clone()).to_f64().log2();
            println!("{bits} bits: certificate / residual 2^{looser:.2}");
            assert!(looser.abs() < 24.0, "{bits} bits: certificate / residual 2^{looser}");
        }
    }
    Ok(())
}

/// A dense system whose work exceeds the old limit many times: admitted,
/// sound, and cheaper than the convolution it replaces.
#[test]
fn dense_systems_above_the_old_work_limit_bound_the_exact_defect() -> Result<()> {
    for bits in [890, 1024] {
        let p = Precision { bits };
        let system = dense_fixture(p, 12, 22)?;
        let center = p.scale(&p.complex(1, -2), 1, 29);
        let initial = (0..12)
            .map(|k| p.scale(&p.complex(k + 1, 2 - k), 1, 5))
            .collect::<Vec<_>>();
        let order = 40;
        let (generated, fixed) = certificate(&system, &center, &initial, order)?;
        let price = Pricing::new(p, &system.exact_source_rows, &generated);
        assert!(price.entries >= 144, "{price:?}");
        assert!(price.work > old_work_limit(p), "{price:?}");
        assert!(price.work < price.fallback, "{price:?}");
        assert!(price.bytes <= UNGOVERNED_CERTIFICATE_BYTES, "{price:?}");
        let fixed = fixed.expect("a dense system must be admitted");
        let balls = ball_certificate(&system, &center, &generated)?
            .expect("the ball certificate must be admitted");
        let step = p.scale(&p.complex(1, 1), 1, 32);
        let fixed_bounds = fixed.bounds(p, &step).unwrap();
        let ball_bounds = balls.bounds(p, &step).unwrap();
        assert_bounds_exact_defect(&system, &center, &generated, &step, &fixed_bounds, 2);
        assert_bounds_exact_defect(&system, &center, &generated, &step, &ball_bounds, 2);
        let residual = residual_bounds(&system, &center, &generated, &step)?;
        for ((fixed, balls), residual) in fixed_bounds.iter().zip(&ball_bounds).zip(&residual) {
            let ratio = (fixed.clone() / balls.clone()).to_f64();
            assert!((0.5..=1.01).contains(&ratio), "{bits} bits: fixed / ball {ratio}");
            let looser = (fixed.clone() / residual.clone()).to_f64().log2();
            assert!(looser.abs() < 24.0, "{bits} bits: certificate / residual 2^{looser}");
        }
    }
    Ok(())
}

/// The prediction is where a long-source, high-order certificate stops
/// certifying: the predicted step passes, four times it fails at the aimed
/// budget.
#[test]
fn predicted_radius_holds_for_long_sources() -> Result<()> {
    let p = Precision { bits: 890 };
    let system = long_fixture(p, 33)?;
    let center = p.scale(&p.complex(1, -1), 1, 31);
    let initial = [p.scale(&p.complex(2, 1), 1, 7), p.complex(-3, 2)];
    let power = |k: u32| (0..k).fold(p.real(1), |x, _| x / p.real(2));
    let tolerance = power(300);
    let aimed = tolerance.clone() * power((-PREDICTION_MARGIN_LOG2) as u32);
    for order in [40, 300] {
        let (generated, certificate) = certificate(&system, &center, &initial, order)?;
        let certificate = certificate.expect("admitted");
        assert!(certificate.max_source_len > 25);
        for (re, im) in [(1, 0), (0, -1), (-3, 1)] {
            let unit = p.scale(&p.complex(re, im), 1, re.abs() + im.abs());
            let along = |r: &Float| p.mul(&unit, &C::new(r.clone(), p.real(0)));
            let cap = p.real(1) / p.real(4);
            let radius = certificate
                .predicted_radius(p, &generated.coefficients, &along(&cap), &tolerance)
                .expect("a radius must be predicted");
            assert!(radius < cap);
            let at = |scale: i64, tolerance: &Float| {
                let step = along(&(radius.clone() * p.real(scale)));
                let values = crate::ode::evaluate_taylor(p, &generated.coefficients, &step).0;
                certificate.certify(p, &step, &values, tolerance)
            };
            let case = format!("order {order}, direction ({re}, {im})");
            assert!(at(1, &tolerance).is_some(), "{case}");
            assert!(at(1, &aimed).is_some(), "{case}");
            assert!(at(4, &aimed).is_none(), "{case}");
        }
    }
    Ok(())
}

/// The width guard of a long-source certificate (its Horner allowance now
/// counts the actual source length) agrees with the integer residual it
/// stands in for: an acceptance fits the controller budget there, and a
/// rejection's witness does not.
#[test]
fn legacy_guard_agrees_with_the_integer_residual_for_long_sources() -> Result<()> {
    let p = Precision { bits: 890 };
    let system = long_fixture(p, 33)?;
    let center = p.scale(&p.complex(1, -1), 1, 31);
    let initial = [p.scale(&p.complex(2, 1), 1, 7), p.complex(-3, 2)];
    let order = 120;
    let (generated, certificate) = certificate(&system, &center, &initial, order)?;
    let certificate = certificate.expect("admitted");
    assert!(certificate.guard_ranged && certificate.max_source_len > 25);
    let integer = crate::ode::integer_residual::AdaptiveResidual::new(
        p,
        &system.exact_source_rows,
        &center,
        &generated.coefficients,
        1,
        &CancellationToken::default(),
    )?;
    let tolerance = Float::from_raw(rug::Float::with_val(p.bits, 1) >> 400i32);
    let (mut accepted, mut rejected) = (0, 0);
    for k in 2..=40 {
        // Steps from 2^-2 down to 2^-40 of a unit direction.
        let step = p.scale(&p.complex(1, -1), 1, 1_i64 << k);
        let values = crate::ode::evaluate_taylor(p, &generated.coefficients, &step).0;
        let decision = certificate.guard_legacy_arithmetic(
            p,
            &step,
            &values,
            &tolerance,
            &CancellationToken::default(),
        );
        // A disk that reaches the pole leaves the integer residual
        // inconclusive: it does not fit.
        let bounds = integer
            .defect_bounds(p, &step, Some((values.as_slice(), &tolerance)))
            .ok();
        let fits = bounds
            .as_ref()
            .is_some_and(|bounds| source::bounds_fit_budget(p, bounds, &values, &tolerance));
        match decision {
            GuardDecision::Accept(recurrence) => {
                accepted += 1;
                assert!(fits, "step 2^-{k}: accepted but the integer residual does not fit");
                assert_eq!(recurrence.len(), 2);
            }
            GuardDecision::Reject { witness, budgets, .. } => {
                rejected += 1;
                assert!(!fits, "step 2^-{k}: rejected but the integer residual fits");
                if let Some(bounds) = &bounds {
                    assert!(bounds[witness] > budgets[witness], "step 2^-{k}");
                }
            }
            GuardDecision::Inconclusive => {}
        }
        println!("step 2^-{k}: integer residual fits {fits}");
    }
    println!("{accepted} accepted, {rejected} rejected");
    assert!(accepted > 0 && rejected > 0, "{accepted} accepted, {rejected} rejected");
    Ok(())
}

/// The limits: a source of `MAX_SOURCE_LEN + 1` coefficients, an order
/// above `MAX_ORDER`, a system above the storage cap and a row of more than
/// `MAX_ROW_COEFFICIENTS` source coefficients are refused; the largest
/// admitted source and order are not, nor is a certificate between the
/// former 64 MiB cap and the sanity cap, which its transport's admission
/// governs.
#[test]
fn admission_refuses_beyond_the_lifted_limits() -> Result<()> {
    let p = Precision { bits: 128 };
    let center = p.scale(&p.complex(1, -1), 1, 31);
    let initial = [p.scale(&p.complex(2, 1), 1, 7), p.complex(-3, 2)];
    let reason = |system: &CompiledSystem, order: usize| -> Result<Option<&'static str>> {
        let generated = system.taylor_recurrence(&center, &initial, order, 1)?;
        Ok(admitted(
            p,
            &system.exact_source_rows,
            &center,
            &generated,
            &CancellationToken::default(),
        )?
        .err())
    };
    // The numerator of row one has degree + 2 coefficients.
    let longest = long_fixture(p, MAX_SOURCE_LEN as i64 - 2)?;
    assert_eq!(reason(&longest, 8)?, None);
    assert_eq!(reason(&longest, MAX_ORDER)?, None);
    assert_eq!(reason(&longest, MAX_ORDER + 1)?, Some("shape"));
    let longer = long_fixture(p, MAX_SOURCE_LEN as i64 - 1)?;
    assert_eq!(reason(&longer, 8)?, Some("source_length"));

    // Storage: the same rows priced with ever more masters.
    let system = dense_fixture(p, 4, 6)?;
    let generated = system.taylor_recurrence(
        &center,
        &(0..4).map(|k| p.i(k + 1)).collect::<Vec<_>>(),
        16,
        1,
    )?;
    let price = Pricing::new(p, &system.exact_source_rows, &generated);
    assert_eq!(price.within_limits(p), Ok(()));
    for bytes in [UNGOVERNED_CERTIFICATE_BYTES + 1, 241 << 20, MAX_CERTIFICATE_BYTES] {
        let governed = Pricing {
            bytes,
            ..price.clone()
        };
        assert_eq!(governed.within_limits(p), Ok(()), "{bytes}");
    }
    let huge = Pricing {
        bytes: MAX_CERTIFICATE_BYTES + 1,
        ..price.clone()
    };
    assert_eq!(huge.within_limits(p), Err("storage"));
    let wide_row = Pricing {
        max_row_coefficients: MAX_ROW_COEFFICIENTS + 1,
        ..price.clone()
    };
    assert_eq!(wide_row.within_limits(p), Err("row_coefficients"));
    let widest_row = Pricing {
        max_row_coefficients: MAX_ROW_COEFFICIENTS,
        ..price.clone()
    };
    assert_eq!(widest_row.within_limits(p), Ok(()));
    let costly = Pricing {
        work: price.fallback.max(MAX_WORD_WORK) + 1,
        ..price
    };
    assert_eq!(costly.within_limits(p), Err("work"));
    Ok(())
}

/// The pricing of a hand-sized row: every count by its definition.
#[test]
fn pricing_counts_the_rows() -> Result<()> {
    let p = Precision { bits: 890 };
    let system = long_fixture(p, 30)?;
    let center = p.zero();
    let order = 50;
    let generated =
        system.taylor_recurrence(&center, &[p.i(1), p.complex(0, 1)], order, 1)?;
    let price = Pricing::new(p, &system.exact_source_rows, &generated);
    let rows = &system.exact_source_rows;
    let polynomials = rows
        .iter()
        .flat_map(|row| std::iter::once(&row.denominator).chain(row.entries.iter().map(|(_, a)| a)))
        .collect::<Vec<_>>();
    let factors = rows
        .iter()
        .flat_map(|row| row.denominator_factors.iter())
        .collect::<Vec<_>>();
    let rounded = generated
        .rows
        .iter()
        .map(|row| {
            row.polynomials.denominator.len()
                + row.polynomials.entries.iter().map(|(_, a)| a.len()).sum::<usize>()
        })
        .sum::<usize>();
    let base = 2 * (2 * order + 1);
    let work = base
        + factors.iter().map(|(a, k)| a.len() * a.len() + k).sum::<usize>()
        + polynomials
            .iter()
            .map(|a| a.len() * a.len() + a.len() * a.len().min(order + 1))
            .sum::<usize>()
        + rounded;
    let fallback = base
        + factors.iter().map(|(a, _)| a.len() * a.len()).sum::<usize>()
        + polynomials
            .iter()
            .map(|a| a.len() * a.len() + a.len() * (order + 1))
            .sum::<usize>();
    assert_eq!(price.masters, 2);
    assert_eq!(price.rounded, rounded);
    assert_eq!(price.work, work);
    assert_eq!(price.fallback, fallback);
    assert_eq!(
        price.coefficients,
        polynomials.iter().map(|a| a.len()).sum::<usize>()
            + factors.iter().map(|(a, _)| a.len()).sum::<usize>()
    );
    assert_eq!(price.max_source_len, polynomials.iter().map(|a| a.len()).max().unwrap());
    // The storage covers two balls per coefficient at the least.
    let ball_bytes = 4 * (p.bits.div_ceil(8) as usize + 64) + 64;
    assert!(price.bytes >= 2 * price.coefficients * ball_bytes);
    Ok(())
}

/// Benchmark (never part of the default run): for every snapshot in
/// `RUSTFLOW_CHART_CAPTURES` ([`crate::ode::transport_capture`]), the
/// certificate's pricing at the boundary point and the snapshot's order, and
/// the wall time of the certificate against the complete residual chart it
/// replaces.
#[test]
#[ignore = "benchmark: set RUSTFLOW_CHART_CAPTURES to a directory of transport snapshots"]
fn certificate_against_residual_on_captured_transports() -> Result<()> {
    let Ok(directory) = std::env::var("RUSTFLOW_CHART_CAPTURES") else {
        return Ok(());
    };
    let mut paths = std::fs::read_dir(&directory)
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .filter(|path| path.extension().is_some_and(|e| e == "json"))
        .collect::<Vec<_>>();
    paths.sort();
    for path in paths {
        let captured = crate::ode::transport_capture::read(&path)?;
        let system = &captured.system;
        let p = system.p;
        let center = &captured.boundary.point;
        let order = captured.options.series_order;
        let generated = system.taylor_recurrence(center, &captured.boundary.values, order, 1)?;
        let price = Pricing::new(p, &system.exact_source_rows, &generated);
        // Peak resident bytes above the baseline while `f` runs (Linux:
        // the high-water mark is reset through `clear_refs`).
        fn peak<T>(f: impl FnOnce() -> T) -> (T, i64, i64) {
            let status = |key: &str| -> i64 {
                std::fs::read_to_string("/proc/self/status")
                    .unwrap()
                    .lines()
                    .find(|l| l.starts_with(key))
                    .and_then(|l| l.split_whitespace().nth(1)?.parse().ok())
                    .unwrap_or(0)
                    * 1024
            };
            // SAFETY: returns unused heap memory to the system.
            unsafe { libc::malloc_trim(0) };
            let _ = std::fs::write("/proc/self/clear_refs", "5");
            let base = status("VmRSS:");
            let value = f();
            (value, status("VmHWM:") - base, status("VmRSS:") - base)
        }
        let (bench_price, bench_peak, bench_held) = if std::env::var_os("RUSTFLOW_ADMISSION_FORCE").is_some() {
            // Measure the construction regardless of the storage limit.
            let (built, peak, held) = peak(|| {
                force_admission::with(|| {
                    Certificate::new(
                        p,
                        &system.exact_source_rows,
                        center,
                        &generated,
                        &CancellationToken::default(),
                    )
                })
            });
            (built?.is_some(), peak, held)
        } else {
            (false, 0, 0)
        };
        let (_, residual_peak, _) = peak(|| {
            crate::ode::integer_residual::AdaptiveResidual::new(
                p,
                &system.exact_source_rows,
                center,
                &generated.coefficients,
                1,
                &CancellationToken::default(),
            )
        });
        println!(
            "{}: forced certificate built={bench_price} peak {:.1} MB (held {:.1} MB) against priced {:.1} MB; residual chart peak {:.1} MB",
            path.file_name().unwrap().to_string_lossy(),
            bench_peak as f64 / 1e6,
            bench_held as f64 / 1e6,
            price.bytes as f64 / 1e6,
            residual_peak as f64 / 1e6,
        );
        let start = std::time::Instant::now();
        let certificate = Certificate::new(
            p,
            &system.exact_source_rows,
            center,
            &generated,
            &CancellationToken::default(),
        )?;
        let certificate_s = start.elapsed().as_secs_f64();
        let start = std::time::Instant::now();
        let residual = crate::ode::integer_residual::AdaptiveResidual::new(
            p,
            &system.exact_source_rows,
            center,
            &generated.coefficients,
            1,
            &CancellationToken::default(),
        )?;
        let residual_s = start.elapsed().as_secs_f64();
        drop(residual);
        println!(
            "{}: {} admitted={} certificate {certificate_s:.3} s, residual chart {residual_s:.3} s ({:.1}x); limits {:?}",
            path.file_name().unwrap().to_string_lossy(),
            price.trace(p, "measured"),
            certificate.is_some(),
            residual_s / certificate_s,
            price.within_limits(p),
        );
    }
    Ok(())
}

/// The options of a transport whose charts take the certificate.
fn certified(order: usize) -> FlowOptions {
    FlowOptions {
        digits: 20,
        guard_digits: 8,
        series_order: order,
        residual_arithmetic: crate::ResidualArithmetic::AdaptiveInteger,
        max_steps: 20000,
        ..Default::default()
    }
}

/// A transport admits the certificates of its charts (E6.1): every chart
/// prices exactly what [`CompiledSystem::certificate_bytes`] prices for its
/// order, whatever its center, with the rows truncated to an order below
/// their length; `transport_workspace_bytes` adds it to the Taylor
/// workspace where the charts take the certificate, and only there.
#[test]
fn transport_admissions_include_the_certificate_of_every_chart() -> Result<()> {
    let fixtures = [
        (long_fixture(Precision { bits: 890 }, 33)?, 300),
        (dense_fixture(Precision { bits: 1024 }, 12, 22)?, 40),
        (long_fixture(Precision { bits: 128 }, 9)?, 3),
    ];
    for (system, order) in fixtures {
        let p = system.p;
        let n = system.exact_source_rows.len();
        let priced = system.certificate_bytes(order);
        assert!(priced > 0, "{} bits", p.bits);
        for center in [p.zero(), p.scale(&p.complex(1, -1), 1, 31), p.scale(&p.complex(-1, 2), 1, 9)] {
            let values = (0..n as i64).map(|k| p.complex(k + 1, 1 - k)).collect::<Vec<_>>();
            let generated = system.taylor_recurrence(&center, &values, order, 1)?;
            let price = Pricing::new(p, &system.exact_source_rows, &generated);
            assert_eq!(price.within_limits(p), Ok(()));
            assert_eq!(priced, price.bytes, "{} bits, order {order}", p.bits);
        }
        let workspace = system.taylor_workspace_bytes(order, 1);
        assert_eq!(system.transport_workspace_bytes(&certified(order)), workspace + priced as u128);
        for options in [
            FlowOptions {
                residual_arithmetic: crate::ResidualArithmetic::Ball,
                ..certified(order)
            },
            FlowOptions {
                local_coordinate: crate::local_coordinates::LocalCoordinate::BalancedMobius,
                ..certified(order)
            },
        ] {
            assert_eq!(system.transport_workspace_bytes(&options), workspace);
        }
    }
    // A certificate its limits refuse is not admitted with the transport.
    let system = long_fixture(Precision { bits: 128 }, 9)?;
    storage_limits::CAP.with(|cap| cap.set(Some(1)));
    let refused = system.certificate_bytes(8);
    storage_limits::CAP.with(|cap| cap.set(None));
    assert_eq!(refused, 0);
    assert_eq!(
        storage_limits::CAP.with(|cap| {
            cap.set(Some(1));
            let bytes = system.transport_workspace_bytes(&certified(8));
            cap.set(None);
            bytes
        }),
        system.taylor_workspace_bytes(8, 1)
    );
    Ok(())
}

/// A transport of the long fixture from zero to `0.25 (1 + i)` at `order`.
fn transport_fixture(system: &CompiledSystem, order: usize, context: &crate::RunContext) -> Result<Vec<C>> {
    let p = system.p;
    let start = p.zero();
    let end = p.scale(&p.complex(1, 1), 1, 4);
    let waypoints = system.plan_path(&start, &end, 1)?;
    let boundary = crate::ode::BoundaryData {
        point: start,
        values: vec![p.i(1), p.complex(0, 1)],
    };
    Ok(system.transport(&boundary, &waypoints, &certified(order), context)?.values)
}

/// `f` within a [`crate::governor::Phase::Transport`] admission of `bytes`,
/// as the engine runs its transports (`CompiledSystem::transport_workspace_bytes`).
fn within_transport_admission<T>(bytes: u128, f: impl FnOnce() -> T) -> Result<T> {
    use crate::governor::{Governor, Phase};
    let governor = Arc::new(Governor::new(0, None));
    let bytes = usize::try_from(bytes).unwrap_or(usize::MAX);
    let _admitted = governor.admit(Phase::Transport, || bytes, &CancellationToken::default())?;
    Ok(f())
}

/// A certificate above the ungoverned size is built only within the
/// admission of its transport, up to what that admission holds on the
/// building thread (Review E6 M2): the transports of the spectral arm, the
/// FT and differential-expansion flows and the Python interface admit no
/// certificate storage and keep the ungoverned 64 MiB. Admissions of other
/// phases, charges and other threads' admissions do not count.
#[test]
fn certificates_above_the_ungoverned_size_need_their_transports_admission() -> Result<()> {
    use crate::governor::{Governor, Phase};
    std::thread::spawn(|| -> Result<()> {
        let token = CancellationToken::default();
        let governor = Arc::new(Governor::new(0, None));
        assert_eq!(storage_limits::admitted(), UNGOVERNED_CERTIFICATE_BYTES);
        {
            let mut held = governor.admit(Phase::Transport, || 200 << 20, &token)?;
            assert_eq!(storage_limits::admitted(), 200 << 20);
            let nested = governor.admit(Phase::Transport, || 400 << 20, &token)?;
            assert_eq!(storage_limits::admitted(), MAX_CERTIFICATE_BYTES);
            drop(nested);
            held.resize(150 << 20);
            assert_eq!(storage_limits::admitted(), 150 << 20);
            std::thread::scope(|scope| {
                scope
                    .spawn(|| assert_eq!(storage_limits::admitted(), UNGOVERNED_CERTIFICATE_BYTES))
                    .join()
                    .unwrap()
            });
            let charge = held.into_charge();
            assert_eq!(storage_limits::admitted(), UNGOVERNED_CERTIFICATE_BYTES);
            drop(charge);
        }
        let basis = governor.admit(Phase::FrobeniusBasis, || 300 << 20, &token)?;
        assert_eq!(storage_limits::admitted(), UNGOVERNED_CERTIFICATE_BYTES);
        drop(basis);
        let small = governor.admit(Phase::Transport, || 1 << 20, &token)?;
        assert_eq!(storage_limits::admitted(), UNGOVERNED_CERTIFICATE_BYTES);
        drop(small);
        assert_eq!(crate::governor::admitted_transport_bytes(), 0);
        assert_eq!(governor.reserved(), 0);

        // A chart's certificate priced above the ungoverned size (lowered
        // to zero here) is declined outside an admission and built within
        // one; the declined chart builds the complete residual.
        let system = long_fixture(Precision { bits: 192 }, 9)?;
        let center = system.p.zero();
        let values = [system.p.i(1), system.p.complex(0, 1)];
        storage_limits::UNGOVERNED.with(|limit| limit.set(Some(0)));
        let outside = certificate(&system, &center, &values, 24).map(|(_, c)| c.is_some());
        let inside = within_transport_admission(
            system.transport_workspace_bytes(&certified(24)),
            || certificate(&system, &center, &values, 24).map(|(_, c)| c.is_some()),
        );
        storage_limits::UNGOVERNED.with(|limit| limit.set(None));
        release_governed_balls();
        assert!(!outside?, "declined outside an admission");
        assert!(inside??, "built within the transport's admission");
        Ok(())
    })
    .join()
    .unwrap()
}

/// The exact conversions of a governed certificate (one priced above
/// `UNGOVERNED_CERTIFICATE_BYTES`, here lowered to zero, and built within
/// its transport's admission) are released when its transport ends; an
/// ungoverned certificate's stay cached for the next transport of the
/// source, as before. Either way the values are the same.
#[test]
fn governed_certificates_release_their_conversions_with_the_transport() -> Result<()> {
    std::thread::spawn(|| -> Result<()> {
        let system = long_fixture(Precision { bits: 192 }, 9)?;
        let context = crate::RunContext::default();
        assert_eq!(cached_balls(), None);
        let kept = transport_fixture(&system, 24, &context)?;
        assert_eq!(cached_balls(), Some(false), "an ungoverned certificate keeps its conversions");
        storage_limits::UNGOVERNED.with(|limit| limit.set(Some(0)));
        let released = within_transport_admission(
            system.transport_workspace_bytes(&certified(24)),
            || transport_fixture(&system, 24, &context),
        );
        storage_limits::UNGOVERNED.with(|limit| limit.set(None));
        let released = released?;
        assert_eq!(cached_balls(), None, "a governed certificate's conversions are released");
        let released = released?;
        assert_eq!(kept.len(), released.len());
        for (a, b) in kept.iter().zip(&released) {
            assert!(a.re == b.re && a.im == b.im, "{a} against {b}");
        }
        Ok(())
    })
    .join()
    .unwrap()
}

/// Concurrent transports admitted with their certificates (the engine's
/// and the endpoint retreats' `Phase::Transport` estimate) under a budget
/// that holds one of them: every transport finishes, one runs at a time, an
/// admission inside a held one is granted at once, every byte is returned,
/// and the values are those of transports without a budget.
#[test]
fn concurrent_certified_transports_are_admitted_without_deadlock() -> Result<()> {
    use crate::governor::{Governor, Phase};
    let order = 24;
    let reference = transport_fixture(&long_fixture(Precision { bits: 192 }, 9)?, order, &Default::default())?;
    let estimate = {
        let system = long_fixture(Precision { bits: 192 }, 9)?;
        let estimate = system.transport_workspace_bytes(&certified(order));
        assert!(estimate > system.taylor_workspace_bytes(order, 1));
        usize::try_from(estimate).unwrap()
    };
    let governor = Arc::new(Governor::new(estimate + estimate / 2, None));
    std::thread::scope(|scope| {
        let workers = (0..4)
            .map(|_| {
                let governor = &governor;
                let reference = &reference;
                scope.spawn(move || -> Result<()> {
                    let system = long_fixture(Precision { bits: 192 }, 9)?;
                    let token = CancellationToken::default();
                    let held = governor.admit(Phase::Transport, || estimate, &token)?;
                    let values = transport_fixture(&system, order, &Default::default())?;
                    // A retreat transport inside a held admission.
                    let nested = governor.admit(Phase::Transport, || estimate, &token)?;
                    assert!(!nested.waited());
                    let again = transport_fixture(&system, order, &Default::default())?;
                    drop((nested, held));
                    for values in [values, again] {
                        for (a, b) in values.iter().zip(reference) {
                            assert!(a.re == b.re && a.im == b.im, "{a} against {b}");
                        }
                    }
                    Ok(())
                })
            })
            .collect::<Vec<_>>();
        for worker in workers {
            worker.join().unwrap()?;
        }
        Ok::<_, crate::Error>(())
    })?;
    let stats = governor.stats();
    assert_eq!(governor.reserved(), 0);
    assert_eq!(stats.peak_running, 1, "{stats:?}");
    assert_eq!(stats.nested, 4, "{stats:?}");
    Ok(())
}

/// Offline verification (never part of the default run): every cached
/// sampled system in `RUSTFLOW_TRANSPORT_SYSTEMS` (comma-separated paths of
/// `scratch/reductions/system-<key>.json`) is compiled at
/// `RUSTFLOW_TRANSPORT_BITS` (default 1,016, D0247's and D0471's transport
/// precision) and transported, as `diag-e6`'s probe does, from `-8 i
/// max|pole|` to `-i min|pole| / 8` at order 240 with the engine's
/// 101 + 40 + 160 digits, twice: with the certificates admitted, and under
/// the former 64 MiB storage cap (the complete residual chart). It prints
/// both walls, their charts and the digits to which the endpoint values
/// agree, which must reach the transport's check digits.
#[test]
#[ignore = "offline: set RUSTFLOW_TRANSPORT_SYSTEMS to cached system files"]
fn certificate_and_residual_transports_agree_on_cached_systems() -> Result<()> {
    let Ok(paths) = std::env::var("RUSTFLOW_TRANSPORT_SYSTEMS") else {
        return Ok(());
    };
    let bits = std::env::var("RUSTFLOW_TRANSPORT_BITS").map_or(1016, |b| b.parse().unwrap());
    let residual_only = std::env::var_os("RUSTFLOW_TRANSPORT_RESIDUAL_ONLY").is_some();
    let certificate_only = std::env::var_os("RUSTFLOW_TRANSPORT_CERTIFICATE_ONLY").is_some();
    let mut short = Vec::new();
    for path in paths.split(',') {
        let path = std::path::Path::new(path);
        let key = path
            .file_name()
            .and_then(|n| n.to_str())
            .and_then(|n| n.strip_prefix("system-")?.strip_suffix(".json"))
            .unwrap();
        let (reduced, _) = crate::cache::read_system(path.parent().unwrap(), key)?.unwrap();
        let n = reduced.matrix.len();
        let p = Precision { bits };
        let clock = std::time::Instant::now();
        let system = DifferentialSystem {
            variable: symbol!("symbolica_amflow::eta"),
            matrix: reduced.matrix,
        }
        .compile(p, &Default::default())?;
        let compiled_s = clock.elapsed().as_secs_f64();
        let norms = system.poles.iter().map(|z| p.norm(z)).collect::<Vec<_>>();
        let outer = norms.iter().fold(p.real(1), |a, b| if &a > b { a } else { b.clone() });
        let inner = norms
            .iter()
            .filter(|r| **r > p.real(0))
            .fold(None::<Float>, |a, b| match a {
                Some(a) if a < *b => Some(a),
                _ => Some(b.clone()),
            })
            .unwrap_or(p.real(1));
        let start = C::new(p.real(0), outer * (-8));
        let end = C::new(p.real(0), inner / (-8));
        let waypoints = system.plan_path(&start, &end, 1)?;
        let values = (0..n)
            .map(|i| {
                let x = ((i * 7919 + 13) % 1000) as i64;
                C::new(p.real(500 + x) / 1000, p.real(1000 - x) / 2000)
            })
            .collect::<Vec<_>>();
        let boundary = crate::ode::BoundaryData {
            point: start,
            values,
        };
        let options = FlowOptions {
            digits: 101,
            guard_digits: 40,
            arithmetic_guard_digits: 160,
            series_order: 240,
            residual_arithmetic: crate::ResidualArithmetic::AdaptiveInteger,
            ..Default::default()
        };
        let check_digits = crate::ode::transport_check_digits(p, &options);
        let order = options.series_order;
        println!(
            "{key:.12}: {n} masters, compiled at {bits} bits in {compiled_s:.2} s; certificate priced {} bytes, transport admits {} bytes (Taylor workspace {}); check digits {check_digits}",
            system.certificate_bytes(order),
            system.transport_workspace_bytes(&options),
            system.taylor_workspace_bytes(order, 1),
        );
        let run = |cap: Option<usize>| -> Result<(Vec<C>, f64, usize)> {
            let steps = Arc::new(std::sync::atomic::AtomicUsize::new(0));
            let counted = steps.clone();
            let context = crate::RunContext {
                progress: Some(Arc::new(move |progress| {
                    if let crate::Progress::Step { .. } = progress {
                        counted.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                    }
                })),
                ..Default::default()
            };
            storage_limits::CAP.with(|c| c.set(cap));
            let clock = std::time::Instant::now();
            // Within the transport's admission, as the engine runs it.
            let result = within_transport_admission(system.transport_workspace_bytes(&options), || {
                system.transport(&boundary, &waypoints, &options, &context)
            })
            .and_then(|result| result);
            let seconds = clock.elapsed().as_secs_f64();
            storage_limits::CAP.with(|c| c.set(None));
            Ok((result?.values, seconds, steps.load(std::sync::atomic::Ordering::SeqCst)))
        };
        let certified = (!residual_only).then(|| run(None)).transpose()?;
        if let Some((_, seconds, steps)) = &certified {
            println!("{key:.12}: certificates admitted: {seconds:.1} s, {steps} charts");
        }
        let residual = (!certificate_only).then(|| run(Some(64 << 20))).transpose()?;
        if let Some((_, seconds, steps)) = &residual {
            println!("{key:.12}: former 64 MiB cap (residual charts): {seconds:.1} s, {steps} charts");
        }
        if let (Some((a, a_s, _)), Some((b, b_s, _))) = (&certified, &residual) {
            let scale = b.iter().map(|v| p.norm(v)).fold(p.real(0), |m, v| if m > v { m } else { v });
            let difference = a
                .iter()
                .zip(b)
                .map(|(x, y)| p.norm(&p.sub(x, y)))
                .fold(p.real(0), |m, v| if m > v { m } else { v });
            let agree = match (
                crate::ode::transport_trace::log2(&difference),
                crate::ode::transport_trace::log2(&scale),
            ) {
                (Some(d), Some(s)) => (s - d) * std::f64::consts::LOG10_2,
                _ => f64::INFINITY,
            };
            println!(
                "{key:.12}: endpoint values agree to {agree:.1} digits (check digits {check_digits}); speedup {:.2}x",
                b_s / a_s
            );
            if agree < f64::from(check_digits) {
                short.push(format!("{key:.12}: {agree:.1} < {check_digits} digits"));
            }
        }
    }
    assert!(short.is_empty(), "{short:?}");
    Ok(())
}
