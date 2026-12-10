//! Completed numerical samples are restart data, never verified boundaries.
use crate::engine::sampled_recovery::{Receipt, RecoveryGrid};
use crate::{
    ComplexFloat, Error, FlowOptions, Integral, IntegralFamily, Precision, Result, RunContext,
};
use serde::{Deserialize, Serialize};
use std::io::Write;
use std::sync::atomic::{AtomicU64, Ordering};
use symbolica::prelude::*;

const MAGIC: &[u8] = b"INTEGRAL-SAMPLE\0\x01";
const RECOVERED_MAGIC: &[u8] = b"INTEGRAL-SAMPLE\0\x02";
static NEXT_FILE: AtomicU64 = AtomicU64::new(0);

#[derive(Serialize, Deserialize)]
struct Envelope {
    key: String,
    digest: String,
    payload: Vec<u8>,
}

#[derive(Serialize, Deserialize)]
struct CompletedSample {
    working_bits: u32,
    values: Vec<ComplexFloat>,
}

#[derive(Serialize, Deserialize)]
struct RecoveredSample {
    sample: CompletedSample,
    receipt: Receipt,
}

pub(crate) struct SampleEvaluation {
    pub(crate) values: Vec<ComplexFloat>,
    pub(crate) recovery: Option<Receipt>,
}

impl From<Vec<ComplexFloat>> for SampleEvaluation {
    fn from(values: Vec<ComplexFloat>) -> Self {
        Self {
            values,
            recovery: None,
        }
    }
}

fn decode<T: serde::de::DeserializeOwned>(bytes: &[u8]) -> Result<T> {
    let (value, consumed) = bincode::serde::decode_from_slice(bytes, bincode::config::standard())
        .map_err(|e| Error::Cache(e.to_string()))?;
    if consumed != bytes.len() {
        return Err(Error::Cache("trailing completed-sample data".into()));
    }
    Ok(value)
}

/// Checkpoint a complete ordered vector, before algebraic projection or fitting.
/// The exact sample, precision, truncation settings and actual sources are keyed;
/// increasing precision cannot turn a prior result into independent validation.
pub(crate) fn evaluate(
    family: &IntegralFamily,
    integrals: &[Integral],
    epsilon: &Rational,
    options: &FlowOptions,
    backend: &dyn crate::ReductionBackend,
    source_identity: Option<&str>,
    compute: impl FnOnce() -> Result<Vec<ComplexFloat>>,
) -> Result<Vec<ComplexFloat>> {
    let Some(directory) = &options.sample_cache_directory else {
        return compute();
    };
    let p = Precision::decimal(options.digits + options.guard_digits)?;
    let key = value_key(
        family,
        integrals,
        epsilon,
        options,
        backend,
        p,
        ("completed-integral-sample-v1", source_identity),
    )?;
    checked_vector(
        directory,
        &key,
        options.reuse_samples,
        p,
        integrals.len(),
        compute,
    )
}

/// Sampled fits bind their original recursion and fit declaration to the
/// nominal sample identity. Only recovered vectors need the v2 payload.
#[allow(clippy::too_many_arguments)]
pub(crate) fn evaluate_sampled(
    family: &IntegralFamily,
    integrals: &[Integral],
    epsilon: &Rational,
    options: &FlowOptions,
    backend: &dyn crate::ReductionBackend,
    context: &RunContext,
    grid: &RecoveryGrid<'_>,
    compute: impl FnOnce() -> Result<SampleEvaluation>,
) -> Result<Vec<ComplexFloat>> {
    context.cancellation.check()?;
    let Some(directory) = &options.sample_cache_directory else {
        return Ok(compute()?.values);
    };
    let p = Precision::decimal(options.digits + options.guard_digits)?;
    let key = sampled_key(family, integrals, epsilon, options, backend, p, grid)?;
    checked_sample(
        directory,
        &key,
        options.reuse_samples,
        p,
        integrals.len(),
        compute,
        |receipt| {
            receipt.validate(grid, options, epsilon, |root, boundary, working| {
                recovery_source_key(
                    family, integrals, epsilon, root, boundary, backend, working, grid,
                )
            })?;
            receipt.report("Resuming recovered", context)?;
            context.cancellation.check()
        },
    )
}

fn sampled_context(grid: &RecoveryGrid<'_>) -> serde_json::Value {
    let (base, leading, last, slot) = grid.declaration();
    serde_json::json!([normalized_settings(base), leading, last, slot.declaration()])
}

fn sampled_key(
    family: &IntegralFamily,
    integrals: &[Integral],
    epsilon: &Rational,
    options: &FlowOptions,
    backend: &dyn crate::ReductionBackend,
    p: Precision,
    grid: &RecoveryGrid<'_>,
) -> Result<String> {
    value_key(
        family,
        integrals,
        epsilon,
        options,
        backend,
        p,
        ("sampled-amf-fit-sample-v2", sampled_context(grid)),
    )
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn recovery_source_key(
    family: &IntegralFamily,
    integrals: &[Integral],
    epsilon: &Rational,
    root: &FlowOptions,
    boundary: &FlowOptions,
    backend: &dyn crate::ReductionBackend,
    working: Precision,
    grid: &RecoveryGrid<'_>,
) -> Result<String> {
    value_key(
        family,
        integrals,
        epsilon,
        root,
        backend,
        working,
        (
            "sampled-amf-fit-recovery-v2",
            serde_json::json!([normalized_settings(boundary), sampled_context(grid)]),
        ),
    )
}

/// Reuse the exact finite-epsilon child value only under the built-in
/// boundary contract. Caller-supplied terminal providers have no public
/// source identity and must bypass this cache, including their descendants.
pub(crate) fn evaluate_boundary(
    family: &IntegralFamily,
    integrals: &[Integral],
    epsilon: &Rational,
    options: &FlowOptions,
    backend: &dyn crate::ReductionBackend,
    p: Precision,
    compute: impl FnOnce() -> Result<Vec<ComplexFloat>>,
) -> Result<Vec<ComplexFloat>> {
    let Some(directory) = &options.recursive_cache_directory else {
        return compute();
    };
    let key = value_key(
        family,
        integrals,
        epsilon,
        options,
        backend,
        p,
        ("builtin-recursive-boundary-v1", None::<&str>),
    )?;
    checked_vector(
        &directory.join("boundary-values-v1"),
        &key,
        options.reuse_samples,
        p,
        integrals.len(),
        compute,
    )
}

fn value_key(
    family: &IntegralFamily,
    integrals: &[Integral],
    epsilon: &Rational,
    options: &FlowOptions,
    backend: &dyn crate::ReductionBackend,
    p: Precision,
    source: (&str, impl Serialize),
) -> Result<String> {
    let identity = serde_json::json!([
        source.0,
        crate::cache::system_key(family, integrals, backend, options)?,
        normalized_settings(options),
        epsilon.to_string(),
        p.bits,
        source.1,
    ]);
    let key =
        blake3::hash(&serde_json::to_vec(&identity).map_err(|e| Error::Cache(e.to_string()))?)
            .to_hex()
            .to_string();
    Ok(key)
}

fn normalized_settings(options: &FlowOptions) -> String {
    let mut settings = options.clone();
    settings.cache_directory = None;
    settings.sample_cache_directory = None;
    settings.recursive_cache_directory = None;
    settings.reuse_samples = true;
    settings.workers = 1;
    format!("{settings:?}")
}

fn checked_vector(
    directory: &std::path::Path,
    key: &str,
    reuse: bool,
    p: Precision,
    width: usize,
    compute: impl FnOnce() -> Result<Vec<ComplexFloat>>,
) -> Result<Vec<ComplexFloat>> {
    checked_sample(
        directory,
        key,
        reuse,
        p,
        width,
        || compute().map(SampleEvaluation::from),
        |_| {
            Err(Error::Cache(
                "unexpected recovery receipt for this sample source".into(),
            ))
        },
    )
}

fn checked_sample(
    directory: &std::path::Path,
    key: &str,
    reuse: bool,
    p: Precision,
    width: usize,
    compute: impl FnOnce() -> Result<SampleEvaluation>,
    resume_recovery: impl FnOnce(&Receipt) -> Result<()>,
) -> Result<Vec<ComplexFloat>> {
    let path = directory.join(format!("sample-{key}.bin"));
    let validate = |entry: &CompletedSample| -> Result<()> {
        if entry.working_bits != p.bits
            || entry.values.len() != width
            || entry
                .values
                .iter()
                .any(|v| !p.finite(v) || v.re.prec() < p.bits || v.im.prec() < p.bits)
        {
            return Err(Error::Cache(
                "completed sample dimensions, precision or values do not match".into(),
            ));
        }
        Ok(())
    };
    if reuse {
        match std::fs::read(&path) {
            Ok(bytes) => {
                let (encoded, recovered) = if let Some(encoded) = bytes.strip_prefix(MAGIC) {
                    (encoded, false)
                } else if let Some(encoded) = bytes.strip_prefix(RECOVERED_MAGIC) {
                    (encoded, true)
                } else {
                    return Err(Error::Cache("incompatible completed-sample codec".into()));
                };
                let envelope: Envelope = decode(encoded)?;
                if envelope.key != key
                    || envelope.digest != blake3::hash(&envelope.payload).to_hex().as_str()
                {
                    return Err(Error::Cache(
                        "completed-sample identity or checksum mismatch".into(),
                    ));
                }
                if recovered {
                    let entry: RecoveredSample = decode(&envelope.payload)?;
                    validate(&entry.sample)?;
                    if entry
                        .sample
                        .values
                        .iter()
                        .any(|v| v.re.prec() != p.bits || v.im.prec() != p.bits)
                    {
                        return Err(Error::Cache(
                            "recovered sample must be rounded to nominal precision".into(),
                        ));
                    }
                    resume_recovery(&entry.receipt)?;
                    return Ok(entry.sample.values);
                }
                let entry: CompletedSample = decode(&envelope.payload)?;
                validate(&entry)?;
                return Ok(entry.values);
            }
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
            Err(e) => return Err(e.into()),
        }
    }
    let SampleEvaluation { values, recovery } = compute()?;
    let entry = CompletedSample {
        working_bits: p.bits,
        values,
    };
    validate(&entry)?;
    let config = bincode::config::standard();
    let (magic, payload, entry) = if let Some(receipt) = recovery {
        let recovered = RecoveredSample {
            sample: entry,
            receipt,
        };
        let payload = bincode::serde::encode_to_vec(&recovered, config);
        (RECOVERED_MAGIC, payload, recovered.sample)
    } else {
        (MAGIC, bincode::serde::encode_to_vec(&entry, config), entry)
    };
    let payload = payload.map_err(|e| Error::Cache(e.to_string()))?;
    let envelope = Envelope {
        key: key.to_owned(),
        digest: blake3::hash(&payload).to_hex().to_string(),
        payload,
    };
    std::fs::create_dir_all(directory)?;
    let temporary = directory.join(format!(
        ".sample-{key}.{}.{}.tmp",
        std::process::id(),
        NEXT_FILE.fetch_add(1, Ordering::Relaxed)
    ));
    let write = (|| -> Result<()> {
        let file = std::fs::OpenOptions::new()
            .create_new(true)
            .write(true)
            .open(&temporary)?;
        let mut writer = std::io::BufWriter::new(file);
        writer.write_all(magic)?;
        bincode::serde::encode_into_std_write(&envelope, &mut writer, bincode::config::standard())
            .map_err(|e| Error::Cache(e.to_string()))?;
        writer.flush()?;
        writer.get_ref().sync_all()?;
        std::fs::rename(&temporary, &path)?;
        Ok(())
    })();
    if write.is_err() {
        let _ = std::fs::remove_file(&temporary);
    }
    write?;
    Ok(entry.values)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn samples_restart_without_promoting_accuracy_and_force_bypasses_only_samples() -> Result<()> {
        let directory = std::env::temp_dir().join(format!(
            "integral-samples-{}-{}",
            std::process::id(),
            NEXT_FILE.fetch_add(1, Ordering::Relaxed)
        ));
        let family = crate::IntegralFamily {
            name: "checkpoint_tadpole".into(),
            loops: vec!["l".into()],
            external: vec![],
            external_gram: vec![],
            propagators: vec![crate::Propagator {
                constant: Atom::num(-1),
                scalar_products: vec![Atom::num(1)],
            }],
            physical_propagators: 1,
            epsilon: symbol!("sample_checkpoint_eps"),
            dimension: 4,
        };
        let integrals = [Integral(vec![1])];
        let epsilon = Rational::from((1, 100));
        let mut options = FlowOptions {
            sample_cache_directory: Some(directory.clone()),
            ..Default::default()
        };
        let backend = crate::RustRedBackend::default();
        let p = Precision::decimal(options.digits + options.guard_digits)?;
        let first = vec![p.rational(&Rational::from((1, 3)))];
        assert_eq!(
            evaluate(
                &family,
                &integrals,
                &epsilon,
                &options,
                &backend,
                None,
                || Ok(first.clone())
            )?,
            first
        );
        assert_eq!(
            evaluate(
                &family,
                &integrals,
                &epsilon,
                &options,
                &backend,
                None,
                || Err(Error::Cancelled)
            )?,
            first
        );
        options.reuse_samples = false;
        assert!(matches!(
            evaluate(
                &family,
                &integrals,
                &epsilon,
                &options,
                &backend,
                None,
                || Err(Error::Cancelled)
            ),
            Err(Error::Cancelled)
        ));
        options.reuse_samples = true;
        assert_eq!(
            evaluate(
                &family,
                &integrals,
                &epsilon,
                &options,
                &backend,
                None,
                || unreachable!()
            )?,
            first
        );
        options.guard_digits += 10;
        assert!(matches!(
            evaluate(
                &family,
                &integrals,
                &epsilon,
                &options,
                &backend,
                None,
                || Err(Error::Cancelled)
            ),
            Err(Error::Cancelled)
        ));
        options.guard_digits -= 10;
        let file = std::fs::read_dir(&directory)?.next().unwrap()?.path();
        // A different supplied connection must never inherit samples from the
        // same physical family evaluated through another declaration.
        assert!(matches!(
            evaluate(
                &family,
                &integrals,
                &epsilon,
                &options,
                &backend,
                Some("connection-a"),
                || Err(Error::Cancelled)
            ),
            Err(Error::Cancelled)
        ));
        assert_eq!(
            evaluate(
                &family,
                &integrals,
                &epsilon,
                &options,
                &backend,
                Some("connection-a"),
                || Ok(first.clone())
            )?,
            first
        );
        assert!(matches!(
            evaluate(
                &family,
                &integrals,
                &epsilon,
                &options,
                &backend,
                Some("connection-b"),
                || Err(Error::Cancelled)
            ),
            Err(Error::Cancelled)
        ));
        assert_eq!(
            evaluate(
                &family,
                &integrals,
                &epsilon,
                &options,
                &backend,
                Some("connection-a"),
                || unreachable!()
            )?,
            first
        );
        let mut bytes = std::fs::read(&file)?;
        *bytes.last_mut().unwrap() ^= 1;
        std::fs::write(&file, bytes)?;
        assert!(matches!(
            evaluate(
                &family,
                &integrals,
                &epsilon,
                &options,
                &backend,
                None,
                || unreachable!()
            ),
            Err(Error::Cache(_))
        ));
        std::fs::remove_dir_all(directory)?;
        Ok(())
    }

    #[test]
    fn recovered_samples_are_atomic_rounded_and_source_bound() -> Result<()> {
        use crate::engine::sampled_recovery::Reason;
        let directory = std::env::temp_dir().join(format!(
            "integral-recovered-sample-{}-{}",
            std::process::id(),
            NEXT_FILE.fetch_add(1, Ordering::Relaxed)
        ));
        let family = IntegralFamily {
            name: "recovered checkpoint".into(),
            loops: vec!["p".into()],
            external: vec![],
            external_gram: vec![],
            propagators: vec![crate::Propagator {
                constant: Atom::num(-1),
                scalar_products: vec![Atom::one()],
            }],
            physical_propagators: 1,
            epsilon: symbol!("checkpoint_recovery_test_eps"),
            dimension: 4,
        };
        let targets = [Integral(vec![1])];
        let epsilon = Rational::from((1, 160000));
        let backend = crate::RustRedBackend::default();
        let options = FlowOptions {
            guard_digits: 64,
            interpolation_margin_digits: 32,
            sample_cache_directory: Some(directory.clone()),
            ..Default::default()
        };
        let context = RunContext::default();
        let base = FlowOptions {
            interpolation_margin_digits: 32,
            ..Default::default()
        };
        let grid = RecoveryGrid::new(&base, -8, 0, crate::engine::GridSlot::Wide(0));
        let sample = |epsilon: &Rational, compute: fn() -> Result<SampleEvaluation>| {
            evaluate_sampled(
                &family, &targets, epsilon, &options, &backend, &context, &grid, compute,
            )
        };
        assert!(matches!(
            sample(&epsilon, || Err(Error::Cancelled)),
            Err(Error::Cancelled)
        ));
        assert!(!directory.exists());

        let root = FlowOptions {
            guard_digits: 96,
            series_order: 96,
            ..options.clone()
        };
        let boundary = FlowOptions {
            guard_digits: 40,
            ..root.clone()
        };
        let high = Precision::decimal(116)?;
        let low = Precision::decimal(84)?;
        let exact = Rational::from((1, 3));
        let rounded = vec![low.round(&high.rational(&exact))];
        // Around 1/3, adjacent p-bit dyadics are spaced by 2^(-p-1).
        let scale = Integer::from(2).pow(u64::from(low.bits) + 1);
        let nearest = (exact * Rational::from(scale.clone())).round_to_nearest_integer();
        assert_eq!(
            rounded[0].re.to_rational(),
            Rational::from((nearest, scale))
        );
        assert!(rounded[0].im.is_zero());
        let source_key = recovery_source_key(
            &family, &targets, &epsilon, &root, &boundary, &backend, high, &grid,
        )?;
        let receipt = Receipt {
            epsilon: epsilon.to_string(),
            source_key,
            root_guard_digits: 96,
            boundary_guard_digits: 40,
            working_bits: high.bits,
            arithmetic_bits: high.bits,
            series_order: 96,
            reason: Reason::Numerical("test endpoint divergence".into()),
        };
        assert_eq!(
            evaluate_sampled(
                &family,
                &targets,
                &epsilon,
                &options,
                &backend,
                &context,
                &grid,
                || {
                    Ok(SampleEvaluation {
                        values: rounded.clone(),
                        recovery: Some(receipt),
                    })
                }
            )?,
            rounded
        );
        assert_eq!(sample(&epsilon, || unreachable!())?, rounded);
        let cancellation = crate::CancellationToken::default();
        let cancel_on_resume = cancellation.clone();
        let cancelling_context = RunContext {
            cancellation,
            progress: Some(std::sync::Arc::new(move |_| cancel_on_resume.cancel())),
        };
        assert!(matches!(
            evaluate_sampled(
                &family,
                &targets,
                &epsilon,
                &options,
                &backend,
                &cancelling_context,
                &grid,
                || unreachable!(),
            ),
            Err(Error::Cancelled)
        ));
        assert!(matches!(
            evaluate(
                &family,
                &targets,
                &epsilon,
                &options,
                &backend,
                None,
                || Err(Error::Cancelled)
            ),
            Err(Error::Cancelled)
        ));
        let wrong_coordinate = -epsilon.clone();
        assert!(matches!(
            sample(&wrong_coordinate, || Err(Error::Cancelled)),
            Err(Error::Cancelled)
        ));
        let file = std::fs::read_dir(&directory)?.next().unwrap()?.path();
        let valid = std::fs::read(&file)?;
        let mut envelope: Envelope = decode(valid.strip_prefix(RECOVERED_MAGIC).unwrap())?;
        let mut entry: RecoveredSample = decode(&envelope.payload)?;
        for bad_source in [false, true] {
            if bad_source {
                entry.receipt.source_key = "wrong source".into();
            } else {
                entry.receipt.epsilon = wrong_coordinate.to_string();
            }
            envelope.payload =
                bincode::serde::encode_to_vec(&entry, bincode::config::standard()).unwrap();
            envelope.digest = blake3::hash(&envelope.payload).to_hex().to_string();
            let mut bytes = RECOVERED_MAGIC.to_vec();
            bytes.extend(
                bincode::serde::encode_to_vec(&envelope, bincode::config::standard()).unwrap(),
            );
            std::fs::write(&file, bytes)?;
            assert!(matches!(
                sample(&epsilon, || unreachable!()),
                Err(Error::Cache(_))
            ));
            entry.receipt.epsilon = epsilon.to_string();
        }
        let alternate_base = FlowOptions {
            guard_digits: 41,
            ..base.clone()
        };
        let alternate_grid =
            RecoveryGrid::new(&alternate_base, -8, 0, crate::engine::GridSlot::Wide(0));
        let alternate_boundary = FlowOptions {
            guard_digits: 41,
            ..boundary
        };
        entry.receipt.boundary_guard_digits = 41;
        entry.receipt.source_key = recovery_source_key(
            &family,
            &targets,
            &epsilon,
            &root,
            &alternate_boundary,
            &backend,
            high,
            &alternate_grid,
        )?;
        envelope.payload =
            bincode::serde::encode_to_vec(&entry, bincode::config::standard()).unwrap();
        envelope.digest = blake3::hash(&envelope.payload).to_hex().to_string();
        let mut bytes = RECOVERED_MAGIC.to_vec();
        bytes
            .extend(bincode::serde::encode_to_vec(&envelope, bincode::config::standard()).unwrap());
        std::fs::write(&file, &bytes)?;
        assert!(matches!(
            sample(&epsilon, || unreachable!()),
            Err(Error::Cache(_))
        ));
        envelope.key = sampled_key(
            &family,
            &targets,
            &epsilon,
            &options,
            &backend,
            low,
            &alternate_grid,
        )?;
        let alternate_file = directory.join(format!("sample-{}.bin", envelope.key));
        let mut alternate_bytes = RECOVERED_MAGIC.to_vec();
        alternate_bytes
            .extend(bincode::serde::encode_to_vec(&envelope, bincode::config::standard()).unwrap());
        std::fs::write(alternate_file, alternate_bytes)?;
        assert_eq!(
            evaluate_sampled(
                &family,
                &targets,
                &epsilon,
                &options,
                &backend,
                &context,
                &alternate_grid,
                || unreachable!()
            )?,
            rounded
        );
        std::fs::write(&file, &valid[..valid.len() - 1])?;
        assert!(matches!(
            sample(&epsilon, || unreachable!()),
            Err(Error::Cache(_))
        ));
        std::fs::remove_dir_all(directory)?;
        Ok(())
    }
    #[test]
    fn sampled_cache_binds_colliding_nominal_fit_callers_before_any_read_or_write() -> Result<()> {
        use crate::engine::sampled_recovery::Reason;

        let directory = std::env::temp_dir().join(format!(
            "integral-sampled-caller-{}-{}",
            std::process::id(),
            NEXT_FILE.fetch_add(1, Ordering::Relaxed)
        ));
        let family = IntegralFamily {
            name: "caller scope test".into(),
            loops: vec!["p".into()],
            external: vec![],
            external_gram: vec![],
            propagators: vec![crate::Propagator {
                constant: -Atom::one(),
                scalar_products: vec![Atom::one()],
            }],
            physical_propagators: 1,
            epsilon: symbol!("sampled_caller_scope_test_eps"),
            dimension: 4,
        };
        let backend = crate::RustRedBackend::default();
        let targets = [Integral(vec![1])];
        let context = RunContext::default();
        let a = FlowOptions {
            interpolation_margin_digits: 32,
            series_order: 96,
            ..Default::default()
        };
        let b = FlowOptions {
            series_order: 80,
            ..a.clone()
        };
        let a_grid = RecoveryGrid::new(&a, -8, -7, crate::engine::GridSlot::Wide(1));
        let b_grid = RecoveryGrid::new(&b, -8, -8, crate::engine::GridSlot::Wide(1));
        let epsilon = Rational::from((2, 5625));
        let profile = |last, attempt| {
            crate::epsilon::EpsilonFitProfile::with_interpolation_margin(
                20, 40, -8, last, attempt, 32,
            )
        };
        // Both second grids hold the coordinate and both fits reach it at
        // 92 digits, 32 above their first grids.
        assert_eq!(profile(-7, 1)?.samples[14], epsilon);
        assert_eq!(profile(-8, 1)?.samples[14], epsilon);
        for last in [-7, -8] {
            assert_eq!(profile(last, 0)?.working_digits + 32, 92);
            assert!(profile(last, 1)?.working_digits < 92);
        }
        let options = FlowOptions {
            guard_digits: 72,
            sample_cache_directory: Some(directory.clone()),
            ..a.clone()
        };
        let p = Precision::decimal(92)?;
        assert_eq!(p.bits, 322);
        let key = |grid| sampled_key(&family, &targets, &epsilon, &options, &backend, p, grid);
        let keys = [key(&a_grid)?, key(&b_grid)?];
        assert_ne!(keys[0], keys[1]);
        let paths = keys
            .each_ref()
            .map(|key| directory.join(format!("sample-{key}.bin")));
        let grids = [&a_grid, &b_grid];
        let generic = vec![p.i(9)];
        assert_eq!(
            evaluate(
                &family,
                &targets,
                &epsilon,
                &options,
                &backend,
                None,
                || Ok(generic.clone())
            )?,
            generic
        );
        let compute = |grid: &RecoveryGrid<'_>, opts: &FlowOptions, value| {
            evaluate_sampled(
                &family,
                &targets,
                &epsilon,
                opts,
                &backend,
                &context,
                grid,
                || Ok(vec![p.i(value)].into()),
            )
        };
        for order in [[0, 1], [1, 0]] {
            for i in order {
                let nominal_value = i as i64 + 1;
                assert_eq!(
                    compute(grids[i], &options, nominal_value)?,
                    vec![p.i(nominal_value)]
                );
                assert!(std::fs::read(&paths[i])?.starts_with(MAGIC));
            }
            let forced = FlowOptions {
                reuse_samples: false,
                ..options.clone()
            };
            let started = std::sync::Barrier::new(2);
            std::thread::scope(|scope| -> Result<()> {
                // Force two concurrent writes with the same nominal options and
                // exact coordinate, but different fit declarations.
                let (family, targets, epsilon, backend, context) =
                    (&family, &targets, &epsilon, &backend, &context);
                let handles = [0, 1].map(|i| {
                    let started = &started;
                    let forced = &forced;
                    scope.spawn(move || {
                        evaluate_sampled(
                            family,
                            targets,
                            epsilon,
                            forced,
                            backend,
                            context,
                            grids[i],
                            || {
                                started.wait();
                                Ok(vec![p.i(i as i64 + 3)].into())
                            },
                        )
                    })
                });
                for (i, handle) in handles.into_iter().enumerate() {
                    assert_eq!(handle.join().unwrap()?, vec![p.i(i as i64 + 3)]);
                }
                Ok(())
            })?;
            for i in order {
                assert_eq!(compute(grids[i], &options, 99)?, vec![p.i(i as i64 + 3)]);
            }
            for path in &paths {
                std::fs::remove_file(path)?;
            }
        }
        assert_eq!(
            evaluate(
                &family,
                &targets,
                &epsilon,
                &options,
                &backend,
                None,
                || unreachable!()
            )?,
            generic
        );

        let high = FlowOptions {
            guard_digits: 104,
            series_order: 112,
            ..options.clone()
        };
        let boundary = FlowOptions {
            guard_digits: 40,
            ..high.clone()
        };
        let working = Precision::decimal(124)?;
        assert_eq!(working.bits, 428);
        let sources = [
            recovery_source_key(
                &family, &targets, &epsilon, &high, &boundary, &backend, working, &a_grid,
            )?,
            recovery_source_key(
                &family, &targets, &epsilon, &high, &boundary, &backend, working, &b_grid,
            )?,
        ];
        assert_ne!(sources[0], sources[1]);
        for i in [0, 1] {
            let receipt = Receipt {
                epsilon: epsilon.to_string(),
                source_key: sources[i].clone(),
                root_guard_digits: 104,
                boundary_guard_digits: 40,
                working_bits: 428,
                arithmetic_bits: 428,
                series_order: 112,
                reason: Reason::Numerical("caller scope test".into()),
            };
            let expected = vec![p.i(i as i64 + 5)];
            assert_eq!(
                evaluate_sampled(
                    &family,
                    &targets,
                    &epsilon,
                    &options,
                    &backend,
                    &context,
                    grids[i],
                    || Ok(SampleEvaluation {
                        values: expected.clone(),
                        recovery: Some(receipt)
                    }),
                )?,
                expected
            );
            assert_eq!(compute(grids[i], &options, 99)?, expected);
        }
        let authentic = [std::fs::read(&paths[0])?, std::fs::read(&paths[1])?];
        for [origin, destination] in [[0, 1], [1, 0]] {
            // Re-sign the outer key while preserving the other call's actual
            // higher source. Payload digest is already valid.
            let mut moved: Envelope =
                decode(authentic[origin].strip_prefix(RECOVERED_MAGIC).unwrap())?;
            moved.key = keys[destination].clone();
            let mut bytes = RECOVERED_MAGIC.to_vec();
            bytes.extend(
                bincode::serde::encode_to_vec(&moved, bincode::config::standard()).unwrap(),
            );
            std::fs::write(&paths[destination], bytes)?;
            assert!(matches!(
                compute(grids[destination], &options, 99),
                Err(Error::Cache(_))
            ));
            std::fs::write(&paths[destination], &authentic[destination])?;
        }
        std::fs::remove_dir_all(directory)?;
        Ok(())
    }
}
