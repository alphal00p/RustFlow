//! Diagnostic record of shared-graph requests, for offline build benchmarks.
//!
//! With `RUSTFLOW_DAG_DUMP=<directory>` set, every request a [`DagBackend`]
//! receives is appended as one JSON line to `<directory>/<family label>.jsonl`:
//! the family (Symbolica atoms in their exported binary form, hex encoded),
//! the native search options, the regulator fiber and the targets, with a
//! wall-clock time stamp. Nothing is read back by the solver and no search
//! or replay depends on the record; a failed write is ignored.
use super::*;
use std::io::Write;
use std::sync::OnceLock;

fn directory() -> Option<&'static std::path::PathBuf> {
    static DIRECTORY: OnceLock<Option<std::path::PathBuf>> = OnceLock::new();
    DIRECTORY
        .get_or_init(|| std::env::var_os("RUSTFLOW_DAG_DUMP").map(Into::into))
        .as_ref()
}

fn hex(atom: &Atom) -> String {
    let mut bytes = Vec::new();
    if atom.as_view().export(&mut bytes).is_err() {
        return String::new();
    }
    bytes.iter().map(|b| format!("{b:02x}")).collect()
}

pub(super) fn family_json(family: &IntegralFamily) -> serde_json::Value {
    serde_json::json!({
        "name": family.name,
        "loops": family.loops,
        "external": family.external,
        "external_gram": family
            .external_gram
            .iter()
            .map(|row| row.iter().map(hex).collect::<Vec<_>>())
            .collect::<Vec<_>>(),
        "propagators": family
            .propagators
            .iter()
            .map(|p| serde_json::json!({
                "constant": hex(&p.constant),
                "scalar_products": p.scalar_products.iter().map(hex).collect::<Vec<_>>(),
            }))
            .collect::<Vec<_>>(),
        "physical_propagators": family.physical_propagators,
        "epsilon": hex(&Atom::var(family.epsilon)),
        "dimension": family.dimension,
    })
}

pub(super) fn backend_json(
    backend: &RustRedBackend,
    substitution: crate::native::ExactSubstitution,
) -> serde_json::Value {
    serde_json::json!({
        "max_depth": backend.max_depth,
        "max_targets": backend.max_targets,
        "include_lorentz": backend.include_lorentz,
        "max_exact_frontier": backend.max_exact_frontier,
        "max_backward_frontier": backend.max_backward_frontier,
        "max_sector_batch": backend.max_sector_batch,
        "native_workers": backend.native_workers,
        "factorized": backend.factorized,
        "bubble_subloops": backend.bubble_subloops,
        "parametric_rules": backend.parametric_rules,
        "symmetry_rules": backend.symmetry_rules,
        "substitution": format!("{substitution:?}"),
    })
}

/// Append one request of `label`'s family, if a dump directory is set.
pub(super) fn record(
    label: &str,
    family: &IntegralFamily,
    profile: &NativeDagProfile<'_>,
    epsilon: &Rational,
    targets: &[Integral],
) {
    let Some(directory) = directory() else {
        return;
    };
    let now = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0.0, |d| d.as_secs_f64());
    let line = serde_json::json!({
        "t": now,
        "thread": format!("{:?}", std::thread::current().id()),
        "label": label,
        "epsilon": epsilon.to_string(),
        "epsilon_atom": hex(&Atom::num(epsilon.clone())),
        "targets": targets.iter().map(|t| &t.0).collect::<Vec<_>>(),
        "family": family_json(family),
        "backend": backend_json(profile.backend, profile.substitution),
    });
    let name = label
        .chars()
        .map(|c| if c.is_ascii_alphanumeric() { c } else { '_' })
        .collect::<String>();
    let _ = std::fs::create_dir_all(directory);
    append_line(&directory.join(format!("{name}.jsonl")), &line.to_string());
}

/// Append `line` and a newline to `path`. Concurrent requests append to the
/// same file, and formatting a JSON value straight into it issues many small
/// writes, which interleaved; one write per record, under a process-wide
/// lock, keeps every record a whole line.
fn append_line(path: &std::path::Path, line: &str) {
    static WRITE: std::sync::Mutex<()> = std::sync::Mutex::new(());
    let record = format!("{line}\n");
    let _guard = WRITE.lock().unwrap_or_else(|poisoned| poisoned.into_inner());
    if let Ok(mut file) = std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(path)
    {
        let _ = file.write_all(record.as_bytes());
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn concurrent_records_stay_whole_lines() {
        let path = std::env::temp_dir().join(format!(
            "rustflow-dump-lines-{}-{:?}.jsonl",
            std::process::id(),
            std::time::SystemTime::now()
        ));
        std::thread::scope(|scope| {
            for writer in 0..8 {
                let path = &path;
                scope.spawn(move || {
                    for index in 0..40 {
                        let line = serde_json::json!({
                            "writer": writer,
                            "index": index,
                            "payload": "x".repeat(20_000 + 997 * index),
                        });
                        super::append_line(path, &line.to_string());
                    }
                });
            }
        });
        let text = std::fs::read_to_string(&path).unwrap();
        let _ = std::fs::remove_file(&path);
        let mut seen = text
            .lines()
            .map(|line| {
                let value = serde_json::from_str::<serde_json::Value>(line).unwrap();
                (value["writer"].as_u64().unwrap(), value["index"].as_u64().unwrap())
            })
            .collect::<Vec<_>>();
        seen.sort_unstable();
        let expected = (0..8)
            .flat_map(|writer| (0..40).map(move |index| (writer, index)))
            .collect::<Vec<_>>();
        assert_eq!(seen, expected);
    }
}
