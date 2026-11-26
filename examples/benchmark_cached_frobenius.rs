//! Replay a fixed-regulator cached auxiliary system, without running IBP or a Laurent fit.
//! Usage: benchmark_cached_frobenius SYSTEM.json zero|infinity ORDER WORKING_BITS
use serde::Deserialize;
use std::{collections::HashMap, io::BufReader, path::Path, time::Instant};
use symbolica::prelude::*;
use symbolica_amflow::{DifferentialSystem, Precision, RunContext};

#[derive(Deserialize)]
struct Entry {
    version: u32,
    key: String,
    digest: String,
    payload: Vec<u8>,
}

#[derive(Deserialize)]
struct StoredMatrix {
    matrix: Vec<Vec<Vec<u8>>>,
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let [path, endpoint, order, bits] = args.as_slice() else {
        return Err("expected SYSTEM.json zero|infinity ORDER WORKING_BITS".into());
    };
    let path = Path::new(path);
    let order: usize = order.parse()?;
    let bits: u32 = bits.parse()?;
    if !(64..=1_000_000).contains(&bits) || order == 0 {
        return Err("invalid benchmark order or working precision".into());
    }
    let entry: Entry = serde_json::from_reader(BufReader::new(std::fs::File::open(path)?))?;
    if entry.version != 1
        || path.file_name().and_then(|n| n.to_str()) != Some(&format!("system-{}.json", entry.key))
        || blake3::hash(&entry.payload).to_hex().as_str() != entry.digest
    {
        return Err("symbolic cache key, version, or payload checksum mismatch".into());
    }
    let stored: StoredMatrix = serde_json::from_slice(&entry.payload)?;
    let mut atoms = HashMap::new();
    let mut matrix = Vec::new();
    for row in stored.matrix {
        let mut decoded = Vec::with_capacity(row.len());
        for data in row {
            let value = match atoms.entry(data) {
                std::collections::hash_map::Entry::Occupied(e) => e.into_mut(),
                std::collections::hash_map::Entry::Vacant(e) => {
                    let mut bytes = e.key().as_slice();
                    let value = Atom::import(&mut bytes, None)?;
                    if !bytes.is_empty() {
                        return Err("trailing serialized atom data".into());
                    }
                    e.insert(value)
                }
            };
            decoded.push(value.clone());
        }
        matrix.push(decoded);
    }
    let system = DifferentialSystem {
        variable: symbol!("symbolica_amflow::eta"),
        matrix,
    };
    system.validate()?;
    let n = system.matrix.len();
    let off_diagonal = system
        .matrix
        .iter()
        .enumerate()
        .map(|(i, row)| {
            row.iter()
                .enumerate()
                .filter(|(j, x)| i != *j && !x.is_zero())
                .count()
        })
        .sum::<usize>();
    let system = match endpoint.as_str() {
        "zero" => system,
        "infinity" => system.invert_variable(symbol!("symbolica_amflow::z")),
        _ => return Err("expected zero or infinity".into()),
    };
    let context = RunContext::default();
    let start = Instant::now();
    let exact = system.prepare_frobenius(&context)?;
    let preparation_seconds = start.elapsed().as_secs_f64();
    let start = Instant::now();
    let basis = exact.evaluate(Precision { bits }, &Default::default(), order, &context)?;
    let recurrence_seconds = start.elapsed().as_secs_f64();
    // Compare every complex coefficient, exponent, logarithmic degree and pole order.
    let mut hash = blake3::Hasher::new();
    for c in &basis.columns {
        bincode::serde::encode_into_std_write(
            (c.exponent.to_canonical_string(), &c.coefficients),
            &mut hash,
            bincode::config::standard(),
        )?;
    }
    println!(
        "{}",
        serde_json::json!({
            "source_key":entry.key, "source_payload_digest":entry.digest,
            "masters":n, "off_diagonal_entries":off_diagonal, "endpoint":endpoint,
            "order":order, "bits":bits, "distinct_exponents":exact.exponents().len(),
            "preparation_seconds":preparation_seconds, "recurrence_seconds":recurrence_seconds,
            "basis_digest":hash.finalize().to_hex().to_string(),
        })
    );
    Ok(())
}
