//! Offline benchmark of large replays (test builds only).
//!
//! With `RUSTFLOW_REPLAY_DUMP=<directory>` set in a test build, every replay
//! of at least `RUSTFLOW_REPLAY_DUMP_MIN` (default 16,384) retained nodes
//! writes its graph once to `<directory>/<label>.graph` (the raw reduction
//! and searched integrals, atoms in their exported binary form) and appends
//! the request (fiber, target groups, substitution) to
//! `<directory>/<label>.requests.jsonl`. Run the request-dump bench of
//! `reduction::symbolic_dag` with `RUSTFLOW_DAG_BENCH_ALL=1` to fill it.
//!
//! `RUSTFLOW_REPLAY_BENCH=<directory>/<label> cargo test --release --lib --
//! --ignored bench_dumped_replays --nocapture` then loads the graph and
//! replays its requests (`RUSTFLOW_REPLAY_BENCH_REQUESTS`, a comma list of
//! request indices, default all) in `RUSTFLOW_REPLAY_BENCH_MODE` (`modular`,
//! the default, or `exact`) with `RUSTFLOW_REPLAY_BENCH_WORK` proof work
//! units (default the fixed default budget), printing each replay's time,
//! report and a digest of its rows: a digest equal across revisions means
//! identical rows in identical form.
use super::*;
use std::io::{Read, Write};

fn put_u64(out: &mut Vec<u8>, v: u64) {
    out.extend_from_slice(&v.to_le_bytes());
}

fn put_integral(out: &mut Vec<u8>, i: &Integral) {
    put_u64(out, i.0.len() as u64);
    for p in &i.0 {
        out.extend_from_slice(&p.to_le_bytes());
    }
}

fn put_atom(out: &mut Vec<u8>, a: &Atom) {
    let mut bytes = Vec::new();
    a.as_view().export(&mut bytes).unwrap();
    put_u64(out, bytes.len() as u64);
    out.extend_from_slice(&bytes);
}

struct Reader<'a>(&'a [u8]);

impl Reader<'_> {
    fn u64(&mut self) -> u64 {
        let (head, rest) = self.0.split_at(8);
        self.0 = rest;
        u64::from_le_bytes(head.try_into().unwrap())
    }
    fn integral(&mut self) -> Integral {
        let n = self.u64() as usize;
        let (head, rest) = self.0.split_at(2 * n);
        self.0 = rest;
        Integral(
            head.chunks(2)
                .map(|c| i16::from_le_bytes([c[0], c[1]]))
                .collect(),
        )
    }
    fn atom(&mut self) -> Atom {
        let n = self.u64() as usize;
        let (mut head, rest) = self.0.split_at(n);
        self.0 = rest;
        Atom::import(&mut head, None).unwrap()
    }
}

/// The graph as bytes: rules, residuals, guards and searched integrals.
pub(super) fn encode(graph: &RawGraph) -> Vec<u8> {
    let (reduction, visited) = graph.to_parts();
    let mut out = b"RFRG1\0\0\0".to_vec();
    put_u64(&mut out, reduction.rules.len() as u64);
    for (lhs, terms) in &reduction.rules {
        put_integral(&mut out, lhs);
        put_u64(&mut out, terms.len() as u64);
        for (rhs, c) in terms {
            put_integral(&mut out, rhs);
            put_atom(&mut out, c);
        }
    }
    put_u64(&mut out, reduction.residuals.len() as u64);
    for r in &reduction.residuals {
        put_integral(&mut out, r);
    }
    put_u64(&mut out, reduction.nonzero_conditions.len() as u64);
    for g in &reduction.nonzero_conditions {
        put_atom(&mut out, g);
    }
    put_u64(&mut out, visited.len() as u64);
    for v in &visited {
        put_integral(&mut out, v);
    }
    out
}

pub(super) fn decode(bytes: &[u8]) -> RawGraph {
    assert_eq!(&bytes[..8], b"RFRG1\0\0\0");
    let mut r = Reader(&bytes[8..]);
    let mut rules = BTreeMap::new();
    for _ in 0..r.u64() {
        let lhs = r.integral();
        let mut terms = LinearCombination::new();
        for _ in 0..r.u64() {
            let rhs = r.integral();
            terms.insert(rhs, r.atom());
        }
        rules.insert(lhs, terms);
    }
    let residuals = (0..r.u64()).map(|_| r.integral()).collect();
    let nonzero_conditions = (0..r.u64()).map(|_| r.atom()).collect();
    let visited = (0..r.u64()).map(|_| r.integral()).collect();
    RawGraph::new(
        Reduction {
            rules,
            residuals,
            nonzero_conditions,
        },
        visited,
    )
    .unwrap()
}

fn label(graph: &RawGraph) -> String {
    format!(
        "n{}_r{}_t{}_c{}",
        graph.len(),
        graph.rules(),
        graph.terms(),
        graph.distinct_coefficients()
    )
}

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|b| format!("{b:02x}")).collect()
}

fn unhex(text: &str) -> Vec<u8> {
    (0..text.len())
        .step_by(2)
        .map(|i| u8::from_str_radix(&text[i..i + 2], 16).unwrap())
        .collect()
}

/// Record a replay request, and its graph once, if a dump directory is set.
pub(super) fn record(
    graph: &RawGraph,
    retained: usize,
    groups: &[Vec<Integral>],
    fiber: &EpsilonFiber,
    substitution: ExactSubstitution,
) {
    let Some(directory) = std::env::var_os("RUSTFLOW_REPLAY_DUMP") else {
        return;
    };
    let minimum = std::env::var("RUSTFLOW_REPLAY_DUMP_MIN")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(16_384usize);
    if retained < minimum {
        return;
    }
    static WRITE: std::sync::Mutex<()> = std::sync::Mutex::new(());
    let _guard = WRITE.lock().unwrap_or_else(|p| p.into_inner());
    let directory = std::path::PathBuf::from(directory);
    let _ = std::fs::create_dir_all(&directory);
    let name = label(graph);
    let path = directory.join(format!("{name}.graph"));
    if !path.exists() {
        std::fs::write(&path, encode(graph)).unwrap();
    }
    let mut symbol = Vec::new();
    Atom::var(fiber.symbol)
        .as_view()
        .export(&mut symbol)
        .unwrap();
    let mut value = Vec::new();
    Atom::num(fiber.value.clone())
        .as_view()
        .export(&mut value)
        .unwrap();
    let line = serde_json::json!({
        "epsilon": fiber.value.to_string(),
        "symbol": hex(&symbol),
        "value": hex(&value),
        "groups": groups.iter().map(|g| g.iter().map(|t| &t.0).collect::<Vec<_>>()).collect::<Vec<_>>(),
        "substitution": format!("{substitution:?}"),
        "retained": retained,
    });
    let mut file = std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(directory.join(format!("{name}.requests.jsonl")))
        .unwrap();
    file.write_all(format!("{line}\n").as_bytes()).unwrap();
}

/// A digest of replayed rows: equal digests mean identical rows in
/// identical form.
pub(super) fn digest(replays: &[RawReplay]) -> String {
    let mut hash = blake3::Hasher::new();
    for replay in replays {
        match replay {
            RawReplay::Reduced(reduction) => {
                hash.update(b"R");
                for (target, terms) in &reduction.rules {
                    hash.update(format!("{target:?}").as_bytes());
                    for (leaf, c) in terms {
                        hash.update(format!("{leaf:?}").as_bytes());
                        let mut bytes = Vec::new();
                        c.as_view().export(&mut bytes).unwrap();
                        hash.update(&bytes);
                    }
                }
                hash.update(format!("{:?}", reduction.residuals).as_bytes());
                for g in &reduction.nonzero_conditions {
                    let mut bytes = Vec::new();
                    g.as_view().export(&mut bytes).unwrap();
                    hash.update(&bytes);
                }
            }
            RawReplay::Uncovered(leaves) => {
                hash.update(format!("U{leaves:?}").as_bytes());
            }
        }
    }
    hash.finalize().to_hex()[..16].to_string()
}

pub(super) struct Request {
    pub(super) fiber: EpsilonFiber,
    pub(super) groups: Vec<Vec<Integral>>,
    pub(super) substitution: ExactSubstitution,
}

pub(super) fn load(base: &str) -> (RawGraph, Vec<Request>) {
    let mut bytes = Vec::new();
    std::fs::File::open(format!("{base}.graph"))
        .unwrap()
        .read_to_end(&mut bytes)
        .unwrap();
    let graph = decode(&bytes);
    drop(bytes);
    let text = std::fs::read_to_string(format!("{base}.requests.jsonl")).unwrap();
    let requests = text
        .lines()
        .map(|line| {
            let v: serde_json::Value = serde_json::from_str(line).unwrap();
            let symbol = Atom::import(&mut unhex(v["symbol"].as_str().unwrap()).as_slice(), None)
                .unwrap()
                .get_symbol()
                .unwrap();
            let value =
                Atom::import(&mut unhex(v["value"].as_str().unwrap()).as_slice(), None).unwrap();
            let value = match value.as_view() {
                AtomView::Num(n) => match n.get_coeff_view().to_owned() {
                    symbolica::coefficient::Coefficient::Complex(c) => c.re,
                    _ => panic!("not rational"),
                },
                _ => panic!("not a number"),
            };
            let groups = v["groups"]
                .as_array()
                .unwrap()
                .iter()
                .map(|g| {
                    g.as_array()
                        .unwrap()
                        .iter()
                        .map(|t| {
                            Integral(
                                t.as_array()
                                    .unwrap()
                                    .iter()
                                    .map(|n| n.as_i64().unwrap() as i16)
                                    .collect(),
                            )
                        })
                        .collect()
                })
                .collect();
            let text = v["substitution"].as_str().unwrap();
            let substitution = if text == "Adaptive" {
                ExactSubstitution::Adaptive
            } else {
                ExactSubstitution::TerminalLimit(
                    text.trim_start_matches("TerminalLimit(")
                        .trim_end_matches(')')
                        .parse()
                        .unwrap(),
                )
            };
            Request {
                fiber: EpsilonFiber { symbol, value },
                groups,
                substitution,
            }
        })
        .collect();
    (graph, requests)
}

/// Peak resident bytes of this process so far (`VmHWM`).
fn peak_rss() -> usize {
    std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|s| {
            s.lines()
                .find(|l| l.starts_with("VmHWM:"))
                .and_then(|l| l.split_whitespace().nth(1)?.parse::<usize>().ok())
        })
        .map_or(0, |kb| kb * 1024)
}

/// Heap bytes in use (glibc).
fn heap_in_use() -> usize {
    // SAFETY: `mallinfo2` only reads the allocator's statistics.
    let info = unsafe { libc::mallinfo2() };
    info.uordblks + info.hblkhd
}

/// The largest heap growth over `before` while `f` runs, sampled every
/// millisecond, and the value of `f`.
fn heap_peak<T>(f: impl FnOnce() -> T) -> (usize, T) {
    let before = heap_in_use();
    let done = std::sync::atomic::AtomicBool::new(false);
    let peak = std::sync::atomic::AtomicUsize::new(before);
    std::thread::scope(|scope| {
        scope.spawn(|| {
            while !done.load(std::sync::atomic::Ordering::Relaxed) {
                peak.fetch_max(heap_in_use(), std::sync::atomic::Ordering::Relaxed);
                std::thread::sleep(std::time::Duration::from_millis(1));
            }
        });
        let value = f();
        done.store(true, std::sync::atomic::Ordering::Relaxed);
        (
            peak.load(std::sync::atomic::Ordering::Relaxed)
                .saturating_sub(before),
            value,
        )
    })
}

#[test]
#[ignore = "benchmark: set RUSTFLOW_REPLAY_BENCH to a replay dump"]
fn bench_dumped_replays() {
    let base = std::env::var("RUSTFLOW_REPLAY_BENCH").expect("RUSTFLOW_REPLAY_BENCH");
    let started = std::time::Instant::now();
    let (graph, requests) = load(&base);
    eprintln!(
        "loaded {} ({} requests) in {:.3} s; rss {:.1} MB",
        label(&graph),
        requests.len(),
        started.elapsed().as_secs_f64(),
        peak_rss() as f64 / 1e6
    );
    let selected = std::env::var("RUSTFLOW_REPLAY_BENCH_REQUESTS")
        .ok()
        .map(|s| {
            s.split(',')
                .map(|k| k.trim().parse::<usize>().unwrap())
                .collect::<Vec<_>>()
        })
        .unwrap_or_else(|| (0..requests.len()).collect());
    let mode = match std::env::var("RUSTFLOW_REPLAY_BENCH_MODE").as_deref() {
        Ok("exact") => ReplayMode::Exact,
        _ => ReplayMode::default(),
    };
    let budget = match std::env::var("RUSTFLOW_REPLAY_BENCH_WORK") {
        Ok(w) if w == "skip" => ReplayBudget::Skip,
        Ok(w) => ReplayBudget::Work(w.parse::<f64>().unwrap() as u128),
        Err(_) => ReplayBudget::default(),
    };
    // With RUSTFLOW_REPLAY_BENCH_COMPARE=1 every request replays with the
    // generic exact arithmetic first, and the digests must agree.
    let compare = std::env::var("RUSTFLOW_REPLAY_BENCH_COMPARE").is_ok_and(|v| v == "1");
    let generic = std::env::var("RUSTFLOW_REPLAY_BENCH_GENERIC").is_ok_and(|v| v == "1");
    // Parsed coefficients are kept across requests, as a snapshot keeps
    // them across fibers, unless RUSTFLOW_REPLAY_BENCH_UNCACHED=1.
    let uncached = std::env::var("RUSTFLOW_REPLAY_BENCH_UNCACHED").is_ok_and(|v| v == "1");
    let cache = super::ReplayCache::default();
    // With RUSTFLOW_REPLAY_BENCH_HELPERS=N, N idle pool threads may help the
    // replay (its leaf work and its proof primes), as idle fit workers do.
    let helpers = std::env::var("RUSTFLOW_REPLAY_BENCH_HELPERS")
        .map_or(0, |n| n.parse::<usize>().unwrap());
    let pool = (helpers > 0).then(|| {
        Arc::new(
            rayon::ThreadPoolBuilder::new()
                .num_threads(helpers)
                .build()
                .unwrap(),
        )
    });
    let dags = pool.as_ref().map(|pool| {
        let dags = Arc::new(crate::reduction::SymbolicDags::with_helpers(1, 4 << 30, helpers));
        dags.attach_pool(pool);
        dags
    });
    let context = dags.as_ref().map_or_else(RunContext::default, |dags| {
        RunContext::default().with_symbolic_dags(dags)
    });
    for k in selected {
        let request = &requests[k];
        let groups = request.groups.iter().map(Vec::as_slice).collect::<Vec<_>>();
        let run = |generic: bool| {
            super::GENERIC_ROWS.with(|g| g.set(generic));
            let started = std::time::Instant::now();
            let (heap, (replays, report)) = heap_peak(|| {
                let cache = (!generic && !uncached).then_some(&cache);
                super::prepare_cached_replay(&graph, cache, &groups, &context)
                    .unwrap()
                    .replay(&request.fiber, request.substitution, &context, mode, budget)
                    .unwrap()
            });
            super::GENERIC_ROWS.with(|g| g.set(false));
            (
                started.elapsed().as_secs_f64(),
                digest(&replays),
                report,
                heap,
            )
        };
        let reference = compare.then(|| run(true));
        let (seconds, digest, report, heap) = run(generic);
        eprintln!(
            "request {k} epsilon={} groups={:?}: {seconds:.3} s{}, digest {digest}, heap peak +{:.1} MB, rss {:.1} MB; {report}",
            request.fiber.value,
            request.groups.iter().map(Vec::len).collect::<Vec<_>>(),
            if generic { " (generic)" } else { "" },
            heap as f64 / 1e6,
            peak_rss() as f64 / 1e6
        );
        if let Some((generic_seconds, generic_digest, generic_report, generic_heap)) = reference {
            eprintln!(
                "  generic: {generic_seconds:.3} s (exact {:.3} s vs {:.3} s), digest {generic_digest}, heap peak +{:.1} MB",
                generic_report.exact_seconds,
                report.exact_seconds,
                generic_heap as f64 / 1e6
            );
            assert_eq!(
                digest, generic_digest,
                "request {k}: rows differ from the generic arithmetic"
            );
        }
    }
}

/// Seconds of `f`, and its value.
fn timed<T>(f: impl FnOnce() -> T) -> (f64, T) {
    let started = std::time::Instant::now();
    let value = f();
    (started.elapsed().as_secs_f64(), value)
}

/// Bits of the largest integer of a reconstructed or exact entry.
fn function_bits(f: &modular::Function) -> f64 {
    f.numerator
        .iter()
        .chain(&f.denominator)
        .map(|c| {
            modular::proof::log2_up(c.numerator_ref())
                .max(modular::proof::log2_up(c.denominator_ref()))
        })
        .fold(0.0, f64::max)
}

/// Each step of a replay timed on its own (serial, no helpers):
/// `RUSTFLOW_REPLAY_BENCH` and `RUSTFLOW_REPLAY_BENCH_REQUESTS` as for
/// [`bench_dumped_replays`]; with `RUSTFLOW_REPLAY_BENCH_MODULAR=1` also the
/// proof bounds and an unproven reconstruction (its primes and the true
/// entry sizes), which are never used as a result.
#[test]
#[ignore = "benchmark: set RUSTFLOW_REPLAY_BENCH to a replay dump"]
fn bench_dumped_replay_phases() {
    let base = std::env::var("RUSTFLOW_REPLAY_BENCH").expect("RUSTFLOW_REPLAY_BENCH");
    let (graph, requests) = load(&base);
    let selected = std::env::var("RUSTFLOW_REPLAY_BENCH_REQUESTS")
        .ok()
        .map(|s| {
            s.split(',')
                .map(|k| k.trim().parse::<usize>().unwrap())
                .collect::<Vec<_>>()
        })
        .unwrap_or_else(|| vec![0]);
    let modular_too = std::env::var_os("RUSTFLOW_REPLAY_BENCH_MODULAR").is_some();
    let context = RunContext::default();
    let workers = parallel::Workers::default();
    let cache = super::ReplayCache::default();
    for k in selected {
        let request = &requests[k];
        let mut unique = BTreeSet::new();
        let targets = request
            .groups
            .iter()
            .flatten()
            .filter(|t| unique.insert(*t))
            .cloned()
            .collect::<Vec<_>>();
        let fiber = &request.fiber;
        let heap_before_shape = heap_in_use();
        let (t_shape, shape) = timed(|| compact::Shape::new(&graph, &targets, &context).unwrap());
        eprintln!(
            "request {k} heap: shape {:.1} MB",
            (heap_in_use() as f64 - heap_before_shape as f64) / 1e6
        );
        let (t_guards, _guards) = timed(|| fiber_guards(&graph, fiber, &context).unwrap());
        let (t_vars, variables) =
            timed(|| compact::Variables::new(&graph, &shape, fiber, &context).unwrap());
        let (t_spec, specialized) =
            timed(|| compact::specialize(&graph, &shape, &variables, workers, &context).unwrap());
        let terms = specialized
            .iter()
            .flatten()
            .map(|(n, d)| n.nterms() + d.nterms())
            .sum::<usize>();
        let (t_conv, coefficients) = timed(|| {
            compact::convert(
                compact::Specialized::Polynomials(specialized),
                workers,
                &context,
            )
            .unwrap()
        });
        let missing = shape.roots.iter().filter(|r| r.is_none()).count();
        let (t_plan, direction) = timed(|| {
            compact::direction(
                &graph,
                &shape,
                request.substitution,
                targets.len(),
                shape.terminals.len() + missing,
                &context,
            )
            .unwrap()
        });
        let field = CoefficientField::new(variables.variables.clone());
        let ranks = shape
            .roots
            .iter()
            .filter_map(|r| shape.root_rank(*r))
            .collect::<Vec<_>>();
        // The univariate arithmetic on the same coefficients, timed by step:
        // RUSTFLOW_REPLAY_BENCH_UNIVARIATE=1 (=only skips the generic rows).
        let univariate = std::env::var("RUSTFLOW_REPLAY_BENCH_UNIVARIATE").ok();
        if univariate.is_some() {
            let (t_values, (variable, _table, _values)) = timed(|| {
                let variable = super::univariate::active_variable(&coefficients).unwrap();
                let (table, values) = super::univariate::values(&coefficients, variable).unwrap();
                (variable, table, values)
            });
            drop((_table, _values));
            // The direct path: evaluation on the fiber, factoring each
            // distinct denominator once.
            // Parsed once for the snapshot (the first request pays), then
            // specialized per fiber.
            let heap0 = heap_in_use();
            let (t_eval, (symbol, fractions)) = timed(|| {
                super::cache::specialize(&cache, &graph, &shape, fiber, workers, &context)
                    .unwrap()
                    .expect("univariate specialization")
            });
            let heap1 = heap_in_use();
            let one = symbol
                .map(PolyVariable::Symbol)
                .into_iter()
                .collect::<Vec<_>>();
            assert_eq!(
                one,
                variable
                    .map(|v| variables.variables[v].clone())
                    .into_iter()
                    .collect::<Vec<_>>()
            );
            let arc = Arc::new(one.clone());
            let (t_factor, (table, values)) = timed(|| {
                super::univariate::values_of(fractions, &arc, workers, &context)
                    .unwrap()
                    .expect("factored denominators")
            });
            let heap2 = heap_in_use();
            let (rows_heap, (t_urows, rows)) = heap_peak(|| {
                timed(|| {
                    if direction.is_backward() {
                        super::univariate::backward_values(&shape, &table, values, &ranks, &context)
                            .unwrap()
                    } else {
                        super::univariate::forward_rows(
                            &shape, &table, &values, &ranks, workers, &context,
                        )
                        .unwrap()
                    }
                })
            });
            eprintln!(
                "request {k} heap: fractions (+cache) {:.1} MB, values {:.1} MB, rows peak over values {:.1} MB",
                (heap1 as f64 - heap0 as f64) / 1e6,
                (heap2 as f64 - heap0 as f64) / 1e6,
                rows_heap as f64 / 1e6
            );
            let (t_uatoms, atoms) =
                timed(|| super::univariate::atoms(rows, &table, &one, workers, &context).unwrap());
            let mut hasher = blake3::Hasher::new();
            for row in &atoms {
                for (t, a) in row {
                    hasher.update(&t.to_le_bytes());
                    hasher.update(a.to_string().as_bytes());
                }
            }
            eprintln!(
                "request {k} univariate: bases {} values from coefficients {t_values:.3}; direct: specialize {t_eval:.3} factor+reduce {t_factor:.3} rows {t_urows:.3} atoms {t_uatoms:.3}; {} entries, hash {}",
                table.len(),
                atoms.iter().map(Vec::len).sum::<usize>(),
                &hasher.finalize().to_hex()[..16]
            );
            // The production path: denominators factored first, each value
            // made when the backward rows first read it.
            if direction.is_backward() {
                let heap0 = heap_in_use();
                let (lazy_heap, (t_lazy, (table, rows))) = heap_peak(|| {
                    timed(|| {
                        let (_, dens) = super::cache::denominators(
                            &cache, &graph, &shape, fiber, workers, &context,
                        )
                        .unwrap()
                        .expect("univariate specialization");
                        let (table, denominators, ids) =
                            super::univariate::factored(dens, &arc, workers, &context)
                                .unwrap()
                                .expect("factored denominators");
                        let mut specializer = super::cache::Specializer::new(&cache, &graph, fiber);
                        let rows = super::univariate::backward(
                            &shape,
                            &table,
                            ids.len(),
                            |ws, c| {
                                let fraction = specializer.fraction(shape.used[c]);
                                super::univariate::made(&table, &denominators, ws, ids[c], fraction)
                            },
                            &ranks,
                            &context,
                        )
                        .unwrap();
                        (table, rows)
                    })
                });
                let atoms =
                    super::univariate::atoms(rows, &table, &one, workers, &context).unwrap();
                let mut hasher = blake3::Hasher::new();
                for row in &atoms {
                    for (t, a) in row {
                        hasher.update(&t.to_le_bytes());
                        hasher.update(a.to_string().as_bytes());
                    }
                }
                eprintln!(
                    "request {k} lazy: specialize+factor+rows {t_lazy:.3} s, heap peak +{:.1} MB (from {:.1} MB), hash {}",
                    lazy_heap as f64 / 1e6,
                    heap0 as f64 / 1e6,
                    &hasher.finalize().to_hex()[..16]
                );
            }
            if univariate.as_deref() == Some("only") {
                continue;
            }
        }
        let (t_rows, rows) = timed(|| {
            if direction.is_backward() {
                compact::backward(&shape, coefficients.clone(), &field, &ranks, &context).unwrap()
            } else {
                compact::forward_rows(
                    &shape,
                    &coefficients,
                    &variables.variables,
                    &ranks,
                    workers,
                    &context,
                )
                .unwrap()
            }
        });
        let entries = rows.iter().map(Vec::len).sum::<usize>();
        let (t_atoms, atoms) = timed(|| {
            rows.iter()
                .map(|row| {
                    row.iter()
                        .map(|(t, c)| (*t, coefficient_atom(c)))
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>()
        });
        if univariate.is_some() {
            let mut hasher = blake3::Hasher::new();
            for row in &atoms {
                for (t, a) in row {
                    hasher.update(&t.to_le_bytes());
                    hasher.update(a.to_string().as_bytes());
                }
            }
            eprintln!(
                "request {k} generic hash {}",
                &hasher.finalize().to_hex()[..16]
            );
        }
        let atom_bytes = atoms
            .iter()
            .flatten()
            .map(|(_, a)| a.as_view().get_data().len())
            .sum::<usize>();
        eprintln!(
            "request {k} epsilon={}: retained {} edges {} coefficients {} ({} terms) roots {} leaves {}; shape {t_shape:.3} guards {t_guards:.3} variables {t_vars:.3} specialize {t_spec:.3} convert {t_conv:.3} plan {t_plan:.3} ({}) rows {t_rows:.3} atoms {t_atoms:.3}; {entries} entries, {:.1} MB atoms",
            fiber.value,
            shape.retained(),
            shape.children.len(),
            shape.used.len(),
            terms,
            ranks.len(),
            shape.terminals.len(),
            if direction.is_backward() {
                "backward"
            } else {
                "forward"
            },
            atom_bytes as f64 / 1e6,
        );
        if !modular_too {
            continue;
        }
        // The modular attempt's program, as `modular_rows` lays it out.
        let specialized =
            compact::specialize(&graph, &shape, &variables, workers, &context).unwrap();
        let variable = {
            let mut active = BTreeSet::new();
            for (n, d) in specialized.iter().flatten() {
                for p in [n, d].into_iter().filter(|p| p.nvars() > 0) {
                    for e in p.exponents_iter() {
                        active.extend(
                            e.iter()
                                .enumerate()
                                .filter(|(_, e)| **e != 0)
                                .map(|(i, _)| i),
                        );
                    }
                }
            }
            assert!(active.len() <= 1, "multivariate fiber");
            active.first().copied()
        };
        let fractions = specialized
            .into_iter()
            .flatten()
            .map(|(n, d)| Fraction {
                numerator: modular::dense(&n, variable).unwrap(),
                denominator: modular::dense(&d, variable).unwrap(),
            })
            .collect::<Vec<_>>();
        let ids = shape.roots.iter().flatten().copied().collect::<Vec<_>>();
        let order = compact::post_order(&graph, &ids, false, &context).unwrap();
        let mut position = vec![compact::NONE; shape.retained()];
        let mut program = Program {
            offsets: vec![0],
            leaf: Vec::new(),
            children: Vec::new(),
            coefficient: Vec::new(),
            coefficients: fractions,
            roots: Vec::new(),
            leaves: shape.terminals.len(),
        };
        for &node in &order {
            let r = shape.rank[node as usize];
            if r == compact::NONE {
                continue;
            }
            position[r as usize] = program.leaf.len() as u32;
            let terminal = shape.terminal[r as usize];
            if terminal == compact::NONE {
                program.leaf.push(NO_LEAF);
                for e in shape.edges(r) {
                    program.children.push(position[shape.children[e] as usize]);
                    program.coefficient.push(shape.coefficient[e]);
                }
            } else {
                program.leaf.push(terminal);
            }
            program.offsets.push(program.children.len() as u32);
        }
        program.roots = shape
            .roots
            .iter()
            .filter_map(|r| shape.root_rank(*r).map(|r| position[r as usize]))
            .collect();
        let check = || Ok(());
        let mut proof = modular::proof::ProofTelemetry::default();
        let (t_bounds, bounds) =
            timed(|| modular::proof::row_bounds(&program, &mut proof, &check).unwrap());
        let summary = match &bounds {
            Ok(bounds) => format!(
                "degree {} bits {:.0} (denominator degree {} bits {:.0})",
                bounds.iter().map(|b| b.numerator_degree).max().unwrap_or(0),
                bounds.iter().map(|b| b.numerator_bits).fold(0.0, f64::max),
                bounds
                    .iter()
                    .map(|b| b.denominator_degree)
                    .max()
                    .unwrap_or(0),
                bounds
                    .iter()
                    .map(|b| b.denominator_bits)
                    .fold(0.0, f64::max),
            ),
            Err(decline) => format!("{decline:?}"),
        };
        let mut telemetry = modular::Telemetry::default();
        let (t_rec, rows) =
            timed(|| modular::reconstruct(&program, &mut telemetry, &check).unwrap());
        let detail = match &rows {
            Ok(rows) => {
                let bits = rows
                    .iter()
                    .flatten()
                    .map(|(_, f)| function_bits(f))
                    .fold(0.0, f64::max);
                let degree = rows
                    .iter()
                    .flatten()
                    .map(|(_, f)| f.numerator.len().max(f.denominator.len()) - 1)
                    .max()
                    .unwrap_or(0);
                format!("entries up to {bits:.0} bits, degree {degree}")
            }
            Err(decline) => format!("{decline:?}"),
        };
        eprintln!(
            "request {k} modular: bounds {t_bounds:.3} s ({summary}, peak {:.1} MB); unproven reconstruction {t_rec:.3} s: {} primes, {} points, {} passes, passes {:.3} s, interpolation {:.3} s, lifting {:.3} s; {detail}",
            proof.bounds_peak_bytes as f64 / 1e6,
            telemetry.primes,
            telemetry.points,
            telemetry.passes,
            telemetry.evaluation,
            telemetry.interpolation,
            telemetry.lifting,
        );
    }
}

/// Size of an exact coefficient: numerator and denominator degree (in the
/// fiber's single variable, all denominator factors together) and the bits
/// of its largest integer.
fn coefficient_size(c: &Coefficient) -> (usize, usize, u64) {
    let value = c.as_rational();
    let degree = |p: &Polynomial| {
        p.exponents_iter()
            .map(|e| e.iter().map(|x| *x as usize).sum::<usize>())
            .max()
            .unwrap_or(0)
    };
    let bits = |p: &Polynomial| {
        p.coefficients
            .iter()
            .map(|c| c.abs().significant_bits() as u64)
            .max()
            .unwrap_or(0)
    };
    let numerator = degree(&value.numerator);
    let denominator = value
        .denominators
        .iter()
        .map(|(base, power)| degree(base) * *power)
        .sum::<usize>();
    let b = bits(&value.numerator)
        .max(value.numer_coeff.abs().significant_bits() as u64)
        .max(value.denom_coeff.abs().significant_bits() as u64)
        .max(
            value
                .denominators
                .iter()
                .map(|(base, _)| bits(base))
                .max()
                .unwrap_or(0),
        );
    (numerator, denominator, b)
}

/// The backward exact replay of `compact::backward`, node by node, with the
/// size of every expanded row and the time spent on it.
#[test]
#[ignore = "benchmark: set RUSTFLOW_REPLAY_BENCH to a replay dump"]
fn bench_dumped_replay_rows() {
    let base = std::env::var("RUSTFLOW_REPLAY_BENCH").expect("RUSTFLOW_REPLAY_BENCH");
    let (graph, requests) = load(&base);
    let k = std::env::var("RUSTFLOW_REPLAY_BENCH_REQUESTS")
        .ok()
        .and_then(|s| s.parse::<usize>().ok())
        .unwrap_or(0);
    let context = RunContext::default();
    let workers = parallel::Workers::default();
    let request = &requests[k];
    let mut unique = BTreeSet::new();
    let targets = request
        .groups
        .iter()
        .flatten()
        .filter(|t| unique.insert(*t))
        .cloned()
        .collect::<Vec<_>>();
    let shape = compact::Shape::new(&graph, &targets, &context).unwrap();
    let variables = compact::Variables::new(&graph, &shape, &request.fiber, &context).unwrap();
    let coefficients =
        compact::coefficients(&graph, &shape, &variables, workers, &context).unwrap();
    let field = CoefficientField::new(variables.variables.clone());
    // Coefficient sizes.
    let mut constant = 0usize;
    let mut cbits = Vec::new();
    for c in &coefficients {
        let (n, d, b) = coefficient_size(c);
        if n == 0 && d == 0 {
            constant += 1;
        }
        cbits.push((n, d, b));
    }
    cbits.sort_by_key(|x| std::cmp::Reverse(x.2));
    eprintln!(
        "coefficients {}: constant {constant}; largest bits {:?}; max degrees num {} den {}",
        coefficients.len(),
        &cbits[..cbits.len().min(5)],
        cbits.iter().map(|x| x.0).max().unwrap_or(0),
        cbits.iter().map(|x| x.1).max().unwrap_or(0),
    );
    let ranks = shape.nodes.len();
    let roots = shape
        .roots
        .iter()
        .filter_map(|r| shape.root_rank(*r))
        .collect::<Vec<_>>();
    let mut uses = vec![0u32; ranks];
    for &root in &roots {
        uses[root as usize] += 1;
    }
    for &child in &shape.children {
        uses[child as usize] += 1;
    }
    let mut rows: Vec<Option<compact::Row>> = Vec::with_capacity(ranks);
    rows.resize_with(ranks, || None);
    let mut sums: Vec<CoefficientSum> = Vec::with_capacity(shape.terminals.len());
    sums.resize_with(shape.terminals.len(), CoefficientSum::default);
    let mut touched = Vec::<u32>::new();
    // Per node: seconds, products, row width, max degrees and bits.
    let mut stats: Vec<(f64, usize, usize, usize, usize, u64, u32)> = Vec::new();
    let mut live_entries = 0usize;
    let mut peak_live = 0usize;
    let (mut t_mul, mut t_add, mut t_finish) = (0.0f64, 0.0f64, 0.0f64);
    let mut products_total = 0usize;
    let mut constant_products = 0usize;
    let started_all = std::time::Instant::now();
    for r in 0..ranks as u32 {
        let started = std::time::Instant::now();
        let terminal = shape.terminal[r as usize];
        let mut products = 0usize;
        let row = if terminal != compact::NONE {
            vec![(terminal, field.one())]
        } else {
            for e in shape.edges(r) {
                let child = shape.children[e] as usize;
                let coefficient = &coefficients[shape.coefficient[e] as usize];
                let is_constant = coefficient.is_constant();
                for (t, value) in rows[child].as_ref().unwrap() {
                    let s = std::time::Instant::now();
                    let product = field.mul(coefficient, value);
                    t_mul += s.elapsed().as_secs_f64();
                    products += 1;
                    constant_products += usize::from(is_constant);
                    if !product.is_zero() {
                        let sum = &mut sums[*t as usize];
                        if sum.bins.is_empty() {
                            touched.push(*t);
                        }
                        let s = std::time::Instant::now();
                        sum.push(product, &field);
                        t_add += s.elapsed().as_secs_f64();
                    }
                }
                uses[child] -= 1;
                if uses[child] == 0 {
                    live_entries -= rows[child].as_ref().map_or(0, Vec::len);
                    rows[child] = None;
                }
            }
            touched.sort_unstable();
            let s = std::time::Instant::now();
            let out = touched
                .drain(..)
                .filter_map(|t| {
                    let value = std::mem::take(&mut sums[t as usize]).finish(&field);
                    (!value.is_zero()).then_some((t, value))
                })
                .collect::<Vec<_>>();
            t_finish += s.elapsed().as_secs_f64();
            out
        };
        products_total += products;
        let (mut nd, mut dd, mut bits) = (0, 0, 0);
        for (_, c) in &row {
            let (n, d, b) = coefficient_size(c);
            nd = nd.max(n);
            dd = dd.max(d);
            bits = bits.max(b);
        }
        live_entries += row.len();
        peak_live = peak_live.max(live_entries);
        stats.push((
            started.elapsed().as_secs_f64(),
            products,
            row.len(),
            nd,
            dd,
            bits,
            r,
        ));
        rows[r as usize] = Some(row);
    }
    let total = started_all.elapsed().as_secs_f64();
    eprintln!(
        "rows: {total:.3} s over {ranks} ranks; products {products_total} ({constant_products} by constants); mul {t_mul:.3} s, push {t_add:.3} s, finish {t_finish:.3} s; peak live entries {peak_live}"
    );
    // Distribution of row sizes, weighted by time.
    let mut by_time = stats.clone();
    by_time.sort_by(|a, b| b.0.total_cmp(&a.0));
    let top = by_time.iter().take(20).collect::<Vec<_>>();
    for (s, p, w, nd, dd, b, r) in top {
        eprintln!(
            "  rank {r}: {s:.4} s, {p} products, width {w}, degrees {nd}/{dd}, {b} bits, {} edges",
            shape.edges(*r).len()
        );
    }
    let buckets = [0u64, 64, 256, 1024, 4096, 16384, u64::MAX];
    for pair in buckets.windows(2) {
        let selected = stats.iter().filter(|x| x.5 >= pair[0] && x.5 < pair[1]);
        let (n, t, p) = selected.fold((0usize, 0f64, 0usize), |(n, t, p), x| {
            (n + 1, t + x.0, p + x.1)
        });
        eprintln!(
            "  bits [{}, {}): {n} ranks, {t:.3} s, {p} products",
            pair[0], pair[1]
        );
    }
    let dbuckets = [0usize, 1, 4, 16, 64, 256, usize::MAX];
    for pair in dbuckets.windows(2) {
        let selected = stats
            .iter()
            .filter(|x| x.3.max(x.4) >= pair[0] && x.3.max(x.4) < pair[1]);
        let (n, t, p) = selected.fold((0usize, 0f64, 0usize), |(n, t, p), x| {
            (n + 1, t + x.0, p + x.1)
        });
        eprintln!(
            "  degree [{}, {}): {n} ranks, {t:.3} s, {p} products",
            pair[0], pair[1]
        );
    }
}
