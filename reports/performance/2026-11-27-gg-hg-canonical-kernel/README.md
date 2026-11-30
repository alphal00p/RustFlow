# Higgs+jet transport: checked call, fixed integration and canonical kernel

This campaign measures the three routes of
[`examples/gg_hg_transport_benchmark.rs`](../../../examples/gg_hg_transport_benchmark.rs)
on the sixteen supplied boundary records of `fixtures/gg-hg/full-systems.json`
and checks every kernel result against the checked interface.
[`docs/gg-hg-transport-benchmark.md`](../../../docs/gg-hg-transport-benchmark.md)
holds the tables and their reading; [`docs/canonical-kernel.md`](../../../docs/canonical-kernel.md)
describes the kernel.

## Headline numbers

One core, supplied 24-digit boundaries, epsilon orders 0 to 4.

| | Planar 48 | Nonplanar 61 |
| --- | ---: | ---: |
| Checked call, 16 digits, guard 8, order 16, recorded destination | 1.52 s | 4.45 s |
| Checked call, 20 digits, guard 20, order 32, recorded destination | 2.32 s | 6.04 s |
| One fixed integration, 16 digits, guard 8, order 16 | 0.64 s | 2.22 s |
| Kernel, 16 digits, guard 8, double-double | 0.0026 s | 0.0041 s |
| Kernel, 16 digits, guard 20, MPFR 163 bits | 0.029 s | 0.049 s |
| Checked call to the partner record, 16 digits, guard 20, order 64 | 18.5 s | 68.3 s |
| Kernel to the partner record, double-double | 0.023 s | 0.041 s |

Fourteen transports of one phase-space point: 0.049 s with the kernel, 104 s
with the checked call at 20 digits, guard 40 and order 64. These are
transports to the recorded destinations, 0.001 away; with nearest neighbours
of a bank as sources a point costs 0.11 to 0.16 s at 16 digits and guard 4
(later measurement, [Monte Carlo scenarios](../../../docs/gg-hg-transport-benchmark.md#monte-carlo-scenarios)).

All 480 kernel measurements succeeded. For the 468 with a checked reference
the largest difference is 0.23 of the kernel's transport-only error estimate.
On the sixteen partner paths the kernel agrees with independently generated
boundary records to `1.7e-27` on the scale `max(1, |value|)`.

## Conditions

- Host: two AMD EPYC 9754, shared, at a load of 200 to 300 on 384 hardware
  threads during every run. No core had an idle sibling thread. Repeating a
  kernel measurement on another core changed its time by up to a factor 1.7.
- Each process was pinned to one hardware thread with `taskset`; the thread
  runs were pinned to sixteen.
- `rustc 1.99.1`, release profile of this repository, no `target-cpu` flag.
- Timing, validation, partner and binary64 runs used a development tree that
  differs from the commit adding this report only by formatting, comments,
  tests, documents and the persistent workers of the benchmark's thread mode.
  Thread and memory runs used the committed sources.
- `baseline/` in the archive was measured with the library of commit
  `8a084e10` plus the stage timers and the benchmark example only. Its checked
  and fixed-integration times agree with those of the campaign within the
  noise, as expected: those code paths are unchanged.

These are single-host observations of orders of magnitude and of the split
between stages. They are not a controlled hardware benchmark and make no
statistical claim.

## Files

`evidence.tar.gz` (sha256 in `report.json`):

- `campaign/timing_*.jsonl`: the three routes for the second W crossing of
  each family, digits 16 and 20, guard 8 and 20, orders 16, 32 and 64, at the
  recorded destination and at distances 1 and 10.
- `campaign/partner_*.jsonl`: the same routes to the partner record.
- `campaign/valid_*_short.jsonl`, `campaign/valid_*_long.jsonl`: the kernel
  on all sixteen records at seven destinations with a checked reference for
  each destination.
- `campaign/binary64_*.jsonl`: destinations rounded to binary64.
- `campaign/threads_*.jsonl`, `campaign/memory_*.jsonl`: thread scaling and
  peak resident memory.
- `campaign/run_campaign.sh`, `campaign/tables_for_docs.py`: the driver of the
  first four groups and the script that produced the tables of the document.
- `baseline/*.jsonl`: checked call and fixed integration before the kernel.
- `profiles/*.txt`: `perf report --no-children --sort symbol` of the planar
  checked call and of the nonplanar kernel at the recorded destination and to
  the partner record, 499 Hz and 1999 Hz. Each profile includes the start-up
  of the benchmark process, about one second of parsing and system
  construction.

## Reproduction

```sh
cargo build --release --locked --example gg_hg_transport_benchmark
B=target/release/examples/gg_hg_transport_benchmark
taskset -c 70 $B --cases W-Planar_EW1-2 --modes checked,single,kernel \
  --digits 16,20 --guards 8,20 --orders 16,32,64 --distances fixture,1,10 --repeats 3 > timing_planar.jsonl
taskset -c 75 $B --cases planar --modes kernel --digits 16,20 --guards 4,8,20 --orders 80 \
  --distances fixture,0.01,0.1,1 --repeats 5 > valid_planar_short.jsonl
taskset -c 41 $B --cases planar --modes kernel --digits 16 --guards 8,20 --orders 80 \
  --distances 10,30,partner --repeats 3 --reference-digits 16 --reference-guard 20 --reference-order 48 > valid_planar_long.jsonl
python3 scripts/gg_hg_transport_table.py summary valid_planar_short.jsonl valid_planar_long.jsonl
cargo test --release --locked --test canonical_kernel
cargo test --release --locked --test gg_hg -- --include-ignored canonical_kernel
```

`run_campaign.sh` in the archive lists every command of the campaign. A valid
Symbolica licence is needed for the thread runs.
