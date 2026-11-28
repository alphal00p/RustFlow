# Canonical kernel in Monte Carlo scenarios (2026-11-28)

Raw records behind the
[Monte Carlo scenarios](../../../docs/gg-hg-transport-benchmark.md#monte-carlo-scenarios)
of the Higgs+jet transport benchmark. Every file is the JSON-lines output of
`examples/gg_hg_transport_benchmark.rs` (stage timings removed to keep the
archive small). *Before* is the kernel of the
[2026-11-27 report](../2026-11-27-gg-hg-canonical-kernel/README.md); *after*
is the kernel with exact root-free letters, scaled charts and relaxed
double-double budgets.

Host: two AMD EPYC 9754 shared with other jobs at a load of 90 to 220 on 384
hardware threads; one single-threaded process per measurement, up to sixteen at
a time. Timings are indicative.

`evidence.tar.xz` contains:

- `old-grid-before/`, `old-grid-after/`: 1,236 transports between neighbouring
  boundary records of the original solver's grids, at 16/4 and 16/8 (digits /
  guard), order cap 80, one repetition each, run as
  `--fixture <grid fixture> --cases <shard> --modes kernel --digits 16
  --guards 4|8 --orders 80 --distances fixture --repeats 1 --no-reference`.
  File names are `<family>-<bulk|edge>_<digits>-<guard>_<shard>.jsonl`; case
  labels carry the scenario (`near`, `far`, `cross`, `hard`, `coll_*`, `soft`)
  and the sign chamber. The grid fixtures themselves are built from the
  original plugin's boundary grids, which are not part of this repository.
- `controlled-timing/`: 72 of those transports per family, old and new kernel
  side by side on pinned cores, 16/4, five repetitions.
- `bank/`: `--bank 200 --bank-check` on a bank of the 876 boundaries of the
  bulk grid fixture per family at 16/4 and 16/8, and `--cases all --bank 20
  --bank-check` on `fixtures/gg-hg/full-systems.json` at 16/4.
- `near-singular/`: `--cases W-Planar_EW1-2,W-NP_EW1-2 --distances
  collinear1:K,collinear2:K,soft:K` on `full-systems.json`, 16/4 and 16/8,
  three repetitions.
- `selection/`: `--modes kernel,single-pass` on a 40-source bank of one chamber,
  16/4, three repetitions.
- `analysis_before.txt`, `analysis_after2.txt`: the per-group summaries of the
  old-grid records (counts, failures, median / mean / maximum seconds, transports
  that left double-double arithmetic or relaxed their budget, largest difference
  to the destination record, smallest verified digits, and the cost of a
  fourteen-transport point drawn from the distributions).

Summary: at 16/8, 251 of 1,236 transports left double-double arithmetic
before (0.6 to 20 s each in MPFR) and none after; the mean cost of a
nearest-neighbour phase-space point fell from 0.82 s to 0.19 s (median 0.17 s)
and that of a near-collinear or soft point from 51 s to 2.2 s. At 16/4 nothing
left double-double before or after; exact root-free letters cost 2 to 6
percent per transport. No result differed from its destination record by more
than its advertised accuracy plus ten times the record's error.
