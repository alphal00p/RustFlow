# Canonical kernel in Monte Carlo scenarios (2026-11-28)

Raw records behind the
[Monte Carlo scenarios](../../../docs/gg-hg-transport-benchmark.md#monte-carlo-scenarios)
of the Higgs+jet transport benchmark. Every `.jsonl` file is the JSON-lines
output of `examples/gg_hg_transport_benchmark.rs` (stage timings removed to keep
the archive small). *Round 1* is the kernel of the
[2026-11-27 report](../2026-11-27-gg-hg-canonical-kernel/README.md); *round 2*
adds exact root-free letters, scaled charts and relaxed double-double budgets;
*final* adds the exact norms of cancelling root letters, the typed evidence
kind and the early return when the inherited error alone misses the request.

Host: two AMD EPYC 9754 shared with other jobs at a load of 65 to 220 on 384
hardware threads; one single-threaded process per measurement, up to sixteen at
a time. Timings are indicative.

`evidence.tar.xz` contains:

- `old-grid-before/` (round 1), `old-grid-after/` (final): 1,236 transports
  between neighbouring boundary records of the original solver's grids, at 16/4
  and 16/8 (digits / guard), order cap 80, one repetition each, both measured in
  one session, one after the other, run as
  `--fixture <grid fixture> --cases <shard> --modes kernel --digits 16
  --guards 4|8 --orders 80 --distances fixture --repeats 1 --no-reference`.
  File names are `<family>-<bulk|edge>_<digits>-<guard>_<shard>.jsonl`; case
  labels carry the scenario (`near`, `far`, `cross`, `hard`, `coll_*`, `soft`)
  and the sign chamber. The grid fixtures themselves are built from the
  original plugin's boundary grids, which are not part of this repository.
- `controlled-timing/round1-round2/` (16/4) and `controlled-timing/round2-final/`
  (16/4 and 16/8): 72 of those transports per family, the two kernels side by
  side on pinned cores, five repetitions; `old_*` is the earlier kernel.
- `bank/`: `--bank 200 --bank-check` on a bank of the 876 boundaries of the
  bulk grid fixture per family at 16/4 and 16/8 (final), and `--cases all
  --bank 20 --bank-check` on `fixtures/gg-hg/full-systems.json` at 16/4
  (round 2).
- `near-singular/`: `--cases W-Planar_EW1-2,W-NP_EW1-2 --distances
  collinear1:K,collinear2:K,soft:K` on `full-systems.json`, 16/4 and 16/8,
  three repetitions, round 2 (`near_r2_*`) and final (`near_new_*`), and the
  nonplanar soft destination at `10^-8` timed as a whole process
  (`soft8_timing.txt`; `soft8_before_*` round 2, `soft8_after_*` with the early
  return but without the exact norms of root letters, `soft8_final_*` final).
- `close-approach/`: logs of the two-hop approaches to `10^-8` ... `10^-14`
  from a kernel boundary at `10^-4` (a measurement program outside the
  repository built on the public API: first hop and second hop at 16/4, the
  second hop also at 16/20 as reference), without (`deep_base_*`) and with
  (`deep_conj2_*`) the exact norms of root letters, and their table
  (`deep_table.txt`).
- `selection/`: `--modes kernel,single-pass` on a 40-source bank of one chamber,
  16/4, three repetitions (round 2).
- `analysis_before.txt`, `analysis_after.txt`: the per-group summaries of the
  old-grid records (counts, failures, median / mean / maximum seconds, transports
  that left double-double arithmetic or relaxed their budget, largest difference
  to the destination record, smallest verified digits, and the cost of a
  fourteen-transport point drawn from the distributions).

Summary: at 16/8, 251 of 1,236 transports left double-double arithmetic in
round 1 (0.3 to 18 s each in MPFR) and none does in the final kernel, which
also needs no relaxed budget (round 2 needed 123); the mean cost of a
nearest-neighbour phase-space point fell from 0.74 s to 0.20 s (median 0.17 s)
and that of a near-collinear or soft point from 47 s to 2.0 s. At 16/4 nothing
left double-double in any round, and the final kernel costs 2 to 6 percent more
per transport than round 1 (exact root-free letters). From a kernel boundary at
`10^-4` of a collinear surface, the nonplanar destinations `u` at `10^-12` and
`t`, `u` at `10^-14` took 21 to 26 s in MPFR without the exact norms, and `t` at
`10^-12` and `u` at `10^-10` needed a relaxed budget; with the final kernel
every one of them takes 0.6 to 1.1 s in double-double arithmetic with the full
budget. No result differed from its destination
record by more than its advertised accuracy plus ten times the record's error.
