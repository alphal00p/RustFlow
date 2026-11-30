# Canonical kernel after the third review round (2026-11-28)

Raw records behind the section
[Review fixes of the third round](../../../docs/gg-hg-transport-benchmark.md#review-fixes-of-the-third-round)
of the Higgs+jet transport benchmark. *Before* is the kernel of the
[Monte Carlo report](../2026-11-28-gg-hg-kernel-monte-carlo/README.md) (its
*final* kernel, commit `12fb44ac` of the review); *after* is the kernel with the
review fixes: the weighted Dyson bound from suprema of the connection on
quarters of every chart, tails from the largest of the last six terms, exact
decisions whether a singular polynomial vanishes on the segment, distances to
zeros recomputed in multiprecision below binary64 resolution, the validated
inputs and the letter rounding over the whole series.

Host: two AMD EPYC 9754 shared with other jobs at a load of 210 to 450 on 384
hardware threads; one single-threaded process per measurement, up to eight at a
time. Timings are indicative; before and after alternated in one session.

`evidence.tar.xz` contains:

- `old-grid/before_{1,2,3}/`, `old-grid/after_{1,2,3}/`: the 1,236 transports
  between neighbouring boundary records of the original solver's grids at 16/4
  and 16/8, as in the Monte Carlo report, three alternating repetitions per
  kernel (stage timings and unused fields removed); `analysis_*.txt` are their
  per-group summaries, `pooled_*.txt` the summaries of the fastest of the
  three repetitions per transport (`scripts/pool.py`), `campaign_comparison.txt`
  the comparison of the estimates (`scripts/compare.py campaign`) and
  `stages_comparison.txt` the median stage times of all three repetitions
  computed from the full records before the timings were removed.
- `honesty/`: 224 kernel transports at 16/4 and 16/8 from the sixteen records
  of `fixtures/gg-hg/full-systems.json` to near-collinear and soft destinations
  at relative distances `10^-2` to `10^-8` (crossings 1 and 2) and to random
  binary64 destinations (all crossings), each against a 16/20 transport (MPFR)
  from the same source, before (`honesty_before.jsonl`) and after; per record
  the composition of the estimate (`norm` is the integrated weighted norm,
  `amp` the Dyson growth, `worst` and `worst_transport` the largest complete
  and transport-only error relative to `max(1, |value|)`) and the ratio of the
  difference to the 16/20 transport over the sum of both transport-only
  estimates. `comparison.txt` summarises before against after.
- `bank/`: `--bank 200 --bank-check` on the 876-entry bank per family at 16/4
  and 16/8, before and after, run concurrently.
- `close-approach/deep_after.log`: the two-hop approaches to `10^-8` ...
  `10^-14` from a kernel boundary at `10^-4`, with 16/20 references.
- `chains/`: four-hop chains at 16/4 against a direct 16/20 transport, before
  and after.
- `hopeless/`: the nonplanar soft destination at `10^-8`, 176 units from its
  record, timed as a whole process, before and after, twice.
- `scripts/`: the measurement program of `honesty`, `close-approach` and
  `chains` (`rf4.rs`, outside the repository, built on the public API), the
  driver (`measure_final.sh`) and the analysis scripts (`compare.py`,
  `stages.py`, `pool.py`).

Summary: no transport of these scenarios changed its outcome or its verified
digits, and none its largest reported error by more than `1e-4` relative (at
most `6.2e-5`, through the letter rounding over the whole series); those errors
come from the componentwise bound, while the corrected weighted growth factor is 11 percent larger in the
median (24 at most) on the grid records and 7.8 percent (20 at most) on the
near-singular and random destinations. Transport-only estimates grew by up to
13 percent, the honesty ratios (at most 0.070 at 16/4 and 0.025 at 16/8) are
unchanged. A fourteen-transport point from nearest neighbours cost 0.168 /
0.187 s before and 0.179 / 0.201 s after at 16/4 (median / mean), 0.199 /
0.224 s and 0.203 / 0.227 s at 16/8; the preparation of a transport grew by
0.05 to 0.26 ms (up to 0.49 ms on cross-boson paths). Paired per transport
(fastest of three each), the median ratio after / before is 1.05 to 1.08 for
nearest-neighbour and hard destinations at 16/4 and 1.02 to 1.04 at 16/8.
