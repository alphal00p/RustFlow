# Algebraic kernel on the two-loop QCD Higgs+jet system (2026-11-30)

Raw records behind the [cost section](../../../docs/algebraic-kernel.md#cost) of the
algebraic kernel and the statements about its errors.

The *two-loop* system is that of the QCD amplitudes for Higgs plus jet with a massive
quark loop (arXiv:2206.10490): 447 masters in `pp4`, `s`, `t`, 35 square roots, 41,633
entries, twelve elliptic blocks in `A_0`; boundary records of the grid of that work for
the top and the bottom mass, six epsilon orders. It is too large for this repository;
the *one-loop* system (14 masters) and an *elliptic sector* of 42 masters are those of
[`fixtures/qcd-hj`](../../../fixtures/qcd-hj/README.md). Records are named
`mass-energy-angle` as there; the other destinations are phase-space points of an
application: `C1` to `C8` lie 0.1 GeV from a record in energy and `2e-4` in
`z = -t/(s - mH^2)` (`C4`, 450.1 GeV, and `C8`, 9009.1 GeV, at the collinear edge
`z = 0.0052`), `F1` to `F4` between the records (250.5, 1000, 1999.5 and 3504 GeV), and
outside the grid `E1000a/b` (1 TeV, `z = 0.001`), `E127` (127 GeV, `z = 0.3`),
`E40000` (40 TeV, `z = 0.3`); `M1000` (1 TeV) changes the mass ratio too.

Host: two AMD EPYC 9754 shared with other jobs at a load of 240 to 480 on 384 hardware
threads (the construction, `general-route.txt`: 150 to 460); `rustc 1.99.1`, release profile, no `target-cpu` flag (the kernel selects its
AVX2 and FMA code at run time). One single-threaded process per measurement, up to
three at a time; the construction uses the threads that are stated. These are
single-host observations of orders of magnitude and of the split between the routes,
not a controlled hardware benchmark.

- `two-loop.jsonl`: `examples/algebraic_kernel_benchmark.rs` on 42 segments at 16 + 4,
  20 + 6 and 30 + 10 digits (`--profiles 16:4,20:6,30:10:120`: at 30 + 10 digits with
  series order 120), boundaries claimed to 70 digits, the best of the repetitions.
  `reported` is the largest reported error over `max(1, |value|)`, `reported_scale` over
  the largest coefficient of the component; `distance` is the largest difference to the
  stored record of the destination, where there is one (its own rounding is
  `10^-30` to `10^-45`).
- `construction.jsonl`: `AlgebraicKernel::new` on 1, 4 and 16 threads.
- `one-loop.jsonl`, `elliptic-sector.jsonl`: the same example on the committed fixtures,
  the best of 45 repetitions, with the general route at 20 + 15 digits and order 70 from
  `prepare_segment` (`--general 20:15:70`).
- `general-route.txt`: the general route from `prepare_segment` on eleven two-loop
  segments and the agreement of the kernel with it.
- `honesty.txt`: every two-loop transport at 16 + 4, 20 + 6 and 30 + 10 digits against
  one at 316 bits from the same boundary (66 + 10 digits, order 200), and the change of
  the result by random errors of the boundary against their propagated bound.
- `propagation.txt`: how errors of the boundary grow, and the kernel's bound of that.
- `campaigns.txt`: the randomized tests with more cases.

All of them were run with the final kernel, except `general-route.txt` and
`construction.jsonl`: they belong to kernels before the last changes of the error bounds
and of the steps far from singular points, which do not change these results.

Summary:

- A transport takes 0.3 to 1.3 s at 16 + 4 digits where one to three charts suffice, and
  2.2 to 7.6 s with 5 to 15 charts around thresholds, in soft and collinear corners and
  outside the grid; 0.7 to 6.1 s and 10 to 39 s at 30 + 10. The general route needs 74 s
  to 63 min from a prepared segment, and fails at the step budget in the corner.
- The collinear edge `z = 0.0052`, where the general route takes 63 to 69 minutes at
  450 GeV and gives up after two hours at 9 TeV, is one chart for the kernel: 0.43 and
  0.59 s at 16 + 4, 1.5 and 2.3 s at 30 + 10. At 450 GeV both routes agree to 41 digits.
- The largest ratio of the true to the reported transport error is 0.039 (79 transports
  in double-double arithmetic) and 0.13 (47 with 188 bits) over all 2,682 coefficients.
  The reported errors exceed the true ones by one to five orders of magnitude in the
  median over the coefficients of a transport, and by eight once.
- Errors of the boundary grow by `10^2` to `10^11` for the component that grows most: small
  components inherit those of large ones. The kernel's bound is 1.9 to 5.4 times the
  largest change by random errors, on all 42 segments.
