# Collocation transport: measured times

Times of [`collocation`](collocation.md) and of the engines that existed before it, on
the same input, the same requested digits and the same core. One thread; wall time of
the transport with its planning, without the preparation of the equations; median of
five after one run that does not count, or as stated. The host (two AMD EPYC 9754) had a
load of 200 to 360 on 384 hardware threads: the same case varies by a factor of up to
1.7 between runs, so smaller differences mean nothing. Every pair of times in a row
comes from one process, except where a note says otherwise.

`AlgebraicKernel` has the guard digits of the tables, `DifferentialSystem` the 40 of
`scripts/benchmark_de.py`; with 10 it refuses both the 12- and the 27-integral system for
lack of precision. The error estimates differ in kind: `AlgebraicKernel` propagates bounds,
the collocation estimates.

## Systems in one variable, 20 digits

| System | Samples | Collocation | `AlgebraicKernel` (10 guard digits) | `DifferentialSystem` |
|---|---:|---:|---:|---:|
| synthetic, 6 functions, no false pole | 34 | 0.017 s | 0.023 s | 0.25 s (a) |
| synthetic, 6 functions, 12 false poles | 34 | 0.018 s | refused | failed after 57 s (b) |
| synthetic, 6 functions, 36 false poles | 41 | 0.041 s | refused | failed after 115 s (b) |
| synthetic, 4 functions, 52 false poles | 69 | 0.051 s | refused | failed after 129 s (b) |
| 12 integrals of [performance.md](performance.md) | 47 | 0.036 s | 0.14 s | 6.0 s (a) |
| 27 integrals of [performance.md](performance.md) | 43 | 0.072 s | 0.18 s | 5.8 s (a) |

(a) Another process, on another core or at another time. (b) The same, median of one.

The 27-integral system was measured six more times, median of 15 each: 0.040, 0.042,
0.042, 0.043, 0.043 and 0.069 s; the 12-integral one 0.029 to 0.031 s.

The synthetic solutions are products of powers, mixed by polynomials, and known in
closed form. Against them the errors of the collocation are below `4e-25`; for the 12 and 27
integrals the difference from the same engine with 40 digits is below `6e-25`, and
the older engines agree with that reference to `2e-33` or better. Some false poles lie
on the way itself. `AlgebraicKernel` refuses such a straight path by design; a path
through complex points, which it offers, was not tried.

## Systems in three variables with square roots

The two-loop system of [algebraic-kernel.md](algebraic-kernel.md) with 447 integrals and
its closed subsystem of 42 integrals in `fixtures/qcd-hj`, at fixed values of epsilon.
Both engines start from the same values, the sums of the recorded Laurent series.
`AlgebraicKernel` gets the system at `epsilon = 1/1000`, one epsilon order. Guard digits
of `AlgebraicKernel`: 4 for 16 digits; 10, with series order 120, for 30.

| Segment, one value of epsilon | Digits | Samples | Collocation | Charts | `AlgebraicKernel` |
|---|---:|---:|---:|---:|---:|
| 42 integrals, top, 999 to 1002 GeV | 16 | 23 | 0.026 s | 1 | 0.0042 s |
| 42 integrals, top, corner 129 to 132 GeV | 16 | 23 | 0.026 s | 3 | 0.026 s |
| 42 integrals, bottom, the same corner | 16 | 23 | 0.026 s | 3 | 0.026 s |
| 42 integrals, top, 999 to 1002 GeV | 30 | 35 | 0.045 s | 1 | 0.010 s |
| 42 integrals, top, corner | 30 | 35 | 0.046 s | 3 | 0.086 s |
| 42 integrals, bottom, corner | 30 | 35 | 0.043 s | 3 | 0.089 s |
| 447 integrals, top, 999 to 1002 GeV | 16 | 23 | 1.40 s | 1 | 0.49 s |
| 447 integrals, top, 999 to 1002 GeV | 30 | 35 | 2.06 s | 1 | 0.74 s |
| 447 integrals, top, corner 129 to 132 GeV | 16 | 28 | 2.91 s | 5 | 1.30 s |
| 447 integrals, bottom, corner (median of three) | 16 | 92 | 10.7 s | 15 | 3.26 s |

**For one value of epsilon the collocation is slower on the large system everywhere.** It
spends most of the time on the samples, 0.04 to 0.1 s each. Several values share a
part of that work:

| 447 integrals, 16 digits, eight values of epsilon (median of three) | Collocation, all | per value | `AlgebraicKernel`, one value, from above |
|---|---:|---:|---:|
| top, 999 to 1002 GeV | 2.49 s | 0.31 s | 0.49 s |
| top, corner | 5.19 s | 0.65 s | 1.30 s |
| bottom, corner | 29.6 s | 3.7 s | 3.26 s |

`AlgebraicKernel` can also carry six Laurent orders in one transport, which is not
compared here; [its table](algebraic-kernel.md#cost) has times for that.

At `epsilon = 1/1000` the engines agree on all 447 integrals to `3e-32` or better near the
stored point and to `3e-29` or better in the corners. Both differ from the recorded values at
the end by up to `1.3e-8` in the corners: the record and the matrix are series cut after
`epsilon^5`, and the difference falls like `epsilon^6`.

The equations enlarge relative errors of the start by a factor of up to `1.5e11` in the top
corner, 18 in the median. Start values for 16 digits at the end need 27 there.

In the bottom corner a zero of the discriminant of an elliptic block lies at
`x = 0.043 +- 0.098 i`, next to the way. This is why 92 samples are needed. Declared as a
wall, together with the surfaces of the corner, it makes the planner divide the way
into three cells, and the transport takes 279 samples and 26.6 s (one run).

## Commands

```sh
cargo build --release --example collocation_benchmark
python3 scripts/benchmark_collocation.py inputs
B=target/release/examples/collocation_benchmark
$B matrix inputs/*.json --repeat 5
$B matrix inputs/paper_27_integral_system.json --collocation-only --repeat 15
E=fixtures/qcd-hj/elliptic-sector.json
$B system $E top-999-6:top-1002-6 top-129-21:top-132-21 \
    bottom-129-21:bottom-132-21 --digits 16
$B system $E top-999-6:top-1002-6 top-129-21:top-132-21 \
    bottom-129-21:bottom-132-21 --digits 30 --guard 10 --order 120
```

The last two commands work in the same way with the file of the complete system, which
is not part of the repository; the eight values were
`--lanes 1/1000,1/900,1/800,1/700,1/600,1/500,1/400,1/300 --collocation-only --repeat 3`.
In `matrix` mode `--guard` sets the guard digits of both older engines.
