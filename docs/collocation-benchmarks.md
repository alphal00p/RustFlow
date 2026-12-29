# Collocation transport: measured times

Times of [`collocation`](collocation.md) and of the engines that existed before it, on
the same input, the same requested digits and the same core. All times here are from a
**loaded machine**: two AMD EPYC 9754, load 200 to 270 on 384 hardware threads. Each
program had **one core**. The same case varies by a factor of up to 2 between runs, so
smaller differences between rows mean nothing; the times in one row come from one
process, except where a note says otherwise. Wall time of the transport with its
planning, without the preparation of the equations; median of five after one run that
does not count, or as stated.

`AlgebraicKernel` has the guard digits of the tables, `DifferentialSystem` the 40 of
`scripts/benchmark_de.py`; with 10 it refuses both the 12- and the 27-integral system for
lack of precision. The error estimates differ in kind: `AlgebraicKernel` propagates bounds,
the collocation estimates.

**The tables below are from before the test of the zeros of denominators, the weighted
error solutions and the factorisation in panels.** Measured again with an intermediate
version that had these, with eight error solutions, one value of epsilon, 20 digits for
the first six rows and 16 for the others:

| System | Samples before | now | Time before | now |
|---|---:|---:|---:|---:|
| synthetic, no false pole | 34 | 35 | 0.009 s | 0.011 s |
| synthetic, 12 false poles | 34 | 36 | 0.011 s | 0.016 s |
| synthetic, 36 false poles | 41 | 44 | 0.025 s | 3.1 s |
| synthetic, 52 false poles | 69 | 87 | 0.032 s | 5.5 s |
| 12 integrals | 47 | 43 | 0.030 s | 0.21 s |
| 27 integrals | 43 | 45 | 0.043 s | 0.45 s |
| 447 integrals, top, 999 to 1002 GeV | 23 | 23 | 1.42 s | 1.23 s |
| 447 integrals, top, corner | 28 | 57 | 3.19 s | 6.1 s |
| 447 integrals, bottom, corner | 92 | 95 | 19.7 s | 10.9 s |

So for the systems of 12 and 27 integrals that version was no longer faster than
`AlgebraicKernel`. With 36 and 52 false poles its time went into the zeros of one
irreducible denominator of that degree. In the top corner its first pass just missed the
target and was repeated.

**The present version has been measured on the small systems only.** It has twelve error solutions, or
one for every function up to 64, evaluates every place of the test of zeros once, solves shared factors
of denominators once and has a faster method for close zeros. One value of epsilon, 20 digits, one core, load
above 300; the existing engines on the last two systems in the same process:

| System | Samples | Collocation, present version | `AlgebraicKernel` (10 guard digits) | `DifferentialSystem` (40) |
|---|---:|---:|---:|---:|
| synthetic, no false pole | 36 | 0.027 s | | |
| synthetic, 12 false poles | 39 | 0.031 s | | |
| synthetic, 36 false poles | 55 | 0.13 s | | |
| synthetic, 52 false poles | 96 | 0.18 s | | |
| 12 integrals | 51 | 0.23 s | 0.22 s | 6.0 s |
| 27 integrals | 45 | 0.21 s | 0.12 s | 4.3 s |

In another run the collocation took 0.019, 0.025, 0.080, 0.12, 0.13 and 0.19 s. So `AlgebraicKernel` is as fast
or up to twice as fast here where no false pole lies on the way. With false poles it refuses, see below. The 447
integrals have not been measured with the present version.

The difference is the price of the test of zeros, which finds singular points between the
samples, and of the error solutions, which keep errors from cancelling in the estimate.

**These times are from before the default of `check_points` went from 2 to 16.** Every cell takes
14 samples more since then. Three transports of one cell with a matrix from unreduced equations
took 52, 62 and 101 samples instead of 38, 48 and 85, and 27, 18 and 10 % more CPU time.

## Systems in one variable

Loaded machine, one core, 20 digits, one value of epsilon:

| System | Samples | Collocation | `AlgebraicKernel` (10 guard digits) | `DifferentialSystem` |
|---|---:|---:|---:|---:|
| synthetic, 6 functions, no false pole (a) | 34 | 0.017 s | 0.023 s | 0.20 s |
| synthetic, 6 functions, 12 false poles | 34 | 0.011 s | refused | failed after 57 s (b) |
| synthetic, 6 functions, 36 false poles | 41 | 0.025 s | refused | failed after 115 s (b) |
| synthetic, 4 functions, 52 false poles | 69 | 0.032 s | refused | failed after 129 s (b) |
| 12 integrals of [performance.md](performance.md) | 47 | 0.030 s | 0.12 s | 3.8 s |
| 27 integrals of [performance.md](performance.md) | 43 | 0.043 s | 0.11 s | 4.4 s |

(a) Alone the collocation took 0.009 s in another run. With 10 guard digits
`DifferentialSystem` takes 0.082 s here. (b) Another process, one run.

In other runs `DifferentialSystem` took 4.2 and 6.0 s for the 12 integrals and 5.8 and 6.7 s
for the 27, where the collocation took 0.036 s (both) and 0.068 and 0.072 s in the same process.

For the 27 integrals the gain over the fastest engine that existed, `AlgebraicKernel`, was
a factor of 2.5 in the version of this table. In twelve runs (one core each, medians of 5 or 15) the collocation
took 0.040 to 0.080 s; it stayed below 0.06 s in nine of them.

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

Loaded machine, one core, one value of epsilon:

| Segment | Digits | Samples | Collocation | Charts | `AlgebraicKernel` |
|---|---:|---:|---:|---:|---:|
| 42 integrals, top, 999 to 1002 GeV | 16 | 23 | 0.030 s | 1 | 0.0044 s |
| 42 integrals, top, corner 129 to 132 GeV | 16 | 23 | 0.033 s | 3 | 0.027 s |
| 42 integrals, bottom, the same corner | 16 | 23 | 0.027 s | 3 | 0.027 s |
| 42 integrals, top, 999 to 1002 GeV | 30 | 35 | 0.048 s | 1 | 0.010 s |
| 42 integrals, top, corner | 30 | 35 | 0.048 s | 3 | 0.090 s |
| 42 integrals, bottom, corner | 30 | 35 | 0.047 s | 3 | 0.108 s |
| 447 integrals, top, 999 to 1002 GeV | 16 | 23 | 1.42 s | 1 | 0.52 s |
| 447 integrals, top, 999 to 1002 GeV | 30 | 35 | 2.38 s | 1 | 0.73 s |
| 447 integrals, top, corner 129 to 132 GeV | 16 | 28 | 3.19 s | 5 | 1.26 s |
| 447 integrals, bottom, corner (median of three) | 16 | 92 | 19.7 s | 15 | 6.14 s |

**For one value of epsilon the collocation is slower on the large system everywhere**, by
a factor of 2.5 to 3.3. It spends most of the time on the samples, 0.06 to 0.2 s each. The
last row was 10.7 and 3.26 s in another run. Several values share a part of that work.
Loaded machine, one core, 16 digits, eight values of epsilon, median of three:

| 447 integrals | Collocation, all eight | per value | `AlgebraicKernel`, one value, from above |
|---|---:|---:|---:|
| top, 999 to 1002 GeV | 2.90 s | 0.36 s | 0.52 s |
| top, corner | 5.04 s | 0.63 s | 1.26 s |
| bottom, corner | 41.0 s | 5.1 s | 6.1 s |

In another run the times per value were 0.31, 0.65 and 3.7 s against 0.49, 1.30 and
3.26 s: in the bottom corner neither engine is clearly faster.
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
into three cells, and the transport takes 138 samples and 16.2 s (one run on another core
than the 19.7 s above, so the times do not compare).

With 24 digits the same way takes 246 samples in two cells and 24.4 s (one run). With 16
digits at `epsilon = 1/100000` it takes 137 samples and 20 s (one run).

The memory for the matrix of a coupled block is about (points times functions of the
block)^2 times 8 bytes for each thread, and twice that for complex numbers.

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
