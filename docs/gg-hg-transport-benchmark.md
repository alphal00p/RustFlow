# Higgs+jet canonical transport benchmark

[`examples/gg_hg_transport_benchmark.rs`](../examples/gg_hg_transport_benchmark.rs)
times three routes for the two canonical systems of the mixed QCD-electroweak
`g g -> H g` amplitude, the 48-master planar and the 61-master nonplanar
family, with epsilon orders 0 to 4:

- **checked**: the public `RustFlow::evaluate_to` on a bank that holds only the
  source boundary;
- **single**: one fixed integration through the low-level interface, i.e.
  `pullback`, `prepare`, `compile` and `CompiledAlgebraicSystem::transport`,
  which carries no accuracy evidence;
- **kernel**: `RustFlow::transport_from`, one pass of the
  [canonical kernel](canonical-kernel.md) with its own error estimate;
- **single-pass**: `RustFlow::evaluate_single_pass`, the same pass after
  selecting the source in a bank of every source boundary of the family.

The sources are the sixteen supplied boundary records of
`fixtures/gg-hg/full-systems.json` (W and Z, four crossings, both families).
Their values carry 100 decimal digits and 24 digits of evidence. `--fixture`
accepts any set of records in the same format; the
[Monte Carlo scenarios](#monte-carlo-scenarios) below use 1,236 pairs of
neighbouring records of the original solver's boundary grids.

## Running it

```sh
cargo run --release --locked --example gg_hg_transport_benchmark -- --help
cargo run --release --locked --example gg_hg_transport_benchmark -- \
  --cases W-Planar_EW1-2,W-NP_EW1-2 --modes checked,single,kernel \
  --digits 16,20 --guards 8,20 --orders 16,32,64 \
  --distances fixture,1,10 --repeats 3 > timing.jsonl
python3 scripts/gg_hg_transport_table.py timing timing.jsonl
python3 scripts/gg_hg_transport_table.py accuracy timing.jsonl
# Monte Carlo scenarios: near-singular destinations and a bank
cargo run --release --locked --example gg_hg_transport_benchmark -- \
  --cases W-Planar_EW1-2,W-NP_EW1-2 --modes kernel --digits 16 --guards 4,8 \
  --orders 80 --distances collinear1:4,collinear2:4,soft:4 --repeats 3 --no-reference > near.jsonl
cargo run --release --locked --example gg_hg_transport_benchmark -- \
  --cases all --bank 200 --bank-check --digits 16 --guards 4 --orders 80 > bank.jsonl
python3 scripts/gg_hg_transport_table.py bank bank.jsonl
```

A destination is one of

- `fixture`: the destination recorded with the boundary, 0.001 away in `s`
  (and in `t` for the first crossing), for which the fixture holds the
  original solver's end point computed from the same boundary values;
- a decimal `D`: the start plus `1000 D` recorded steps, an exact rational
  point. For the records that move only `s` this is the distance `D`; the
  first crossing also moves `t` and is `1.41 D` away;
- `partner`: the boundary point of the other vector boson for the same
  family and crossing. All three variables change (`s` by 16, `t` by 11,
  `b` by 0.54), and the fixture holds an independently generated boundary
  there.

- `collinear1:K`, `collinear2:K`, `soft:K`: the record's start moved to
  relative distance `10^-K` of a collinear or soft surface. Of the start
  `(x1, x2, b)` with `x3 = b - x1 - x2`, exactly one coordinate `x_p` of a
  crossing of a physical point is positive (and above `b`). `collinear1`
  multiplies the first negative coordinate by `10^-K` and `collinear2` the
  second, the remaining negative one absorbing the change; `soft` moves `x_p`
  to `b + (x_p - b) 10^-K` and scales both negative coordinates by `10^-K`.

`--binary64` first rounds the destination coordinates to binary64, as
kinematics from a Monte Carlo generator would be.

`--bank N` replaces the per-record destinations by a bank scenario. The bank
holds every source boundary of the fixture and every recorded destination
value with its recorded error rounded up to a power of ten. For each family
of the selected cases, `N` destinations are drawn near random bank entries
(`s` and `t` multiplied by independent factors in `1 +- R`, `R` set by
`--bank-radius`, default 0.02, then rounded to binary64; `b` stays exact) and
redrawn until they lie in the entry's chamber. Each is transported by the
kernel from its nearest bank entry of the same mass and chamber (relative
distance in `s` and `t`), as an integrator with its own index would. With
`--bank-check` it is also transported from the second-nearest entry, an
independent boundary, and the difference is divided by the sum of both
complete error estimates. `--seed` fixes the destinations. `--threads N` runs each
measurement on `N` threads at once: the workers are started once and each
performs all repetitions on one shared flow.

Every measurement is one JSON line with the median, minimum and maximum wall
time of one transport, the wall time of the whole batch and the resulting
transports per second, the exclusive stage times of
[`stage_timing`](../src/stage_timing.rs) for the last repetition, the
precision/order profiles of the refinement loop, steps, working bits and final
order, the verified digits and largest reported error, the largest difference
to the reference on the scale `max(1, |value|)`, that difference divided by the
route's own error estimates, the difference to the recorded independent values
where they exist, and the peak resident memory of the process so far. The
reference is a checked evaluation at `--reference-digits`,
`--reference-guard` and `--reference-order`, computed once per destination.

The kernel reads `--orders` as the largest order of a chart and chooses the
order from the step. With a small cap it takes shorter steps instead.

## Recorded results

The numbers below are from
[the recorded campaign](../reports/performance/2026-11-27-gg-hg-canonical-kernel/README.md):
one core per process on a shared AMD EPYC 9754 host that ran at a load of
200 to 300 on 384 hardware threads throughout, so that the sibling hardware
thread of a core was usually busy. Repeating a measurement on another core
changed kernel times by up to a factor 1.7. They characterize orders of
magnitude and the split between stages; they are not a controlled hardware
benchmark.

### Seconds per transport, one core

Median of three repetitions (one for the partner record). Settings are requested digits / guard digits / series order; for the kernel the order is a cap that was not reached.

| System | Destination | Distance | checked 16/8/16 | checked 20/20/32 | checked 16/20/64 | single 16/8/16 | single 16/20/64 | kernel 16/8/64 | kernel 16/20/64 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| planar | recorded destination | 0.001 | 1.52 | 2.32 | 4.06 | 0.642 | 1.35 | 0.0026 | 0.0291 |
| planar | 1 | 1 | 1.53 | 2.22 | 3.83 | 0.664 | 1.38 | 0.0038 | 0.0926 |
| planar | 10 | 10 | 2.55 | 2.16 | 3.94 | 1.72 | 1.51 | 0.0102 | 0.327 |
| planar | partner record | 19.4 | 19.1 (order 32) | - | 18.5 | 13.9 (order 32) | 7.57 | 0.0231 | 1.45 |
| nonplanar | recorded destination | 0.001 | 4.45 | 6.04 | 9.82 | 2.22 | 3.90 | 0.0041 | 0.0492 |
| nonplanar | 1 | 1 | 4.60 | 5.64 | 9.92 | 2.69 | 3.86 | 0.0079 | 0.186 |
| nonplanar | 10 | 10 | 17.2 | fails | 44.5 | 10.7 | 13.1 | 0.0143 | 0.614 |
| nonplanar | partner record | 19.4 | 165 (order 32) | - | 68.3 | 142 (order 32) | 27.0 | 0.0410 | 2.58 |

The kernel at 16/8 runs in 106-bit double-double arithmetic, at 16/20 in 163-bit MPFR arithmetic. `fails` is the checked call's `Error::Accuracy`: twenty digits cannot be supported from a 24-digit boundary over that path by its weighted growth bound.

### Seconds per phase-space point, one core

One phase-space point of the amplitude needs fourteen transports: four planar and three nonplanar crossings for W and for Z. The first nonplanar crossing does not enter the form factors. Each of the fourteen supplied records was transported to its recorded destination, 0.001 away: these are the shortest transports of this document, not the cost of a Monte Carlo point. With nearest neighbours of a bank as sources the kernel needs 0.11 to 0.16 s per point at 16/4 ([Monte Carlo scenarios](#monte-carlo-scenarios)).

| Route | Planar, 8 transports | Nonplanar, 6 transports | 14 transports |
| --- | ---: | ---: | ---: |
| kernel 16/8, measured | 0.0202 | 0.0286 | 0.0489 |
| checked 20/40/64, measured | 37.6 | 66.2 | 103.8 |
| checked 16/8/16, eight and six times the second crossing | 12.1 | 26.7 | 38.8 |
| single 16/8/16, eight and six times the second crossing | 5.1 | 13.3 | 18.5 |

### Where the checked call and one fixed integration spend their time

Exclusive seconds per stage for the recorded destination. `selection` is source selection plus path admission; `other` is unattributed time plus uncertainty admission. The last column lists the profiles of the refinement loop as bits, order, seconds.

| System | Route | Total | selection | pullback | exact preparation | compilation | kernel series | recurrence | residual chart | acceptance checks | profile comparison | cache admission | other | Profiles |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| planar | checked 16/8/16 | 1.52 | 0.007 | 0.231 | 0.277 | 0.169 | 0.110 | 0.292 | 0.063 | 0.137 | 0.130 | 0.085 | 0.016 | 96, 16, 0.16; 163, 48, 0.57 |
| planar | checked 20/20/32 | 2.32 | 0.008 | 0.227 | 0.253 | 0.154 | 0.184 | 0.624 | 0.095 | 0.213 | 0.222 | 0.117 | 0.017 | 149, 32, 0.32; 216, 64, 0.91 |
| planar | checked 16/20/64 | 4.06 | 0.008 | 0.229 | 0.264 | 0.163 | 0.395 | 1.790 | 0.172 | 0.389 | 0.482 | 0.296 | 0.031 | 136, 64, 0.94; 203, 96, 1.94 |
| planar | single 16/8/16 | 0.64 | 0.000 | 0.226 | 0.258 | 0.054 | 0.021 | 0.029 | 0.017 | 0.032 | 0.000 | 0.000 | 0.005 | - |
| planar | single 16/20/64 | 1.35 | 0.000 | 0.225 | 0.257 | 0.052 | 0.137 | 0.477 | 0.058 | 0.133 | 0.000 | 0.000 | 0.011 | - |
| nonplanar | checked 16/8/16 | 4.45 | 0.059 | 0.773 | 1.053 | 0.545 | 0.239 | 0.679 | 0.357 | 0.234 | 0.225 | 0.148 | 0.048 | 96, 16, 0.44; 163, 48, 1.46 |
| nonplanar | checked 20/20/32 | 6.04 | 0.063 | 0.784 | 1.119 | 0.524 | 0.418 | 1.513 | 0.624 | 0.369 | 0.377 | 0.208 | 0.044 | 149, 32, 0.84; 216, 64, 2.46 |
| nonplanar | checked 16/20/64 | 9.82 | 0.064 | 0.853 | 1.067 | 0.517 | 0.900 | 3.611 | 1.150 | 0.603 | 0.666 | 0.331 | 0.056 | 136, 64, 2.07; 203, 96, 4.58 |
| nonplanar | single 16/8/16 | 2.22 | 0.000 | 0.753 | 1.027 | 0.169 | 0.046 | 0.057 | 0.084 | 0.054 | 0.000 | 0.000 | 0.013 | - |
| nonplanar | single 16/20/64 | 3.90 | 0.000 | 0.760 | 1.047 | 0.172 | 0.295 | 0.981 | 0.381 | 0.217 | 0.000 | 0.000 | 0.023 | - |

### Where the kernel spends its time

Exclusive milliseconds per stage. `singular points` includes the rounding of the exact tables in MPFR runs; `evidence` is the construction and validation of the returned boundary; `other` is argument checks, the conversion of the boundary values and the final error assembly.

| System | Destination | Digits/guard | Bits | Charts | Order | Total | singular points | connection series | recurrence | acceptance checks | evidence | other |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| planar | recorded destination | 16/8 | 106 | 1 | 8 | 2.61 | 0.04 | 0.50 | 0.41 | 1.18 | 0.11 | 0.37 |
| planar | recorded destination | 16/20 | 163 | 1 | 10 | 29.05 | 0.71 | 3.76 | 18.10 | 4.97 | 0.11 | 1.40 |
| planar | 1 | 16/8 | 106 | 1 | 16 | 3.76 | 0.04 | 0.83 | 1.08 | 1.35 | 0.10 | 0.35 |
| planar | 1 | 16/20 | 163 | 1 | 23 | 92.55 | 0.76 | 8.99 | 72.25 | 7.36 | 0.12 | 2.70 |
| planar | 10 | 16/8 | 106 | 1 | 33 | 10.18 | 0.15 | 4.31 | 6.25 | 3.84 | 0.16 | 0.95 |
| planar | 10 | 16/20 | 163 | 1 | 48 | 327.35 | 0.71 | 21.22 | 283.92 | 12.78 | 0.13 | 3.98 |
| planar | partner record | 16/8 | 106 | 2 | 45 | 23.08 | 0.44 | 5.38 | 11.95 | 4.64 | 0.11 | 0.56 |
| planar | partner record | 16/20 | 163 | 2 | 64 | 1448.65 | 1.02 | 76.05 | 1326.58 | 35.65 | 0.11 | 9.24 |
| nonplanar | recorded destination | 16/8 | 106 | 1 | 8 | 4.10 | 0.12 | 0.93 | 0.52 | 1.92 | 0.12 | 0.48 |
| nonplanar | recorded destination | 16/20 | 163 | 1 | 10 | 49.18 | 1.19 | 6.87 | 30.60 | 8.29 | 0.14 | 2.10 |
| nonplanar | 1 | 16/8 | 106 | 1 | 16 | 7.87 | 0.12 | 2.14 | 1.90 | 2.82 | 0.18 | 0.70 |
| nonplanar | 1 | 16/20 | 163 | 1 | 23 | 186.24 | 1.14 | 20.85 | 146.23 | 12.42 | 0.15 | 5.44 |
| nonplanar | 10 | 16/8 | 106 | 1 | 33 | 14.31 | 0.12 | 3.63 | 4.87 | 2.96 | 0.13 | 0.60 |
| nonplanar | 10 | 16/20 | 163 | 1 | 48 | 613.94 | 1.12 | 45.59 | 533.40 | 20.18 | 0.14 | 6.05 |
| nonplanar | partner record | 16/8 | 106 | 2 | 45 | 41.01 | 1.78 | 12.56 | 18.09 | 7.76 | 0.14 | 0.67 |
| nonplanar | partner record | 16/20 | 163 | 2 | 64 | 2584.56 | 2.82 | 172.08 | 2338.94 | 55.29 | 0.16 | 15.26 |

The order cap matters when it binds. With `--orders 16` and MPFR arithmetic the kernel reaches the destination at distance 10 in 66 charts and 3.54 s (planar) instead of one chart and 0.327 s.

### Threads

Workers started once, each performing 40 transports (two for the checked call) on one shared flow, pinned to sixteen hardware threads that other jobs also used.

| Route | System | Destination | Threads | Transports per second | Speed-up | Per thread |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| kernel 16/8 | planar | recorded destination | 1 | 379.0 | 1.00 | 1.00 |
| kernel 16/8 | planar | recorded destination | 2 | 487.0 | 1.29 | 0.64 |
| kernel 16/8 | planar | recorded destination | 4 | 929.3 | 2.45 | 0.61 |
| kernel 16/8 | planar | recorded destination | 8 | 1874.7 | 4.95 | 0.62 |
| kernel 16/8 | planar | recorded destination | 15 | 2701.9 | 7.13 | 0.48 |
| kernel 16/8 | planar | partner record | 1 | 32.0 | 1.00 | 1.00 |
| kernel 16/8 | planar | partner record | 2 | 61.9 | 1.93 | 0.97 |
| kernel 16/8 | planar | partner record | 4 | 122.9 | 3.84 | 0.96 |
| kernel 16/8 | planar | partner record | 8 | 229.5 | 7.17 | 0.90 |
| kernel 16/8 | planar | partner record | 15 | 359.1 | 11.22 | 0.75 |
| kernel 16/8 | nonplanar | recorded destination | 1 | 251.2 | 1.00 | 1.00 |
| kernel 16/8 | nonplanar | recorded destination | 2 | 464.5 | 1.85 | 0.92 |
| kernel 16/8 | nonplanar | recorded destination | 4 | 697.6 | 2.78 | 0.69 |
| kernel 16/8 | nonplanar | recorded destination | 8 | 1258.2 | 5.01 | 0.63 |
| kernel 16/8 | nonplanar | recorded destination | 15 | 1295.8 | 5.16 | 0.34 |
| kernel 16/8 | nonplanar | partner record | 1 | 25.3 | 1.00 | 1.00 |
| kernel 16/8 | nonplanar | partner record | 2 | 47.0 | 1.85 | 0.93 |
| kernel 16/8 | nonplanar | partner record | 4 | 72.1 | 2.84 | 0.71 |
| kernel 16/8 | nonplanar | partner record | 8 | 152.5 | 6.02 | 0.75 |
| kernel 16/8 | nonplanar | partner record | 15 | 220.3 | 8.69 | 0.58 |
| checked 16/8 | planar | recorded destination | 1 | 0.7 | 1.00 | 1.00 |
| checked 16/8 | planar | recorded destination | 4 | 1.8 | 2.78 | 0.70 |
| checked 16/8 | planar | recorded destination | 15 | 6.0 | 9.17 | 0.61 |

### Peak resident memory

Separate processes, one route and one system each, recorded destination and partner record.

| Route | System | After loading both systems | After the recorded destination | After the partner record |
| --- | --- | ---: | ---: | ---: |
| kernel 16/8/16 | planar | 57 MiB | 57 MiB | 57 MiB |
| kernel 16/8/16 | nonplanar | 57 MiB | 57 MiB | 57 MiB |
| checked 16/8/16 | planar | 57 MiB | 57 MiB | 115 MiB |
| checked 16/8/16 | nonplanar | 57 MiB | 62 MiB | 169 MiB |

### Agreement of the kernel with the checked call and with independent records

All sixteen records. `Reference` counts the destinations for which the checked reference succeeded. The two ratio columns are the largest difference to the reference divided by the kernel's transport-only estimate, and by the sum of both routes' complete estimates; both must be below one. The last column is the largest difference to independently computed values on the scale `max(1, |value|)`: the original solver's end point for the recorded destination, the other boson's boundary record for the partner.

| System | Destination | Digits/guard | Bits | Runs | Failed | Reference | Charts | Median seconds | Smallest verified digits | Largest / transport estimate | Largest / both estimates | Largest difference to independent values |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| planar | recorded destination | 16/8 | 106 | 8 | 0 | 8 | 1-1 | 0.00245 | 21 | 0.0053 | 8.3e-09 | 1.7e-32 |
| planar | recorded destination | 16/20 | 163 | 8 | 0 | 8 | 1-1 | 0.0286 | 21 | 0.215 | 7.3e-26 | 1.5e-49 |
| planar | recorded destination | 20/4 | 106 | 8 | 0 | 8 | 1-1 | 0.00247 | 21 | 0.0053 | 8.3e-09 | 1.7e-32 |
| planar | recorded destination | 20/20 | 176 | 8 | 0 | 8 | 1-1 | 0.0329 | 21 | 0.199 | 8.3e-30 | 1.7e-53 |
| planar | 0.01 | 16/8 | 106 | 8 | 0 | 8 | 1-1 | 0.00263 | 21 | 0.00648 | 1.0e-08 | - |
| planar | 0.01 | 16/20 | 163 | 8 | 0 | 8 | 1-1 | 0.0363 | 21 | 0.228 | 7.8e-26 | - |
| planar | 0.01 | 20/4 | 106 | 8 | 0 | 8 | 1-1 | 0.00262 | 21 | 0.00648 | 1.0e-08 | - |
| planar | 0.01 | 20/20 | 176 | 8 | 0 | 8 | 1-1 | 0.04 | 21 | 0.188 | 7.7e-30 | - |
| planar | 0.1 | 16/8 | 106 | 8 | 0 | 8 | 1-1 | 0.003 | 21 | 0.00589 | 8.7e-09 | - |
| planar | 0.1 | 16/20 | 163 | 8 | 0 | 8 | 1-1 | 0.0558 | 21 | 0.208 | 7.6e-26 | - |
| planar | 0.1 | 20/4 | 106 | 8 | 0 | 8 | 1-1 | 0.00307 | 21 | 0.00589 | 8.7e-09 | - |
| planar | 0.1 | 20/20 | 176 | 8 | 0 | 8 | 1-1 | 0.0568 | 21 | 0.186 | 4.4e-29 | - |
| planar | 1 | 16/8 | 106 | 8 | 0 | 8 | 1-1 | 0.00365 | 21 | 0.00532 | 4.2e-09 | - |
| planar | 1 | 16/20 | 163 | 8 | 0 | 8 | 1-1 | 0.0967 | 21 | 0.156 | 1.6e-22 | - |
| planar | 1 | 20/4 | 106 | 8 | 0 | 8 | 1-1 | 0.00376 | 21 | 0.00532 | 4.2e-09 | - |
| planar | 1 | 20/20 | 176 | 8 | 0 | 8 | 1-1 | 0.103 | 21 | 0.2 | 1.7e-26 | - |
| planar | 10 | 16/8 | 106 | 8 | 0 | 8 | 1-1 | 0.00724 | 20 | 0.0237 | 3.2e-10 | - |
| planar | 10 | 16/20 | 163 | 8 | 0 | 8 | 1-1 | 0.313 | 20 | 0.143 | 9.4e-23 | - |
| planar | 30 | 16/8 | 106 | 8 | 0 | 8 | 2-2 | 0.0171 | 20 | 0.0172 | 2.2e-11 | - |
| planar | 30 | 16/20 | 163 | 8 | 0 | 8 | 2-2 | 0.911 | 20 | 0.0859 | 1.8e-23 | - |
| planar | partner record | 16/8 | 106 | 8 | 0 | 7 | 2-3 | 0.0285 | 19 | 0.0231 | 1.8e-10 | 2.0e-28 |
| planar | partner record | 16/20 | 163 | 8 | 0 | 7 | 2-3 | 1.83 | 19 | 0.122 | 9.6e-23 | 2.6e-30 |
| nonplanar | recorded destination | 16/8 | 106 | 8 | 0 | 8 | 1-1 | 0.00461 | 21 | 0.00541 | 8.5e-09 | 1.7e-32 |
| nonplanar | recorded destination | 16/20 | 163 | 8 | 0 | 8 | 1-1 | 0.0513 | 21 | 0.205 | 6.9e-26 | 1.4e-49 |
| nonplanar | recorded destination | 20/4 | 106 | 8 | 0 | 8 | 1-1 | 0.00485 | 21 | 0.00541 | 8.5e-09 | 1.7e-32 |
| nonplanar | recorded destination | 20/20 | 176 | 8 | 0 | 8 | 1-1 | 0.0576 | 21 | 0.218 | 9.0e-30 | 1.8e-53 |
| nonplanar | 0.01 | 16/8 | 106 | 8 | 0 | 8 | 1-1 | 0.00475 | 21 | 0.00598 | 9.4e-09 | - |
| nonplanar | 0.01 | 16/20 | 163 | 8 | 0 | 8 | 1-1 | 0.0636 | 21 | 0.191 | 6.4e-26 | - |
| nonplanar | 0.01 | 20/4 | 106 | 8 | 0 | 8 | 1-1 | 0.00495 | 21 | 0.00598 | 9.4e-09 | - |
| nonplanar | 0.01 | 20/20 | 176 | 8 | 0 | 8 | 1-1 | 0.0707 | 21 | 0.213 | 8.7e-30 | - |
| nonplanar | 0.1 | 16/8 | 106 | 8 | 0 | 8 | 1-1 | 0.00552 | 21 | 0.00634 | 7.7e-09 | - |
| nonplanar | 0.1 | 16/20 | 163 | 8 | 0 | 8 | 1-1 | 0.0897 | 21 | 0.204 | 1.3e-25 | - |
| nonplanar | 0.1 | 20/4 | 106 | 8 | 0 | 8 | 1-1 | 0.0056 | 21 | 0.00634 | 7.7e-09 | - |
| nonplanar | 0.1 | 20/20 | 176 | 8 | 0 | 8 | 1-1 | 0.108 | 21 | 0.187 | 1.2e-28 | - |
| nonplanar | 1 | 16/8 | 106 | 8 | 0 | 8 | 1-1 | 0.00743 | 20 | 0.00608 | 7.9e-09 | - |
| nonplanar | 1 | 16/20 | 163 | 8 | 0 | 8 | 1-1 | 0.164 | 20 | 0.176 | 3.0e-22 | - |
| nonplanar | 1 | 20/4 | 106 | 8 | 0 | 8 | 1-1 | 0.00862 | 20 | 0.00608 | 7.9e-09 | - |
| nonplanar | 1 | 20/20 | 176 | 8 | 0 | 8 | 1-1 | 0.191 | 20 | 0.187 | 3.0e-26 | - |
| nonplanar | 10 | 16/8 | 106 | 8 | 0 | 8 | 1-1 | 0.0122 | 19 | 0.0226 | 5.1e-09 | - |
| nonplanar | 10 | 16/20 | 163 | 8 | 0 | 8 | 1-1 | 0.61 | 19 | 0.178 | 2.3e-21 | - |
| nonplanar | 30 | 16/8 | 106 | 8 | 0 | 7 | 2-2 | 0.0282 | 19 | 0.0163 | 2.1e-09 | - |
| nonplanar | 30 | 16/20 | 163 | 8 | 0 | 7 | 2-2 | 1.67 | 19 | 0.102 | 1.6e-21 | - |
| nonplanar | partner record | 16/8 | 106 | 8 | 0 | 4 | 2-3 | 0.0469 | 19 | 0.0217 | 6.6e-11 | 1.7e-27 |
| nonplanar | partner record | 16/20 | 163 | 8 | 0 | 4 | 2-3 | 2.69 | 19 | 0.0883 | 3.6e-23 | 5.5e-30 |

## Monte Carlo scenarios

A Monte Carlo integration transports to many destinations from the nearest
boundary of a dense bank, including destinations close to collinear and soft
surfaces. The scenarios below measure that use. They were recorded on
2026-11-28 on the same host at a load of 65 to 160, one single-threaded
process per core and up to sixteen processes at a time, so timings are again
indicative; controlled comparisons on pinned cores are noted where they were
made. Settings are requested digits / guard digits; the order cap is 80 and
was not reached. *Before* is the kernel as first recorded above; *after* is
the kernel with exact root-free letters, scaled charts, relaxed double-double
budgets, exact norms of cancelling root letters and no futile MPFR restarts
([canonical kernel](canonical-kernel.md)). Wherever a table has before and
after columns, both were measured in the same session, one after the other.

### Neighbouring records of the original solver's grids

Sources and destinations are pairs of boundary records of the original
solver's grids for the W and Z mass ratios, in all three sign chambers of the
crossings (fixtures in the format of `full-systems.json`, built from the
original plugin's grids, which are not part of this repository). *Nearest
neighbour*: a record and its nearest record of the same chamber; *near-collinear*
and *soft*: the records closest to `t = 0`, `u = 0` or the soft point, each from
its nearest neighbour (down to `|t|/mV^2 = 1.8e-6`); *hard*: the records of largest
energy; *far and cross-boson*: random pairs of one chamber and pairs between the
W and Z grids. The destination record's own values are the reference: *largest
difference* is the largest difference on the scale `max(1, |value|)`; no
result differed by more than its advertised accuracy plus ten times the
record's error. The 22 refused nonplanar pairs cross a singular surface
(`Error::Unsupported`), before and after. One repetition per transport, so the
per-group medians of a loaded host fluctuate by up to about 30 percent between
sessions: the row *planar hard 16/4* (15.9 against 21.7 ms) gave 16.7 against
16.4 ms in a later same-session rerun by the independent verification.

| System | Destinations | Transports | Setting | Before: median / mean / max ms | Before: left double-double | After: median / mean / max ms | After: relaxed budget | After: largest difference | After: smallest verified digits |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| planar | nearest neighbour | 240 | 16/4 | 4.9 / 9.0 / 138 | 0 | 5.0 / 9.3 / 142 | 0 | 1.1e-23 | 18 |
| planar | nearest neighbour | 240 | 16/8 | 5.6 / 10.5 / 172 | 0 | 5.6 / 10.8 / 182 | 0 | 5.7e-28 | 18 |
| planar | near-collinear | 120 | 16/4 | 74.7 / 87.8 / 278 | 0 | 77.3 / 90.6 / 300 | 0 | 9.3e-24 | 16 |
| planar | near-collinear | 120 | 16/8 | 126.6 / 2209.9 / 10760 | 48 | 97.9 / 115.8 / 385 | 0 | 5.6e-28 | 16 |
| planar | soft | 60 | 16/4 | 54.7 / 73.0 / 244 | 0 | 56.8 / 75.6 / 248 | 0 | 2.5e-24 | 16 |
| planar | soft | 60 | 16/8 | 762.6 / 2127.8 / 9791 | 34 | 70.9 / 97.4 / 330 | 0 | 2.4e-28 | 16 |
| planar | hard | 60 | 16/4 | 15.9 / 23.9 / 60 | 0 | 21.7 / 25.1 / 64 | 0 | 4.1e-25 | 18 |
| planar | hard | 60 | 16/8 | 19.8 / 29.8 / 75 | 0 | 21.0 / 30.3 / 76 | 0 | 3.8e-29 | 19 |
| planar | far and cross-boson | 138 | 16/4 | 83.8 / 93.0 / 333 | 0 | 85.4 / 96.2 / 335 | 0 | 7.2e-23 | 16 |
| planar | far and cross-boson | 138 | 16/8 | 104.7 / 248.7 / 12692 | 2 | 105.6 / 118.8 / 445 | 0 | 3.9e-27 | 16 |
| planar | all | 618 | 16/4 | 21.4 / 50.7 / 333 | 0 | 22.1 / 52.5 / 335 | 0 | 7.2e-23 | 16 |
| planar | all | 618 | 16/8 | 27.1 / 698.2 / 12692 | 84 | 27.7 / 65.6 / 445 | 0 | 3.9e-27 | 16 |
| nonplanar | nearest neighbour | 240 | 16/4 | 8.1 / 14.1 / 225 | 0 | 8.2 / 14.8 / 257 | 0 | 3.3e-24 | 17 |
| nonplanar | nearest neighbour | 240 | 16/8 | 9.0 / 109.9 / 8651 | 7 | 9.7 / 18.6 / 343 | 0 | 1.8e-28 | 17 |
| nonplanar | near-collinear | 120 | 16/4 | 121.7 / 145.0 / 448 | 0 | 128.9 / 151.5 / 461 | 0 | 8.5e-24 | 16 |
| nonplanar | near-collinear | 120 | 16/8 | 4369.5 / 5132.7 / 17550 | 95 | 173.2 / 204.8 / 614 | 0 | 1.7e-27 | 16 |
| nonplanar | soft | 60 | 16/4 | 90.9 / 121.9 / 411 | 0 | 93.0 / 127.2 / 418 | 0 | 2.6e-24 | 16 |
| nonplanar | soft | 60 | 16/8 | 3433.4 / 4553.4 / 15399 | 60 | 131.3 / 175.3 / 626 | 0 | 1.7e-27 | 16 |
| nonplanar | hard | 60 | 16/4 | 26.6 / 39.3 / 106 | 0 | 26.8 / 41.2 / 123 | 0 | 1.2e-24 | 18 |
| nonplanar | hard | 60 | 16/8 | 35.2 / 48.8 / 127 | 0 | 36.1 / 50.7 / 129 | 0 | 6.4e-29 | 18 |
| nonplanar | far and cross-boson | 138 (22 refused) | 16/4 | 112.8 / 138.7 / 538 | 0 | 116.9 / 145.9 / 556 | 0 | 2.8e-23 | 16 |
| nonplanar | far and cross-boson | 138 (22 refused) | 16/8 | 144.9 / 573.3 / 17813 | 5 | 149.9 / 185.0 / 738 | 0 | 1.4e-27 | 16 |
| nonplanar | all | 618 (22 refused) | 16/4 | 33.6 / 78.1 / 538 | 0 | 35.1 / 81.8 / 556 | 0 | 2.8e-23 | 16 |
| nonplanar | all | 618 (22 refused) | 16/8 | 43.8 / 1652.6 / 17813 | 167 | 45.1 / 107.5 / 738 | 0 | 1.7e-27 | 16 |

Before, 251 of the 1,236 transports at 16/8 left double-double arithmetic and
took 0.3 to 18 s each in MPFR; after, none does, and none needs a relaxed
budget either. At 16/4 no transport needed MPFR or a relaxed budget before or
after, and the times are unchanged within a few percent: the exact restriction
of root-free letters costs 2 to 6 percent (see below), which the 16/4 medians
show (planar 21.4 to 22.1 ms, nonplanar 33.6 to 35.1 ms). Results agree with
the records to `7e-23` or better at 16/4 and `4e-27` or better at 16/8, far
inside the advertised 16 to 19 digits.

**Controlled comparisons.** Run on pinned cores side by side on 72 of these
transports per family (24 nearest-neighbour, 24 near-collinear, 24 soft) with
five repetitions, with identical charts in every case:

- exact root-free letters and scaled charts against the kernel recorded first,
  at 16/4: median ratio of the new to the old time per transport 1.02 to 1.03
  (planar) and 1.04 to 1.06 (nonplanar);
- exact norms of cancelling root letters and the other final changes against
  the kernel with exact root-free letters only: at 16/4, median ratios 0.996
  to 1.007 in every group; at 16/8 the 41 nonplanar transports that needed a
  relaxed budget no longer do, the nonplanar near-collinear and soft median
  ratios are 0.87 and 0.85 (single cases from 0.54 to 1.29), the planar and
  nearest-neighbour ones 0.99 to 1.00, and the largest difference to the
  destination records falls from `1.1e-23` to `1.7e-27`. The exact norms are
  also used where no relaxation would have been needed: the seven nonplanar
  near-collinear and soft transports at 16/8 that had not relaxed became 4.5 to
  12 percent slower (ratios 1.045 to 1.121), some relaxed ones became slower in
  spite of losing their rerun (up to 1.29), and the median absolute times of
  the two groups rose from 199 to 217 ms (near-collinear) and from 117 to
  131 ms (soft) although their median ratios are below one. 16/4 is not
  affected.

**One phase-space point.** Fourteen transports drawn at random from these
distributions (eight planar, six nonplanar; 20,000 draws), in seconds:

| Destinations | Setting | Before: median / mean | After: median / mean | After: 99th percentile |
| --- | --- | ---: | ---: | ---: |
| nearest neighbour | 16/4 | 0.141 / 0.156 | 0.145 / 0.163 | 0.404 |
| nearest neighbour | 16/8 | 0.168 / 0.743 | 0.175 / 0.198 | 0.522 |
| near-collinear and soft | 16/4 | 1.48 / 1.49 | 1.53 / 1.55 | 2.41 |
| near-collinear and soft | 16/8 | 46.6 / 47.1 | 2.03 / 2.05 | 3.23 |

At 16/4 a point costs 3 to 4 percent more than with the kernel recorded first.
At 16/8 the mean of a nearest-neighbour point was 4.4 times its median before
and is 1.1 times it after.

### Random binary64 destinations from a bank

`--bank 200 --bank-check` per family, with a bank of 876 boundaries: both
records of each of the 438 nearest-neighbour, hard, far and cross-boson pairs
above (a record can occur more than once). The relative
distance to the nearest bank entry had a median of 0.015 and a maximum of
0.028 (radius 0.02). Every transport stayed in double-double arithmetic without
relaxing its budget, and none failed. *Path check* is the largest difference
between the transports from the nearest and from the second-nearest entry,
divided by the sum of both complete error estimates.

| System | Setting | Median / mean / max ms | Charts, median / max | Smallest verified digits | Path check |
| --- | --- | ---: | ---: | ---: | ---: |
| planar | 16/4 | 3.8 / 6.4 / 57 | 1 / 7 | 19 | 0.027 |
| planar | 16/8 | 4.2 / 7.4 / 70 | 1 / 7 | 19 | 4.3e-5 |
| nonplanar | 16/4 | 6.4 / 11.6 / 202 | 1 / 15 | 17 | 0.031 |
| nonplanar | 16/8 | 6.8 / 13.6 / 247 | 1 / 15 | 17 | 3.0e-5 |

A phase-space point (eight planar and six nonplanar draws) then costs 0.109 s
median and 0.121 s mean at 16/4 (0.126 s and 0.141 s at 16/8). With only the
sixteen boundaries per family of `full-systems.json` as the bank (eight records
and their recorded end points; `--cases all --bank 20`, measured with the
kernel before the exact norms of root letters), transports took 3.5 ms
(planar) and 5.9 ms (nonplanar) and the path check was below `1e-6`.

### Near-singular destinations far from the bank

When the bank has no point near a collinear or soft surface, the transport
starts far away. From the W record of the second crossing
(`s = 156.1`, `t = -86.1`, `b = 2.42` in the units `mV^2 = 1`),
`--distances collinear1:K,collinear2:K,soft:K` move the destination to relative
distance `10^-K` of `t = 0`, `u = 0` or the soft point, 86, 68 and 176 units
from the record. Three repetitions; *relaxed runs* at 16/8 are given for the
kernel without and with the exact norms of root letters, measured side by side:

| System | Destination | Distance | Charts | 16/4 ms | 16/8 ms | 16/8 relaxed runs, without / with norms | Verified digits |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| planar | `t` at `10^-2` | 85 | 17 | 135 | 157 | 0 / 0 | 17 |
| planar | `t` at `10^-4` | 86 | 33 | 247 | 309 | 0 / 0 | 17 |
| planar | `t` at `10^-8` | 86 | 65 | 492 | 618 | 0 / 0 | 16 |
| planar | `u` at `10^-8` | 68 | 65 | 499 | 632 | 0 / 0 | 16 |
| planar | soft at `10^-8` | 176 | 65 | 513 | 642 | 0 / 0 | 16 |
| nonplanar | `t` at `10^-2` | 85 | 17 | 227 | 262 | 0 / 0 | 18 |
| nonplanar | `t` at `10^-4` | 86 | 33 | 413 | 513 | 0 / 0 | 17 |
| nonplanar | `t` at `10^-8` | 86 | 65 | 810 | 1030 | 1 / 0 | 16 |
| nonplanar | `u` at `10^-8` | 68 | 65 | 819 | 1938 | 2 / 1 | 16 |
| nonplanar | soft at `10^-6` | 176 | 49 | 630 | 826 | 1 / 0 | 16 |
| nonplanar | soft at `10^-8` | 176 | - | fails | fails | - | - |

Each decade of approach costs eight charts. A relaxed run repeats the whole
transport, which is why the nonplanar `u` destination at 16/8 still takes
twice its 16/4 time.
The nonplanar soft destination at `10^-8` fails with `Error::Accuracy`
(estimate `1.7e-16` at 16/4 and `1.4e-16` at 16/8): the error of the 24-digit
source, grown over 176 units into the soft region (amplification `1.1e13`),
no longer supports 16 digits. At 16/8 that failure took 35.0 s with the
kernel before the early return, most of it an MPFR rerun of the whole path
that could not help, and takes 2.6 to 2.7 s now, since the relaxed run's
inherited share alone (`1.4e-16`) already misses the request (whole process,
including the setup of both systems; 3.1 s before the exact norms of root
letters). From a
nearer source, as in the soft scenario above, such points succeed.

### Close approaches from a kernel boundary

The verified range of double-double arithmetic at 16/4 goes further when the
approach starts nearer. From the same W records, a first kernel transport at
16/4 went to relative distance `10^-4` of the surface; from that boundary a
second transport at 16/4 went to `10^-8` ... `10^-14`, and a 16/20 transport
(MPFR) from the same boundary served as reference. Seconds per transport, the
faster of two runs, for the kernel without and with the exact norms of root
letters (otherwise identical, run alternately):

| System | Destination | Charts | Without norms | With norms | With norms: difference to 16/20 over the summed estimates |
| --- | --- | ---: | ---: | ---: | ---: |
| nonplanar | `t` at `10^-8` | 33 | 0.41 | 0.41 | 0.025 |
| nonplanar | `t` at `10^-10` | 49 | 0.62 | 0.63 | 0.025 |
| nonplanar | `t` at `10^-12` | 65 | 1.50 (relaxed) | 0.86 | 0.025 |
| nonplanar | `t` at `10^-14` | 81 | 26.5 (MPFR) | 1.07 | 0.025 |
| nonplanar | `u` at `10^-8` | 33 | 0.41 | 0.42 | 0.007 |
| nonplanar | `u` at `10^-10` | 49 | 1.12 (relaxed) | 0.64 | 0.006 |
| nonplanar | `u` at `10^-12` | 65 | 21.1 (MPFR) | 0.86 | 0.005 |
| nonplanar | `u` at `10^-14` | 81 | 25.9 (MPFR) | 1.09 | 0.005 |
| nonplanar | soft at `10^-8` ... `10^-14` | - | fails, partly after MPFR | fails in 0.4 to 1.2 | - |
| planar | `t`, `u`, soft at `10^-8` ... `10^-14` | 33 to 81 | 0.25 to 0.67 | 0.25 to 0.68 | at most 0.025 |

With the norms every successful transport stays in double-double arithmetic
with the full `10^-20` budget and verifies 16 digits. The nonplanar soft
destinations fail in both arithmetics, because the inherited error of the
boundary at `10^-4`, amplified by `10^15` to `4 10^16`, exceeds `10^-16`.

### Source selection of evaluate_single_pass

On a bank of the 40 sources of nearest-neighbour pairs of one chamber
(W, `s > 0`, `t < 0`), each pair's destination was evaluated with
`transport_from` from its own source and with `evaluate_single_pass` on the
bank (`--modes kernel,single-pass`, 16/4, three repetitions, with the kernel
before the exact norms of root letters; the selection is unchanged since).
Per call, median over the 40 destinations:

| System | transport_from | evaluate_single_pass | Difference (paired median) | Source selection and path admission |
| --- | ---: | ---: | ---: | ---: |
| planar | 5.1 ms | 11.4 ms | 6.3 ms | 6.2 ms |
| nonplanar | 8.4 ms | 53.7 ms | 44.7 ms | 43.6 ms |

The selection scans the bank in MPFR and admits the path exactly; for the
nonplanar family that is five times the transport itself. In an integrator,
pick the source with an index of your own and call `transport_from`.

### Settings for Monte Carlo integration

Use 16 digits and 4 guard digits. Every successful transport above stayed in
double-double arithmetic with the full `10^-20` budget at that setting:
neighbouring grid records down to `|t|/mV^2 = 1.8e-6`; approaches from 68 to
176 units away down to `10^-8` of a collinear surface (both families) and of
the soft point (planar family), and down to `10^-6` of the soft point for the
nonplanar family, whose destination at `10^-8` fails with `Error::Accuracy` in
double-double time; and approaches from a boundary at `10^-4` down to `10^-14`
of a collinear surface. That is the tested range; nearer destinations were not
measured. Transports are about
15 percent faster than with guard 8, and the requested 16 digits are checked
against the final estimate either way. Guard 8 buys margin for long paths and
smaller estimates (agreement with the grid records to `2e-27` instead of
`3e-23`). Destinations in the soft region need a source in that region: from
176 units, or from a boundary at `10^-4` of the soft point, the inherited
error no longer supports 16 digits, and the call fails in double-double time.

### Review fixes of the third round

The third review round corrected the weighted Dyson bound, which used the
largest row integral of the connection over a step where a bound of the
integral of the row maximum is needed (the former underestimates the growth
when rows peak in different parts of a step), took the Taylor and connection
tails from the largest of the last six terms, made every segment decision
exact, recomputed distances to zeros that binary64 cannot resolve, validated
the inputs and took the letter rounding over the whole series
([canonical kernel](canonical-kernel.md)). The scenarios above were measured
again with the kernel before and after these fixes in one session at a load of
210 to 450 (one-minute load average); raw records in
`reports/performance/2026-11-28-gg-hg-kernel-review`.

**Acceptance and estimates.** On the 1,236 neighbouring grid records at 16/4
and 16/8 no transport changed its outcome (1,214 succeed and the same 22
crossing pairs are refused, before and after), none left double-double
arithmetic or relaxed its budget or changed its number of charts, and every
result has the same verified digits and the same largest reported error to
within `1e-4` relative (in each repetition 2,092 of the 2,428 completed
transports moved by more than `1e-12`, none by more than `6.2e-5`, through the
letter rounding, which is now taken over the whole series): those errors come
from the componentwise bound. The differences to the records moved within the
rounding (largest `7.2e-23` at 16/4 and `3.9e-27` at 16/8, as
before), and none exceeds the advertised accuracy plus ten times the record's
error. The corrected weighted bound is
larger: its integrated norm by 2.8 percent in the median (at most 5.9), its
growth factor by 11 percent in the median (at most 24).
On 224 transports from the sixteen records of `full-systems.json` to
near-collinear and soft destinations (relative distance `10^-2` to `10^-8`)
and to random binary64 destinations, each compared with a 16/20 transport
(MPFR) from the same source, the same four nonplanar soft destinations at
`10^-8` fail before and after at both settings and no other outcome changed;
the same three transports relax their budget at 16/8, none at 16/4. Verified
digits are unchanged and the largest complete errors to four digits, the transport-only
estimates are up to 13 percent larger (the letter rounding is now taken over
the whole series), and the difference to the 16/20 transport is at most 0.070
(16/4) and 0.025 (16/8) of the sum of both transport-only estimates, as before,
with no verified-digit claim violated. The weighted growth factor rose by 7.8
percent in the median and 20 percent at most.

**Cost.** Before and after alternated three times per kernel; per transport
the fastest of the three repetitions, median / mean in ms of each kernel's
distribution, and the median over the transports of the paired ratio
after / before of the same transport:

| System | Destinations | Setting | Before | After | Paired ratio |
| --- | --- | --- | ---: | ---: | ---: |
| planar | nearest neighbour | 16/4 | 5.89 / 10.50 | 6.45 / 11.30 | 1.062 |
| planar | nearest neighbour | 16/8 | 7.15 / 12.62 | 6.95 / 12.72 | 1.021 |
| planar | hard | 16/4 | 18.2 / 27.1 | 22.5 / 30.1 | 1.079 |
| planar | near-collinear | 16/4 | 98.8 / 110.9 | 81.6 / 99.9 | 0.931 |
| planar | soft | 16/4 | 67.7 / 91.1 | 59.8 / 83.2 | 0.948 |
| planar | all | 16/4 | 25.2 / 61.5 | 25.4 / 60.3 | 1.023 |
| planar | all | 16/8 | 30.4 / 74.3 | 29.3 / 72.7 | 0.995 |
| nonplanar | nearest neighbour | 16/4 | 9.77 / 17.20 | 10.25 / 18.48 | 1.054 |
| nonplanar | nearest neighbour | 16/8 | 11.18 / 20.53 | 11.43 / 20.93 | 1.025 |
| nonplanar | hard | 16/4 | 32.9 / 46.0 | 39.5 / 51.2 | 1.069 |
| nonplanar | near-collinear | 16/4 | 137.1 / 178.0 | 149.5 / 172.3 | 1.003 |
| nonplanar | soft | 16/4 | 119.1 / 152.8 | 113.5 / 145.0 | 1.008 |
| nonplanar | all | 16/4 | 38.9 / 95.3 | 40.6 / 96.9 | 1.047 |
| nonplanar | all | 16/8 | 50.7 / 123.7 | 50.0 / 119.7 | 1.004 |

The medians of the two distributions of a group are not paired. At this load
the hard-group medians of single repetitions of the same kernel differ by up
to 27 percent nonplanar (37.75 to 47.97 ms) and 34 percent planar (21.30 to
28.57 ms) at 16/4, before the fixes (ordinary medians of 60 values), so the +24 and +20 percent of the hard rows lie within that
spread; paired per transport, their ratios are 1.08 and 1.07. The paired
ratios are the measure of the change.

A fourteen-transport point from nearest neighbours costs 0.168 / 0.187 s
before and 0.179 / 0.201 s after at 16/4 (median / mean), 0.199 / 0.224 s and
0.203 / 0.227 s at 16/8; over all destinations 1.032 / 1.064 s and
1.031 / 1.064 s at 16/4. At this load the stage times of the unchanged Taylor
recurrence differed by up to 10 percent between the two kernels, which is the
resolution of these numbers. The stage that grew systematically is the
preparation of a transport (`Stage::Compilation`, which includes the exact
segment decisions and the multiprecision zeros): by 0.05 to 0.26 ms (median)
for nearest-neighbour and hard destinations, by up to 0.49 ms for the
cross-boson pairs, whose paths also change `b` and so restrict more singular
polynomials to higher degree.

In the bank scenario (both kernels run at the same time), median / mean per
transport went from 4.86 / 7.73 to 4.28 / 7.05 ms (planar, 16/4), 5.19 / 8.61
to 4.89 / 8.33 ms (planar, 16/8), 8.86 / 15.52 to 9.20 / 15.35 ms (nonplanar,
16/4) and 10.48 / 18.22 to 9.62 / 17.91 ms (nonplanar, 16/8), with no failure,
relaxed budget or MPFR run and the same path checks (0.027 and `4.3e-5`
planar, 0.031 and `3.0e-5` nonplanar) and smallest verified digits as before.

**Close approaches and chains.** From the boundary at `10^-4`, every
collinear destination of both families and every planar soft destination at
`10^-8` ... `10^-14` again stays in double-double arithmetic with the full
`10^-20` budget and verifies 16 digits (0.26 to 0.92 s planar, 0.43 to 1.20 s
nonplanar); the difference to the 16/20 transport is at most 0.025 of the
summed estimates; the nonplanar soft destinations fail with the same estimates
as before. The four-hop chains are unchanged: advertised 16 digits at the end,
the same complete estimates, differences to a direct 16/20 transport at most
`4.7e-3` of them, provenance 229 bytes. The hopeless soft request at 16/8
still fails without an MPFR run, with the same estimate `1.408e-16` and
inherited share `1.407e-16` (the weighted growth in the message rose from
`1.13e13` to `1.28e13`), in 2.99 and 3.06 s as a whole process (2.87 and 3.08 s
before).

### Second follow-up: constant content of radicands

The verification of these fixes found that the kernel dropped the constant
denominator of a radicand, so that `r^2 = x + 1/4` was continued as
`sqrt(4x + 1)`, and that an exact-coordinate hit of `transport_from` returned
malformed boundaries; both are fixed ([canonical kernel](canonical-kernel.md)).
Every Higgs+jet radicand is a polynomial with integer coefficients, which the
corrected conversion stores as before (a unit test asserts it), and these
scenarios contain no exact hits. Measured in one session at a load of 98 to
127 (one-minute load average), the kernel before and after the two fixes, three
repetitions of the 1,236 grid transports per setting in alternating order:
every field of all 2,472 records except the times is identical before and
after in each repetition (outcome, charts, rejected steps, orders, working
bits, verified digits, largest reported error, difference to the record and
every diagnostic of the estimate), and so are the 800 transports of the bank
scenario (`--bank 200 --bank-check`, both kernels at the same time) with their
path checks. Paired per transport, fastest of three repetitions, the median
ratio after / before lies between 0.994 and 1.019 in every group of both
families and settings (nearest neighbour at 16/4: 1.019 planar, 0.994
nonplanar; hard: 1.009 and 0.999). In the bank scenario, one run per kernel,
the paired ratio of the in-process medians of three repeats lies between 0.987
and 1.001; a fourteen-transport
point from nearest neighbours costs 0.143 / 0.160 s before and
0.144 / 0.161 s after at 16/4 (median / mean). The fixes change neither the
results nor, beyond noise of about two percent, the cost of these transports.

### Third follow-up: source validation on the kernel path

The kernel path of `transport_from` now validates the stored precision and the
claimed accuracy of every coefficient of its source, as an exact-coordinate hit
did ([canonical kernel](canonical-kernel.md)), with a binary64 comparison away
from the threshold and the multiprecision one near it. Measured on the bank
scenario (`--bank 200 --bank-check`, 16 digits, guards 4 and 8, order 80, three
in-process repeats), one process at a time: the kernel before the change and
with the change alone, five process runs each in alternating order, in one
session at a load of 164 to 242 (one-minute load average), and, for the
comparison of results only, one run with all code changes of this round (also
the step guards and rounding and the exact discriminants of quadratic singular
polynomials) at a load of 152. All 800 transports of every run complete, and
every field of every record except the time is identical in all eleven runs,
path checks included. Paired per transport, fastest of the
five in-process medians, the median ratio after / before is 0.993 (16/4) and
0.986 (16/8) planar, 0.974 and 0.990 nonplanar, 0.986 over all 800 (quartiles
0.967 and 1.001); the pooled medians are 3.87 -> 3.81 ms and 4.21 -> 4.10 ms
planar, 6.64 -> 6.52 ms and 7.26 -> 7.01 ms nonplanar. The ratio measures the
net effect of two changes: the new check of the source (timed directly, fastest
of five times 3,000 calls on sources of the same shape: 12 us for 48 masters
and 15 us for 61 masters at five epsilon orders, from 107 to 282 bits, 0.3 and
0.2 percent of the median transports above) and the binary64 decision that the
check of every exported boundary now shares, which before took the
multiprecision comparison (68 us for 48 and 85 us for 61 masters at 107 bits;
up to 133 us at higher precision). The expected net saving, about 45 to 55 us
per transport or 0.8 to 1.1 percent, matches the measured 0.986: the change is
cost-neutral or slightly faster.

### Fourth follow-up: binary64 accounts

The kernel's error accounts no longer underflow at extreme working precision
or coefficient magnitude ([canonical kernel](canonical-kernel.md#binary64-accounts));
inside the binary64 normal range they are computed by the same operations in
the same order as before. Measured in one session at a load of 185 to 257
(one-minute load average), the kernel before and after the change: three
repetitions of the 1,236 grid transports per setting in alternating order,
then five process runs of the bank scenario (`--bank 200 --bank-check`, 16
digits, guards 4 and 8, order 80, three in-process repeats) per kernel in
alternating order, one process at a time. Every field of all 2,472 grid
records except the times is identical before and after in each repetition,
and every field of all 800 bank records in all ten runs, path checks
included. The retired user-space instructions of one bank run per family
(`perf stat`, guards 4 and 8, one in-process repeat) rise by 0.29 percent
(planar, 38.63 to 38.74 billion) and 0.28 percent (nonplanar, 68.84 to
69.03 billion), about 0.28 and 0.48 million instructions per transport. The
wall-clock times at this load do not resolve that: paired per transport,
fastest of the five in-process medians, the median ratio after / before of
the bank scenario is 1.018 (planar) and 0.983 (nonplanar), 1.002 over all 800
(quartiles 0.976 and 1.024), and the grid groups, fastest of three, lie
between 0.943 and 1.070, with opposite signs for the two settings of one
family (planar 1.031 at 16/4 and 0.957 at 16/8).

### Fifth follow-up: double-double range

Double-double arithmetic is now used only for numbers it holds with their 106
bits: kernels with a constant below `2^-969` start in MPFR, and a double-double
run that meets a letter, radicand, coordinate or derivative value below that
range is repeated in MPFR; the supplied floors are rounded upward beyond 307
digits ([canonical kernel](canonical-kernel.md#double-double-domain)). The
Higgs+jet constants are small rationals, no Higgs+jet transport meets any of
these conditions, and the floors of their claims (16 to 24 digits) are
unchanged. Measured in one session at a load of 162 to 230 (one-minute load
average), the kernel before (`c752d4a8`) and after (`4f306a6b`), as in the
fourth follow-up: three repetitions of the 1,236 grid transports per setting in
alternating order, then five process runs of the bank scenario per kernel in
alternating order, one process at a time. Every field of all 2,472 grid
records except the times is identical before and after in each repetition, and
every field of all 800 bank records in all ten runs, path checks included.
Retired user-space instructions (`perf stat`, one process per family and
kernel): the bank scenario (guards 4 and 8, one in-process repeat, two runs per
kernel) rises by 0.02 percent (planar, 38.742 to 38.750 billion; nonplanar,
69.030 to 69.046 billion, about 20,000 and 40,000 instructions per transport),
and the grid's near-singular scenarios (all 376 transports of each family at
16/4 and 16/8) by 0.04 percent (planar, 399.96 to 400.14 billion) and 0.09
percent (nonplanar, 660.53 to 661.15 billion), the cost of the range tests at
each chart center. A first version that tested every constant of every entry
instead of the smallest constant of each letter cost 0.13 percent on the bank
scenario. The wall clock at this load does not resolve these: paired per
transport, fastest of the five in-process medians, the median ratio after /
before of the bank scenario is 0.993 (planar), 0.998 (nonplanar) and 0.995
over all 800 (quartiles 0.977 and 1.013); the grid groups, fastest of three,
lie between 1.007 and 1.033.

### Sixth follow-up: one double-double domain

A double-double run now keeps every number it imports or forms in
`[2^-400, 2^400]`, and otherwise the call runs in MPFR arithmetic
([canonical kernel](canonical-kernel.md#double-double-domain)); the propagated
bounds include the rounding of the connection's entries. The Higgs+jet
transports never leave the domain: instrumented runs of all 2,472 grid records
and of the 800 bank records find every tested number between `2^-93` (a
boundary error) and `2^41` (a letter value), except for the coefficients of the
solution, whose numerical zeros go down to `2^-730` (those stored in the
boundaries are `10^-200`) and lie below their error bounds. Measured in one
session at a load of 125 to 260 (one-minute load average), the kernel before
(`ebc3a760`) and after (`8304939d`), as in the fourth follow-up: every field of
all 2,472 grid records except the times is identical, and every field of all 800
bank records in three runs, path checks included; a repetition of the grid
before the change is identical too. Retired user-space instructions (`perf
stat`, one process per family): the bank scenario (guards 4 and 8, one
in-process repeat, two runs per kernel) -0.01 percent (planar, 38.750 to 38.744
billion) and +0.01 percent (nonplanar, 69.047 to 69.056 billion), and the grid's
near-singular scenarios -0.17 percent (planar, 400.13 to 399.45 billion) and
-0.13 percent (nonplanar, 661.10 to 660.24 billion): only the powers that the
root letters contain are evaluated. Paired per transport, fastest of the three
in-process medians, the median ratio after / before of the bank scenario is
1.007 (quartiles 0.989 and 1.029) at this load.

The last commit of the sixth follow-up adds the cancellation of derivative
terms to the letter rounding. The planar records are identical to the ones
before; of the nonplanar ones, 243 of 1,236 grid records (guards 4 and 8) and 6
of 400 bank records change, in the rounding of the letters and what follows from
it: the recorded rounding share of 178 grid records rises by up to a factor of
32, the largest reported error of a transport changes by at most `1.65e-4`
relative (216 records), and the truncation share of five transports, some of
whose parts are now evaluated from exact restrictions, changes too. Steps, orders, working bits and verified digits are
unchanged. Retired instructions relative to `8304939d`: bank scenario +0.27
percent (planar, 38.848 billion) and +0.37 percent (nonplanar, 69.31 billion),
near-singular scenarios +0.27 percent (planar, 400.53 billion) and +0.38
percent (nonplanar, 662.73 billion), relative to `ebc3a760` +0.25, +0.38, +0.10
and +0.25 percent; the bank's paired median wall-clock ratio is 1.020 (quartiles
0.989 and 1.042).

### Seventh follow-up: exact root sheets and factor counts

The root sheets at both ends of a segment are now decided from the exact
radicand values, the double-double domain is tested per component, the letter
rounding counts the rounded factors of every term, and zero and infinite wide
accounts no longer become NaN
([canonical kernel](canonical-kernel.md#what-is-exact-and-what-is-numerical)).
Measured in one session at a load of 135 to 570 (one-minute load average)
against the kernel before (`fe757fb0`), on the 1,236 grid transports per
setting and two process runs of the bank scenario per kernel: the exact sheets
with the per-component domain (`944bf95d`), and the wide accounts with the
other fixes of the estimates (`efc28912` against `73c34b07`), leave every field
of all 2,472 grid records and of all 800 bank records except the times
identical. The factor counts (`73c34b07`) change error fields, and where the
larger estimate of a `P + Q m` part sends it to its exact restrictions, values
far below their errors. In the grid: the rounding share of 1,758 records
(median factor 1.43 over the records that change, 1.05 over all 2,428, at most 2.96,
down to 0.007 where exact restrictions take
over), the truncation share of 219, and the largest reported error of 2,137,
by at most `1e-3` relative in all but five nonplanar records and by 42 percent
at most (a nonplanar collinear record at 16/4 whose largest error comes from
the letter rounding); the difference to the recorded values of 191 records
moves at the level of `1e-29` to `1e-25`, many orders below their errors, and
152 of them come closer. Steps, rejected steps, orders, working bits (106
throughout), verified digits and the 44 refused calls are unchanged. In the
bank scenario the path check (difference over both errors) of 73 planar and 265
nonplanar records changes, its largest values staying 0.027 and 0.031, and
nothing else. Retired user-space instructions of the bank scenario (two runs
each, spread below 0.003 percent): -0.21 and -0.27 percent (planar, nonplanar)
for the exact sheets, +0.10 and +0.26 percent with the factor counts, and +0.26
percent (38.848 to 38.947 billion) and +0.48 percent (69.311 to 69.642 billion)
for the whole round.

## Reading the numbers

**Checked call.** For a single chart the Taylor recurrence in MPFR arithmetic
is the largest stage, 15 to 44 percent, and most of it is the second
precision/order profile: at 67 more bits and 32 more orders it costs two to
four times the first. Exact work that depends on the path and is repeated for
every destination (pullback, exact preparation and both numerical
compilations) is 0.68 s of 1.52 s for the planar and 2.37 s of 4.45 s for the
nonplanar system at the cheapest setting. Residual chart, acceptance checks and
profile comparison together are 18 to 26 percent, cache admission 3 to 7
percent. A `perf` profile of the planar call has 13 percent of its samples in
the MPFR multiply and add wrappers and 17 percent in `malloc` and `free`: every
arithmetic operation allocates its result.

On long paths the checked call and the fixed integration become one to two
orders of magnitude slower, because the restricted letters have higher degree
and larger rational coefficients when all three variables move, and steps are
rejected. The transport to the partner record takes 18 to 67 s (planar) and 38
to 405 s (nonplanar).

**Kernel.** In double-double arithmetic a short transport costs 2.6 ms
(planar) and 4.1 ms (nonplanar). Nearly half of that is the acceptance checks,
which evaluate the connection from the exact letters at the end and the middle
of the step; the connection series, the recurrence and fixed overheads share
the rest. The recurrence grows with the square of the order and is the largest
stage from about order 30. The partner transport takes 23 ms and 41 ms in two
charts of order 45. That is 250 to 4000 times faster than the cheapest checked
setting in the first table. In MPFR arithmetic the kernel is 11 to 63 times
slower than in double-double, since its generic operations allocate like those
of the checked call, and still 12 to 200 times faster than the checked call at
the same digits and guard digits.

**Requested digits, guard digits and order.** For the checked call the
requested digits and the guard digits change the time by a few percent between
the settings shown; the starting order is the main lever, because the second
profile adds 32 orders to it. For the kernel the sum of digits and guard
digits selects the arithmetic: up to 27 it is double-double, beyond it MPFR.
The order follows from the step: 8 at a step ratio of `10^-5` and 45 at the
largest ratio of one quarter.

**Phase-space point.** Fourteen transports from supplied boundaries to
destinations 0.001 away take 0.049 s with the kernel on one core, against
104 s for the checked call at its 20/40/64 setting and an estimated 39 s at its
cheapest setting shown. The 0.049 s are for these 1e-3-long transports only;
from the nearest neighbour in a bank a point costs 0.11 to 0.16 s at 16/4, see
above.

**Threads and memory.** Calls on one shared flow scale with 0.6 to 0.97 of
ideal per thread up to eight threads on this busy host and 0.34 to 0.75 at
fifteen. Nothing is shared but immutable data and the allocator. The kernel
adds no measurable resident memory to the 57 MiB of the loaded systems; the
checked call reaches 115 MiB and 169 MiB on the partner path, and 365 MiB in
the nonplanar process of the timing campaign.

**Binary64 destinations.** With destination coordinates rounded to binary64 the
restricted system has 53-bit dyadic coefficients. The checked call and the
fixed integration then fail at 16 + 8 digits in both families with
`unresolved or ill-conditioned pole roots`; at 20 + 40 digits the planar
checked call succeeds in 11.7 and 12.9 s instead of 4.1 s and the nonplanar
one still fails. The kernel, which has no restricted exact system, takes 4 to
10 ms and agrees with the planar reference to `1.5e-32`.

**Agreement.** All 480 kernel measurements on the sixteen records succeeded.
For the 468 with a checked reference, the difference never exceeds 0.23 of the
kernel's transport-only estimate and `4.5e-6` of the sum of both routes'
complete estimates. Six of the 112 checked references failed on long paths,
because the weighted bound on the growth of the inherited 24-digit error
exceeds 16 digits; the kernel reports 19 digits there from its componentwise
bound. On the partner paths its values agree with the independent records to
`1.7e-27` on the scale `max(1, |value|)`.

## What remains

- A build without the processor's fused multiply-add as a compile-time target
  feature calls a library routine for every `DoubleFloat` product. The
  recurrence dispatches on the feature at run time; the connection series and
  the checks do not, and 16 percent of the samples of a long transport are in
  that routine. `-C target-cpu=native` removes the calls; this was not
  measured here.
- The MPFR arithmetic of the kernel allocates per operation. In-place
  arithmetic would close most of its distance to double-double.
- The checked call's cost per path is unchanged by this work.
- Destinations in different directions do not share a chart. Sharing would
  need an expansion in several variables.
- A double-double run whose rounding exceeds its budget is repeated from the
  start with the relaxed budget; continuing from the failing chart would save
  the repeated charts. With the exact norms of root letters, relaxations at
  16/8 remain rare near collinear surfaces at `10^-8`: once in the scenarios
  above (a nonplanar near-collinear destination), 3 of 224 transports in an
  independent set of near-singular and random destinations, and the 18/9
  partner path of `tests/gg_hg.rs`; none at 16/4 in any measured set.
- Root letters that are not of the shape `P + Q m` (three planar letters in
  `b` alone, constant on the paths measured) are still evaluated in the
  working arithmetic only.
- A bank needs points near collinear and soft surfaces: each decade of
  approach costs eight charts, and over long paths into the soft region the
  inherited error of a 24-digit source no longer supports 16 digits.
- The double-double range at 16/4 is established for the destinations listed
  under the Monte Carlo settings, not beyond.
