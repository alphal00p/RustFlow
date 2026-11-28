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
  [canonical kernel](canonical-kernel.md) with its own error estimate.

The sources are the sixteen supplied boundary records of
`fixtures/gg-hg/full-systems.json` (W and Z, four crossings, both families).
Their values carry 100 decimal digits and 24 digits of evidence.

## Running it

```sh
cargo run --release --locked --example gg_hg_transport_benchmark -- --help
cargo run --release --locked --example gg_hg_transport_benchmark -- \
  --cases W-Planar_EW1-2,W-NP_EW1-2 --modes checked,single,kernel \
  --digits 16,20 --guards 8,20 --orders 16,32,64 \
  --distances fixture,1,10 --repeats 3 > timing.jsonl
python3 scripts/gg_hg_transport_table.py timing timing.jsonl
python3 scripts/gg_hg_transport_table.py accuracy timing.jsonl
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

`--binary64` first rounds the destination coordinates to binary64, as
kinematics from a Monte Carlo generator would be. `--threads N` runs each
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

One phase-space point of the amplitude needs fourteen transports: four planar and three nonplanar crossings for W and for Z. The first nonplanar crossing does not enter the form factors. Each of the fourteen supplied records was transported to its recorded destination.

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

**Phase-space point.** Fourteen transports from supplied boundaries to nearby
destinations take 0.049 s with the kernel on one core, against 104 s for the
checked call at its 20/40/64 setting and an estimated 39 s at its cheapest
setting shown.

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
