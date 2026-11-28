# Single-pass transport of canonical systems

`algebraic::CanonicalKernel` evaluates a canonical connection
`dY = epsilon * sum_a M_a dlog(L_a) Y` along a straight real segment without
any exact algebra on that segment. It performs one numerical integration and
reports an error estimate from that integration itself. It exists for workloads
that transport the same system to very many points from nearby boundaries, such
as Monte Carlo integration over a dense boundary bank.

The checked interface, `RustFlow::evaluate_to`, is unchanged and remains the
route for results that must be independently recomputed. The kernel is opt-in
through new methods.

## Interfaces

```rust,ignore
let flow = RustFlow::new_canonical(system, &basis, &normalization, prescription, domain)?;

// One supplied boundary, shared references only, no bank.
let result = flow.transport_from(&source, &destination, Some(&germ), range, &options, &context)?;
result.boundary;            // CachedBoundary with estimated evidence
result.transport_errors;    // the estimate without the inherited boundary error
result.diagnostics;         // steps, order, bits, composition of the estimate

// Select the source in a read-only bank first.
let result = flow.evaluate_single_pass(&bank, &destination, Some(&germ), range, &options, &context, &policy)?;
```

`transport_from` and `evaluate_single_pass` take `&self` and never write to a
bank. Any number of threads can call them on one flow at once; each keeps what
it wants of the returned boundaries, for example in a thread-local bank that is
merged later with `RustFlowCache::insert_many`. `evaluate_single_pass` selects
its source with the caller's `TransportCost` policy, the exact straight-path
admission and the accuracy fallback of `evaluate_to`.

That selection is not cheap next to the kernel: on a bank of 40 Higgs+jet
boundaries it added a median of 6.3 ms (planar) and 45 ms (nonplanar) per call
to transports of 5 ms and 8 ms, almost all of it the linear MPFR scan and the
exact path admission ([benchmark](gg-hg-transport-benchmark.md#source-selection-of-evaluate_single_pass)).
In a Monte Carlo inner loop, select the source with an index of your own (for
example a binary64 nearest-neighbour search within the destination's chamber)
and call `transport_from`.

The lower-level `CanonicalKernel::transport` takes a `KernelRequest`, built with
`KernelRequest::new(source, destination, germ, coefficients, errors,
verified_digits)` from explicit coordinates, coefficients, their errors, the
claimed digits and a root germ; `with_complete_errors(true)` declares the errors
complete per coefficient (see the floor below). The request is
`#[non_exhaustive]`, so fields can be added without breaking callers.
`CanonicalAlgebraicSystem::kernel` returns the kernel of a system, built on
first use and shared by its clones.

`FlowOptions` are read as follows.

| Field | Meaning for the kernel |
| --- | --- |
| `digits` | Accuracy to reach on the scale `max(1, abs(coefficient))`, including inherited boundary error. The call fails with `Error::Accuracy` otherwise. |
| `guard_digits` | Additional digits of the local error budget of each chart, `10^-(digits + guard_digits)`. They pay for error growth along the path and for several charts. |
| `arithmetic_guard_digits` | Additional digits of arithmetic precision that do not tighten the budget. |
| `series_order` | Largest Taylor order of a chart. The order actually used follows from the step. |
| `max_steps` | Largest number of accepted plus rejected steps. |
| `max_precision_attempts` | Largest number of MPFR precisions tried after rounding failures. |

The default `guard_digits = 40` selects MPFR arithmetic. A request such as
`digits = 16, guard_digits = 8` runs in double-double arithmetic.

For Monte Carlo integration use `digits = 16, guard_digits = 4`. On 1,236
Higgs+jet transports between neighbouring boundary records, including
destinations down to `|t|/mV^2 = 1.8e-6` of a collinear surface, every
transport stayed in double-double arithmetic with the full `10^-20` budget,
verified at least 16 digits and agreed with the destination record within its
advertised accuracy. So did approaches from 68 to 176 units away down to
relative distance `10^-8` of a collinear or soft surface, and from a kernel
boundary at `10^-4` down to `10^-14` of a collinear surface. This is the tested
range of that statement; nearer destinations were not measured. Destinations in
the soft region that a far source cannot support fail with `Error::Accuracy` in
double-double time. Guard 8 gives about 15 percent slower transports and
smaller estimates (see
[the benchmark](gg-hg-transport-benchmark.md#monte-carlo-scenarios)). More
guard digits buy margin for long paths, not accuracy: the requested `digits`
are checked either way.

## What is exact and what is numerical

`CanonicalKernel::new` extracts once per system, as exact Gaussian rationals:

- every letter with a nonzero matrix, as numerator and denominator polynomials
  in the variables and the root generators;
- every radicand, as numerator and denominator polynomials in the variables;
- the nonzero positions of `sum_a M_a` with their letters and constants;
- the distinct irreducible factors of the system's retained nonzero conditions.
  Their zeros contain every singular point of the connection on any sheet.

Per transport, exactly computed are the two end points, every chart center
(a rational value of the segment parameter with a short binary expansion), the
restriction of each singular polynomial to the segment, and for restrictions of
degree one and two the decision whether a zero lies on the closed segment. Zeros
of restrictions of higher degree come from the checked MPFR root finder that
compiled systems use. A zero on the segment, a singular end point or a segment
inside a singular surface is rejected. Because both ends are tested exactly
against every singular polynomial, the exact domain test of the destination is
not repeated when the identity carries no caller-supplied conditions; with such
conditions the full `CachedBoundary::validate` runs as usual.

Also exact, once per transport, is the restriction to the segment of every
polynomial without root generators: each radicand, and the numerator and
denominator of each letter that contains no registered root. At a chart center
these polynomials in the segment parameter are Taylor-shifted in exact
rational arithmetic and only then rounded. Their value and every derivative at
the center are therefore correctly rounded, whatever the cancellation between
the terms of the letter: `u = b - s - t` at a point where `u` is ten orders of
magnitude smaller than `s` costs no digits.

A numerator or denominator with registered roots of the shape `P + Q m`, with
`P` and `Q` free of roots and `m` a product of distinct registered roots whose
radicands are polynomials, has the root-free norm
`N = (P + Q m)(P - Q m) = P^2 - Q^2 m^2`. Such a part is evaluated in the
working arithmetic first. When its rounding estimate exceeds a thousandth of
the chart's local budget, `P` and `Q` are rounded from their exact restrictions
instead, and if `P` and `Q m` still cancel, the kernel uses
`dlog(P + Q m) = dlog(N) - dlog(P - Q m)` with `N` restricted to the segment
and Taylor-shifted exactly like a root-free letter. `P - Q m` does not cancel
where `P + Q m` does, so the approach to the surface where the letter vanishes
costs no digits either. These restrictions are built on first use in a
transport. Every root letter of the nonplanar Higgs+jet family and 8 of the
11 of the planar family have this shape.

Everything else is numerical. At a chart center the registered roots are
recomputed from their radicands on the sheet selected by continuation, the
other letters that contain roots are expanded as short series in the working
arithmetic, and `dlog(L_a)` follows by series division. The solution coefficients then satisfy
`(k + 1) Y_{e, k+1} = sum_l A_l Y_{e-1, k-l}` with `A = sum_a M_a dlog(L_a)`.

## Arithmetic

Requests with `digits + guard_digits + arithmetic_guard_digits <= 27` use
Symbolica's 106-bit `DoubleFloat`. The convolutions of the recurrence
accumulate error-free products in a double-double accumulator and use the
processor's fused multiply-add when it is detected at run time.

If the rounding estimate of a chart alone exceeds its budget, the run stops.
When a budget one digit above that estimate still leaves at least one guard
digit beyond `digits`, the transport is repeated in double-double arithmetic
with that relaxed budget, up to three times; otherwise, or when the relaxed run
misses the requested digits, the call restarts in MPFR arithmetic with the full
budget. `KernelDiagnostics::budget_digits` and `budget_relaxations` report what
was used. The requested `digits` are always checked against the final
estimate, so a relaxation can only cost speed, never the accuracy contract.

A relaxed run that misses the requested digits is not escalated when the
inherited boundary error alone, propagated along the path, already misses
them: no working precision changes that share, so its `Error::Accuracy` is
returned at once and says so. That share is the smaller of the weighted and the
componentwise bound of the inherited error alone (the componentwise
propagation is linear, so its share is the difference of the bounds with and
without the inherited error). For the nonplanar W record of the second
crossing transported towards the soft point at 16 + 8 digits (176 units, to
relative distance `10^-8`), the failure took 35.0 s with an MPFR rerun and
takes 2.6 s now; the relaxed run's inherited share, `1.407e-16`, equals the
final estimate of the MPFR run that is no longer made.

Larger requests start in MPFR at `digits + guard_digits +
arithmetic_guard_digits + 8` decimal digits, at least 40. MPFR precision is
raised up to `max_precision_attempts` times on further rounding failures.

## Steps and orders

Let `R` be the distance from the chart center to the nearest singular point in
the segment parameter. A step covers at most `R / 4`. Its Taylor order is the
smallest that reaches the local budget for the ratio `step / R`, at least 8 and
at most `series_order`; a small `series_order` shortens the step instead. A
rejected step is halved inside the same chart, up to eight times.

Every series of a chart is expanded in `m = (l - center) / h`, where `h` is the
first proposed step of that chart, so the step ends at `m = 1` (or `1/2`,
`1/4`, ... after halvings). The Taylor coefficients then decrease like
`(h / R)^k <= 4^-k` instead of growing like `R^-k`, and no error account
overflows binary64 however close the destination lies to a singular surface.
A non-finite value or error account is a hard `Error::Numerical`; it is never
mistaken for insufficient precision.

## Error estimate

For the Taylor polynomial `P` of one chart, `D = P' - A P` is its differential
defect. The error `e = P - Y` of that chart solves `e' = A e + D` with
`e(center) = 0`, so it is determined by `D` and the growth of the connection.
For each step the kernel forms, per coefficient:

1. **Defect.** `step * max(|D(end)|, |D(middle)|)`, where `A` at the end and the
   middle of the step is recomputed from the exact letters at those exact
   points, independently of the chart's series. For a polynomial whose stored
   coefficients satisfy the recurrence this overestimates the integrated defect
   by about the Taylor order.
2. **Tail.** A geometric bound on the neglected terms, `2 max_k(|c_k| R^k)
   (step / R)^(K+1) / (1 - step / R)` over the last six coefficients, using
   that the solution is regular inside the disk of radius `R`.
3. **Rounding.** The rounding unit times the magnitude of the terms of the
   defect evaluation and of the polynomial evaluation, plus the cancellation of
   each letter value at the chart center propagated through the connection.

The larger of 1 and 2 plus 3 must not exceed the local budget times
`max(1, |value|)`. A step that fails is halved; if rounding alone exceeds the
budget the arithmetic is escalated.

Local errors and the inherited boundary error are then propagated to the
destination in two ways, and the smaller result is reported for each
coefficient.

- **Weighted.** The bound the checked interface uses for inherited errors: with
  weights `w_i = max(1, |boundary_i|)` and `I` the integral along the path of
  the weighted row-sum norm of `A`, every error grows by at most
  `sum_{n < orders} I^n / n!`, so a coefficient's error is at most
  `w_i * growth * (inherited + sum of local estimates)` plus the rounding of
  the last evaluation, with
  `inherited = max_i(boundary_error_i / w_i) + floor` and
  `floor = 10^-verified_digits`, as in the checked interface.
- **Componentwise.** An error of epsilon order `e` obeys
  `err_e' = A err_{e-1} + D_e`. With the lower order bounded at the end of a
  step, where its bound is largest,
  `bound_e(end) <= bound_e(start) + local_e + (integral of |A| over the step) bound_{e-1}(end)`,
  row by row through the sparse connection. The start values are
  `boundary_error_i + floor * w_i`, with the same floor as above.

The floor keeps a boundary's claimed digits, not its per-coefficient errors, as
the measure of what is known. A boundary that the kernel itself returned
carries complete per-coefficient estimates. Its `BoundaryAccuracy` records this
as `EvidenceKind::KernelEstimate` (`BoundaryAccuracy::evidence`,
`is_kernel_estimate`), a typed field that `transport_from` sets and that
exact-coordinate hits and exact reindexing keep; it is never read from the
free-text provenance, so a supplied boundary cannot claim it by its wording.
For such a source the floor is zero (`KernelRequest::errors_are_complete`).
Without this, every hop would add the floor `10^-verified_digits` of its source
to errors that are already complete, and long second hops failed. The
advertised verified digits still fall by up to two per hop, since two digits
are kept beyond what is advertised, down to the requested digits, where they
are held: four hops at 16 + 4 digits advertised 20, 18, 16 and 16 digits, while
the differences to a direct 16 + 20 transport stayed below `5e-3` of the
complete error estimates.

Evidence serialized before the kind existed (its serde default) is read as
supplied evidence and keeps the floor. A bank of one's own keeps the kind by
storing the `BoundaryAccuracy` itself, which implements serde's traits;
rebuilding it with `BoundaryAccuracy::supplied` gives supplied evidence, which
is always safe.

Both use the moduli of the connection series of each chart, with a geometric
remainder, as the integral of `|A|`. The weighted bound multiplies the worst
row of every epsilon order by the worst growth; on long paths it exceeds the
componentwise bound by many orders of magnitude. On the sixteen Higgs+jet
transports between the W and Z boundary records the weighted bound alone
supports 12 to 16 digits from 24-digit boundaries and the componentwise bound
19 to 20, while the results agree with the independent records to about
`10^-26`.

`KernelTransport::transport_errors` is the same estimate without the inherited
boundary error. The advertised verified digits keep two digits beyond the
estimate and never exceed the boundary's digits or what the arithmetic can
hold.

These are estimates in finite arithmetic, not interval proofs, as are the
comparison errors of the checked interface.

The returned `CachedBoundary` carries the provenance `single numerical pass of
the canonical kernel (kernel hop N from the origin); error estimated from
differential defect, Taylor tail and rounding, ...; origin: ...`, where the
origin is the provenance of the last evidence of another kind. A chain records
its length (`BoundaryAccuracy::kernel_hops`) and its origin instead of nesting
every intermediate provenance, so ten hops keep the length of the first up to
the hop number. A bank that receives such boundaries passes that provenance and
the accuracy cap on to whatever is transported from them.

## Scope and limits

- Canonical d-log systems only: `A` is `epsilon` times a sum of constant
  matrices and `dlog` of letters that are rational in the variables and
  registered square roots. Dense and rational systems use the existing routes.
- Straight real segments between exact real rational points. Prescribed
  contours, complex segments and singular end points are not supported; a
  prescribed identity is refused.
- The root germ cannot change on such a segment. A request for a different
  destination germ is refused.
- One source per call. Destinations in different directions do not share a
  chart, because the expansion is in the segment parameter.
- No trajectory checkpoints are returned; only the destination.

## Tests

`tests/canonical_kernel.rs` checks, each time against the kernel's own
reported error:

- an analytic logarithm series on both sheets of a root, in double-double and
  in MPFR arithmetic, over a path of about ten charts;
- a three-component system with an imaginary and a real root, a phase letter,
  a quadratic letter and noncommuting matrices against `evaluate_to`, on three
  root germs and at three accuracy requests;
- a system without roots at nine epsilon orders, where the first step
  proposals fail the local budget and are halved inside their chart;
- a destination `10^-8` from the zero of the letter `1000 - x - y`, which
  stays in double-double arithmetic at 16 + 8 digits only because root-free
  letters are evaluated exactly (before that change: `insufficient working
  precision (at least 2684 bits)`);
- the same approach with a letter that contains roots but is not of the shape
  `P + Q m`, where the rounding estimate exceeds a `10^-24` budget: the run is
  repeated in double-double arithmetic with a relaxed budget at 16 + 8 digits
  and escalated to MPFR at 24 + 3 digits;
- the same relaxed path from a boundary whose own 16 digits, propagated along
  the path, cannot give 16 digits: `Error::Accuracy` without an MPFR run, in
  less time than one MPFR transport of the path;
- a letter `1 - r`, `r^2 = x`, in a numerator and in a denominator, approached
  to `10^-12` of its zero: double-double arithmetic with the full budget at
  16 + 4 and 16 + 8 digits through the exact norm `1 - x` (with the norm path
  disabled the budget is relaxed);
- a destination `10^-10` from a square-root branch point at 16 + 4, 16 + 8 and
  20 + 6 digits, about 80 charts of orders up to 48 (before the scaled chart
  variable: `did not meet its local error budget after 8 halvings`);
- propagation of inherited boundary uncertainty and the two accuracy failures;
- a chain of two kernel transports against the direct one, and a checked
  transport that starts from a kernel boundary held in a bank;
- that a kernel source is inherited without the uniform floor and the same
  values with supplied evidence with it, also when the supplied provenance
  copies the kernel's wording, and that an exact-coordinate hit of a kernel
  boundary keeps its kind and hop count;
- a ten-hop chain that records its hop count and one origin with a provenance
  of constant length, and a kernel hop from a checked boundary that starts a
  new chain;
- rejection of singular segments and destinations, wrong germs, foreign
  boundaries and cancelled calls;
- bitwise equal results from concurrent and sequential calls on one flow;
- source selection in a shared bank with accuracy fallback.

`tests/gg_hg.rs` transports supplied Higgs+jet boundaries with the kernel and
compares with the original solver's end points and with an independent
boundary record. Its ignored test covers all sixteen records, their sixteen
partner paths, the checked interface on each record, a long nonplanar path
whose rounding exceeds a `10^-27` budget and is repeated in double-double
arithmetic with a relaxed budget, and the same path in MPFR arithmetic. Unit
tests in `src/algebraic/kernel.rs` cover the series arithmetic, the
double-double accumulation against MPFR, the exact segment tests, the exact
Taylor shift of root-free polynomials, and the exact norms and shape detection
of letter parts `P + Q m`.

Measured times are in [the Higgs+jet transport benchmark](gg-hg-transport-benchmark.md).
