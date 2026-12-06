# Single-pass transport of general algebraic systems

`algebraic::AlgebraicKernel` transports along straight segments, real or
[complex](complex-paths.md), in one numerical pass, for connections `dY = A Y` with
`A = sum_j epsilon^j A_j(x)` whose entries are rational in the variables and in
registered square roots. Unlike the [canonical kernel](canonical-kernel.md) it
needs no d-log form and no epsilon factorization: `A_0` may couple components,
as it does for elliptic sectors and for every basis that is not canonical. The
[limits](#scope-and-limits) tell which connections are too large for it.

The general route (`evaluate_to`, or pullback, preparation, compilation and
transport by hand) prepares every segment exactly. For a large system that
preparation takes most of the time, and it is repeated for every segment. The
kernel does the path-independent part once per system and only integer
arithmetic per segment. On a two-loop Higgs+jet system with 447 masters, 35
roots and elliptic sectors one transport between neighbouring boundary records
takes 0.3 to 0.6 s in double-double arithmetic, where the general route takes six
to ten minutes ([cost](#cost)).

The general route is unchanged and remains the route for results that must be
recomputed independently. The kernel is opt-in through new methods.

## Interfaces

```rust,ignore
// Once per system: the exact normal form of every entry.
let kernel = AlgebraicKernel::new(&system, orders, workers, &context)?;

// One transport; shared references only.
let request = KernelRequest::new(&source, &destination, Some(&germ),
    &coefficients, &errors, verified_digits);
let solution = kernel.transport(&request, &options, &context)?;
solution.coefficients;       // by epsilon order and component
solution.errors;             // one estimate per coefficient, boundary errors included
solution.transport_errors;   // the same without the boundary errors
solution.germ;               // sheet of every root at the destination
solution.diagnostics;        // charts, orders, precision, composition of the estimate

// The same along several straight segments.
let solution = kernel.transport_path(&request, &waypoints, &options, &context)?;
```

`KernelRequest`, `KernelSolution`, `KernelDiagnostics` and `FlowOptions` are
those of the canonical kernel, and are read in the same way; see
[its table](canonical-kernel.md#interfaces). `AlgebraicKernel` is immutable,
`Send` and `Sync`: any number of threads can share one.
`AlgebraicKernel::from_prepared` builds it from an exact preparation that is
already at hand (see [below](#one-preparation-for-the-general-route)), also one
that another process wrote to bytes
([algebraic-preparation.md](algebraic-preparation.md#keeping-a-connection-between-processes)):
the kernel then takes milliseconds instead of the preparation's seconds.

A flow holds its kernel and adds the checks and the evidence of a boundary
bank:

```rust,ignore
let flow = RustFlow::new_algebraic(system, &basis, &normalization, prescription, domain)?;
let result = flow.transport_from(&source, &destination, &germ, range, &options, &context)?;
let result = flow.evaluate_single_pass(&bank, &destination, &germ, range, &options, &context, &policy)?;
let kernel = flow.kernel(orders, workers, &context)?;   // built on first use, shared
```

`RustFlow<KinematicSystem>` has the same methods without a germ. The returned
boundaries carry `EvidenceKind::KernelEstimate` with the provenance `single
numerical pass of the algebraic kernel`, and everything that the canonical
kernel's documentation says about sources, exact-coordinate hits, caller
conditions, chains of kernel boundaries and `evaluate_single_pass` holds here
too: the two kernels share that code.

A flow keeps the kernel with the most epsilon orders that a call has needed. The
report of a call does not depend on the calls before it: a request for fewer orders
than a kernel holds gives, to the last bit, the values, errors and diagnostics of a
kernel with exactly as many. The construction of a kernel holds up only the calls
that need it, not those that a finished kernel serves. Other numbers of epsilon orders
than 1 to 1024 end in `Error::Limit`.

### As the engine of an application

An application that maps a system, a stored record, a target point and a number
of digits to a vector with errors needs little more than this:

```rust,ignore
/// Coefficients at the last point of `path` and the transport's own error of each.
fn transport(
    kernel: &AlgebraicKernel,
    germ: &RootGerm,                    // the physical sheet of every root
    start: &BTreeMap<Symbol, Atom>,     // exact: Atom::num of a Rational
    values: &[Vec<ComplexFloat>],       // values[epsilon order][component]
    record_digits: u32,                 // what the record is good for
    path: &[BTreeMap<Symbol, Atom>],    // waypoints, then the target
    digits: u32,
) -> Result<KernelSolution> {
    let errors: Vec<Vec<Float>> = /* zero, or the record's own */;
    let (target, waypoints) = path.split_last().expect("a target");
    let request = KernelRequest::new(start, target, Some(germ), values, &errors, record_digits);
    let options = FlowOptions {
        digits,
        guard_digits: if digits <= 16 { 4 } else { 10 },
        series_order: 120,
        ..FlowOptions::default()
    };
    kernel.transport_path(&request, waypoints, &options, &RunContext::default())
}
```

`solution.transport_errors` is the transport's own error, per coefficient, and can
be put on whatever scale the application uses, for example the largest
coefficient of every component; `solution.errors` adds the propagated errors of
the record. A variable that a path does not change costs little, so one kernel
of the full system also serves paths at a fixed mass ratio, and paths that
change the mass. The whole path is restricted and tested for singular points
before its first segment is transported. `max_steps` bounds the accepted and
rejected steps of the whole path, those of an arithmetic or a local budget that had
to be given up included: a budget that does not depend on the machine. It ends in
`Error::Limit`. The digits that the boundary claims limit those of the result once,
whatever the number of segments. Every chart is announced as `Progress::Step` and
checks the cancellation first. After construction a transport uses no symbolic
algebra, except to simplify coordinates that are not plain numbers and in the root
finder for zeros that binary64 cannot separate.

Zero errors together with `with_complete_errors(true)` declare the values exact;
then a numerical zero of `10^-130` among them is a number like any other, outside
the double-double domain, and the transport runs in multiprecision arithmetic.
With `record_digits` it lies below the record's error, and stays in double-double
arithmetic.

### Which accuracy to request

| Request | Arithmetic | Use |
| --- | --- | --- |
| `digits = 16`, `guard_digits = 4` | double-double | binary64 observables; errors typically `1e-20` to `1e-24` |
| `digits = 20`, `guard_digits = 6` | double-double, or multiprecision where rounding exceeds it | |
| `digits = 30`, `guard_digits = 10` | 188 bits | boundary records, strong cancellations downstream |
| up to `digits + guard_digits = 280` | fixed size up to 508 bits, then MPFR | references |

The reported errors are estimates for every coefficient, not for the request:
they are usually far below `10^-digits`. `series_order` should be at least two and a
half times `digits + guard_digits` (80 for 16 + 4 to 20 + 6, 120 for 30 + 10): a
smaller one shortens the steps.

## What is exact and what is numerical

`AlgebraicKernel::new` brings every entry to a normal form, once per system:

```text
entry = sum of  i^k * constant * (product of distinct roots) * numerator / product of factors
```

with rational constants, integer numerator polynomials and irreducible integer
factors that all entries share. Root powers are reduced with `r^2 = R`, root
sums in denominators are inverted exactly, complex denominators are made real,
and the dependence on epsilon is expanded exactly. The retained nonzero
conditions of the system ([algebraic.md](algebraic.md)) give the singular
polynomials. The conversions run on several threads when a licence permits.

Per segment `x(l) = x0 + l d`, with `x_v = (a_v + b_v l) / q` for integers `a_v`,
`b_v` and one common denominator `q`, every polynomial is restricted to the
segment parameter in integer arithmetic, without any gcd. Whether a singular
polynomial vanishes on the closed segment is decided exactly, as for the
canonical kernel; the zeros themselves only choose the steps. They are found in
binary64 arithmetic by Aberth's iteration after an exact shift to their mean,
with inclusion disks that prove that their distances from the segment are right
to `1e-7`, and by the multiprecision root finder where the disks are too large.

Chart centers and steps are dyadic, so the restricted polynomials are
Taylor-shifted exactly at every center and then rounded once. The series of an
entry is the product of its numerator's and its roots' series, divided by its
factors; every factor is normalized to one at the center, its zeros lie at
least four units away in the chart variable, and all series are real, with the
phase apart. Roots of real radicands cannot change their sheet on a segment
free of branch points; roots of complex radicands are followed by their
series, whose remainders must be small against the root, and the germ at the
destination is reported.

Everything else is numerical. The solution's Taylor coefficients satisfy
`(k + 1) Y_(e, k+1) = sum_(o <= e) sum_l A_(o, l) Y_(e - o, k - l)`, including
`o = 0`.

## Arithmetic

Requests with `digits + guard_digits + arithmetic_guard_digits <= 27` use
double-double arithmetic while every number stays in the
[double-double domain](canonical-kernel.md#double-double-domain), zero or a
modulus in `[2^-400, 2^400]`; the same domain, checked for the boundary, its
errors, the constants and entries of the connection, the radicands of complex
roots, the Taylor coefficients of the solution and its values at the end of
every chart. Where a number leaves it, the call is repeated in multiprecision
arithmetic, whose exponents have no limit. Products of roots carry their binary
exponent: only the complete ones have to lie in the domain.

Multiprecision numbers have a fixed size of 3 to 8 limbs of 64 bits, kept in
place; beyond 508 bits, and for boundary numbers with binary exponents above
`10^5`, they are MPFR numbers. The recurrence at a fixed size uses fixed-point
integers relative to the largest coefficient of every series, so that its sums
of products need no alignment and no rounding per term. The error estimate accounts for
their absolute errors too: they matter where a step is so much shorter than the unit of
its series that the terms that remain are far smaller than the largest coefficients, and
the chart is then expanded again in a shorter unit.

If rounding alone exceeds the local budget of a chart in double-double
arithmetic and a budget one digit above its rounding estimate leaves at least
one guard digit beyond `digits`, the run continues from that chart with the
relaxed budget, at most three times; otherwise it restarts in multiprecision
arithmetic.

If the estimate at the end misses the request although the inherited errors do not,
the path amplifies the local errors of its charts by more than the guard digits. The
run is then repeated with a local budget that is tightened by the missing digits, and
with more bits where rounding dominates, at most three times. `KernelDiagnostics`
reports the relaxations, the escalations, the bits and the digits of the budget.

## Steps and orders

A step covers at most a quarter of the distance `R` to the nearest singular
point. Its Taylor order is the smallest that reaches the local budget for that
ratio. Where the truncation of the first trial step misses the budget, the
order is raised as the decay of the last terms suggests, and only then is the
step halved.

Far from all singular points (`step / R` below `0.01`, or without any), and wherever a
step had to be shortened, the size of the connection sets the steps. The order
starts low. Where the truncation misses the budget, the decay of the last terms, taken
like that of an exponential, whose ratio falls like the inverse of the order, tells
the fewest halvings of the step that some order can serve, and that order; the chart
is expanded again in that unit. The truncation of an accepted step, and the growth of
errors in it, give the length of the next one, at most twice the last. Where the
truncation alone keeps it from being longer, the order rises, up to `ln(10)` times the
digits of the budget, at which a Taylor series costs least per length. Values and error
accounts that leave the binary64 range over a step that is long for a block of `A_0`
shorten it too.

The error bounds ask for shorter steps as well:

- a series that may leave out more of its entry than it holds does not represent the
  entry, as next to a pole whose order is far beyond the Taylor order. The order is
  doubled where terms of the numerators are missing, and the step is halved otherwise.
  Where the remainders of the series have no bound in the unit of a chart, the chart
  is expanded again, in half of that unit;
- the growth of errors within a step is bounded through moduli of Taylor
  coefficients, and errors that arise in a step as if they arose at its worst point.
  Both lose cancellations, by a factor that grows exponentially with the step. A
  bound may exceed the growth itself by `10^3`, and by `10^6` where it uses moduli
  alone; otherwise the step is shortened, by up to eight halvings at a time;
- a block of `A_0` whose entries cancel beyond the terms that the chart's order keeps
  raises the order, and beyond their digits it raises the precision;
- where the terms of a Taylor polynomial add up to more than `10^3` times its
  values, a budget that their rounding exceeds halves the step before it raises the
  precision.

There is no limit to the halvings but the binary64 range and `max_steps`, which counts
every trial step.

## Error estimate

The reported errors are bounds in exact arithmetic of what the series leave out, and
accounts of rounding, both evaluated in binary64 arithmetic. Nothing is extrapolated
from the terms of a series.

The local error of a chart has three parts, per coefficient.

1. **Truncation.** The defect of the Taylor polynomials `y_c` is
   `y_c' - A y_c`. It consists of the products `A_l y_k` with
   `l + k >= order` that the recurrence leaves out, and of what the connection's
   series leave out, times the solution. The first part is computed, degree by
   degree with the signs of the couplings, and summed over the degrees by
   moduli; what binary64 rounds in it is added. The second part is bounded through
   the operations that form the series (below). Both bounds hold over the whole step.
   At its end the complete defect is evaluated too, against the connection recomputed
   from its exact numerators: where that contradicts the second bound, it counts.
2. **Rounding** of the recurrence and the evaluation: the rounding unit times the
   sums of the moduli of all products and terms, and in fixed point the absolute errors
   of all coefficients and products on the scale of the largest ones.
3. **Entries.** The rounding of every entry's series, tracked through its
   products and divisions with the norms of the factors' inverses, times the
   solution's moduli. Entries whose terms cancel, such as `1/(r + w)` for two
   nearby roots, err by the rounding of their terms.

**Remainders of the series.** Let the norm of a function be the sum of the moduli of
its Taylor coefficients in the chart variable `m`. It bounds the function for
`|m| <= 1`, and the norm of a product is at most the product of the norms. Every series
of `N` coefficients is kept with a bound of the norm of what it leaves out, which is at
most `|m|^N` times that. Each operation has a remainder that is known:

- a polynomial leaves out its terms from the degree `N` on;
- the product of two polynomials leaves out products of their coefficients, which are
  added degree by degree with their signs; what the factors leave out counts with the
  norm of the other factor;
- the quotient `q` of `p` by a factor `F` with `F(0) = 1` satisfies `F q = p + m^N e`,
  where `e` consists of products of the coefficients of `F` with the last ones of `q`.
  It differs from `p / F` by `m^N e / F`, at most the product of two norms. The norm of
  `1 / F` is at most `norm(c) / (1 - norm(d))` for its first coefficients `c`, which
  satisfy `F c = 1 + m^k d`;
- the square root `s` of `F` satisfies `s^2 = F + m^N e`. The difference `t` to the
  exact root solves `t (2 s + t) = -m^N e`, and its norm is at most the smaller zero of
  `x = norm(1 / s) (norm(e) + x^2) / 2`, because it grows continuously with the radius
  of the disk. The same holds for a complex radicand.

For the powers `1 / (R - x)^p` these bounds are the remainders themselves, for any order
`p`. No test of the defect at points of a step and no extrapolation of the last
coefficients can replace them. Entries of a general connection can vanish at the points
and to a high order at the center, such as `1000 x^20 (x - 1)(2x - 1)` on `[0, 1]`. They
can vanish at the end of a step while their coefficients vanish just below the Taylor
order and not above it, such as `x^2 (1 - x)/(1 - (2x/9)^8)`. And the coefficients of
`(x - 1)/(4 - x)^500` grow up to the order 166, while it vanishes at `x = 1`: from the
first 43 of them and from the defect at the end of the step from 0 to 1, the error of
its integral looks `10^19` times smaller than it is.

An error obeys `e' = A e + defect`. Local errors and the errors of the boundary
are carried to the destination by the connection's own propagators, in two
ways; the smaller bound is reported for every coefficient.

**Componentwise.** In the order of the dependencies, epsilon order by epsilon
order and along the strongly connected blocks of `A_0`. Couplings to earlier
blocks and lower epsilon orders are sources, bounded through the integrals of
their moduli over a step. This keeps the nilpotent structure of an epsilon-form
connection exactly: without `A_0` it is the componentwise bound of the canonical
kernel. Inside a block the error grows:

- a block of one component by the exponential of the integral of the real part
  of its diagonal entry (Gronwall's inequality);
- a larger block by its propagator `U(m, s)`, computed with its signs together with
  its inverse. Gronwall's inequality for the moduli of the entries loses their
  cancellations: for an elliptic block at the scale of a light mass, with entries of
  `10^3`, whose solutions vary slowly, it gives a bound like `exp(1000)`. It is used
  only where it is moderate, or where a block is very large.

The computed polynomials `U_c(m)` and `V_c(s)` of a propagator and of its inverse
are not trusted: with the defect `d = U_c' - A U_c`, bounded by the sums of the
moduli of the products left out (of all coefficients of the chart's `A`, also those
beyond the Taylor order of `U_c`), the rounding and the uncertainty of the
entries, and with `r(s) = U_c(s) V_c(s) - 1`, the exact propagator satisfies
`U(m, s) (1 + r(s)) = U_c(m) V_c(s) - int_s^m U(m, t) d(t) V_c(s) dt`, so
`|U| <= P (1 - G)^-1` entry by entry, with the sums of moduli `P` of the computed
product and `G = R + D W` from the bounds of `r`, `d` and `V_c`. A norm of `G` above
one quarter rejects the propagator, and its largest part tells whether the order of
the propagator, its arithmetic, the order of the chart or its precision is too low.
Entries of the size `k` that cancel to one need about `k^3` roundings to be small:
the arithmetic is the first of binary64, double-double, 252 and 508 bits that gives
the propagator to `10^-2 / k^2`. Errors that entered a block in different charts are
kept apart with the products of the later propagators; the errors of those products
enter as new errors. The moduli that are taken where an error arises and at the end
of the path may each cost a factor `k`, which a tighter local budget makes up for.

**Signed.** The componentwise bounds take moduli at every coupling between blocks
and epsilon orders and at the end of every chart. Near a collinear surface the
cancellations that they lose cost seven orders of magnitude on the two-loop
system. The propagator of the whole connection over one chart is therefore
computed too, in binary64 arithmetic. It is sparse: a row couples only to the
columns that it depends on, and the epsilon orders only through their
difference. A few Taylor orders suffice; the error of the result is bounded by
the componentwise propagation of its defect (the products left out, rounding,
and the uncertainty of the entries) and enters, applied to the bound of the
errors it acts on, as a new error of the chart. The errors of a chart then
reach the end of the path through the signed product of the later propagators,
and moduli are taken once.

A worst case shows what this buys. An error of `10^-24` of the boundary at the
two-loop top corner (129 GeV, next to the soft and collinear limits), carried
over 11 charts in the angle, changes the result by `4.3e-15` (largest coefficient);
the bound is `1.4e-13`, and `3.9e-8` without the signed propagators.

Both bounds include what the entries' series leave out and what they round. They are
evaluated in finite arithmetic, and the rounding of the recurrence is an estimate: they
are not interval proofs.

The [binary64 accounts](canonical-kernel.md#binary64-accounts) are those of the
canonical kernel: a positive error never becomes zero below the binary64 range,
and a nonfinite account is an error, never a result. A solution beyond the binary64
range ends in `Error::Numerical`, and propagated bounds beyond it in `Error::Accuracy`.
Growth factors are not below `2.2e-308` either: where a path diminishes an error further
and then amplifies it, its bound is too large, and the call may end in `Error::Accuracy`.

## One preparation for the general route

`AlgebraicKinematicSystem::prepare_connection(order, workers, context)` computes
the same exact normal form as a `PreparedAlgebraicConnection`, and its
`prepare_segment(parameter, start, end, order, context)` gives the
`PreparedAlgebraicSystem` of one straight segment, which compiles and transports
as before ([algebraic-preparation.md](algebraic-preparation.md)). It replaces
the pullback and the preparation of that segment. On the two-loop system these
take four to eight minutes per segment; `prepare_connection` takes 10 s once on
eight threads, and `prepare_segment` 3 to 5 s. The compiled system solves its
exact pole factors with two, four and eight times the working precision when the
roots do not converge: the two-loop system at the bottom mass then compiles at 40
digits, where it used to need 70. Factors that depend on the numerical value of a
parameter are known to its precision only, and are not tried again.

## Cost

The numbers below are from one thread of a busy host (two AMD EPYC 9754, a load of
240 to 480 on 384 hardware threads), the best of the repetitions; the
[report](../reports/performance/2026-11-30-algebraic-kernel/README.md) keeps all
records. The system is that of the two-loop QCD amplitudes for Higgs plus jet with
a massive quark loop (arXiv:2206.10490): 447 masters in three variables, 35 roots,
41,633 entries, 15,274 nonzero positions over six epsilon orders, twelve elliptic
blocks in `A_0`.

**Once per system.** `AlgebraicKernel::new` takes 44 s on one thread, 15 s on four
and 8 s on sixteen, with a peak of 0.4 GB. Transports raise the peak to 0.43 GB.

**Per segment**, with the profiles `16:4`, `20:6` and `30:10:120` of
`examples/algebraic_kernel_benchmark.rs` (digits, guard digits and, for the last one,
`series_order` 120: with the default of 80 the segments of several charts take up to
twice as many at 30 + 10).

| Segment | Charts | 16 + 4 | 20 + 6 | 30 + 10 | General route |
| --- | ---: | ---: | ---: | ---: | --- |
| top, 999 to 1002 GeV | 1 | 0.36 s | 0.41 s | 0.96 s | 411 s; 71 s prepared |
| top, next angle at 999 GeV | 3 | 0.90 s | 1.3 s | 6.1 s | 318 s prepared |
| top, 999 to 1002 GeV, collinear edge `z = 0.005` | 1 | 0.40 s | 0.46 s | 1.1 s | 611 s prepared |
| top, 342 to 345 GeV, below the threshold | 5 | 2.6 s | 2.6 s | 11 s | 505 s prepared |
| top, 348 to 351 GeV, above it | 5 | 2.2 s | 2.5 s | 12 s | 447 s prepared |
| top, 129 to 132 GeV, corner `z = 0.995` | 5 | 2.2 s | 8.9 s | 13 s | fails after 57 min |
| top, next angle in that corner | 11 | 5.3 s | 21 s | 30 s | |
| bottom, 999 to 1002 GeV | 1 | 0.33 s | 0.43 s | 0.80 s | 379 s; 76 s prepared |
| bottom, next angle at 999 GeV | 3 | 0.93 s | 1.1 s | 5.2 s | |
| bottom, 129 to 132 GeV, corner | 15 | 6.0 s | 24 s | 32 s | 1500 s prepared |
| bottom, 30069 to 30099 GeV, collinear edge | 1 | 0.46 s | 0.68 s | 0.76 s | 74 s prepared |
| top, 450 to 450.1 GeV, `z` from 0.005 to 0.0052 | 1 | 0.43 s | 0.62 s | 1.5 s | 4145 s; 3771 s prepared |
| top, 9099 to 9009.1 GeV, `z` from 0.005 to 0.0052 | 1 | 0.59 s | 0.86 s | 2.3 s | fails after 2 h |
| bottom, the same | 1 | 0.69 s | 1.1 s | 1.3 s | 398 s |
| top, eight segments to points next to a record or between records | 1 to 2 | 0.42 to 1.0 s | 0.41 to 1.7 s | 0.79 to 4.5 s | 360 to 590 s |
| top, 252 to 250.5 GeV and half an angular step | 7 | 3.2 s | 3.8 s | 15 s | 637 s |
| top, 3399 to 3504 GeV and a part of an angular step | 5 | 2.3 s | 2.5 s | 10 s | 1104 s |
| top, 990 GeV to 1 TeV, `z` from 0.005 to 0.001 | 8 | 4.2 s | 4.7 s | 24 s | no result after 2 h |
| top, 129 GeV to 127 GeV and `z = 0.3` | 14 | 6.6 s | 7.6 s | 39 s | no result after 2 h |
| top, 30 TeV to 40 TeV and `z = 0.3` | 13 | 7.6 s | 9.6 s | 36 s | no result after 2 h |
| top, 1011 GeV to 1 TeV and another mass ratio | 1 | 0.99 s | 1.3 s | 2.8 s | 900 s |

`16 + 4` means `digits + guard_digits`. "Prepared" is the general route from
`prepare_segment`, at 30 + 10 digits (top) and 40 + 30 (bottom): 3 to 4 s for the
segment, 8 to 12 s to compile it, the rest the series. The other times of the
general route include the pullback and the exact preparation of the segment; an
application of this crate with the same system measured them (21 bulk
transports between 360 and 637 s, 506 s on average).

The same application's comparison of 32 phase-space points (48 two-loop and 48
one-loop transports) took 27 s on eight threads with the kernel at 30 + 10 digits,
its construction included, and 17 s at 16 + 4; with the general route 1 h 56 min on
sixteen threads, without a result for one of the points. 26,226 amplitude
coefficients of both runs agree to `1.2e-13` of their form factor's scale, in
binary64.

**Where the time goes.** The restriction of a million integer terms takes 0.20 to
0.25 s of a segment, and 0.07 s where only the angle changes. A chart costs 0.15 to
0.45 s in double-double arithmetic, shared between the series of the entries, the
recurrence, and the error bounds (defect, signed propagators); in fixed-size
multiprecision arithmetic 0.4 to 2.5 s, two thirds of it in the recurrence. The
number of charts is that of steps of a quarter of the distance to the nearest
singular point: it grows with the logarithm of that distance, as in the corners,
and not with the accuracy.

**Smaller systems.** The one-loop system of the same amplitudes (14 masters):
0.7 to 1.8 ms per segment in the bulk and 5 to 19 ms around thresholds and in the
corners at 16 + 4 digits; the general route 0.3 to 0.7 and 2.0 to 4.7 s at 20 + 15 from
`prepare_segment`. An elliptic sector of the two-loop system with 42 masters: 6 to 8 ms
and 30 to 106 ms, against 3 to 4 and 10 to 42 s. The three-loop banana with unequal masses
(15 masters, a coupled block of eleven): 0.03 to 0.3 s between its thresholds, against
15 to 89 s for the transport of its compiled lines.

**Several points from one preparation.** The kernel and
`PreparedAlgebraicConnection` hold the same exact data. For a single segment at
accuracies that must be recomputed independently, `prepare_connection` with
`prepare_segment` and the general route costs about 85 to 90 s for the bulk
segments above, where the general route alone costs 280 to 410 s.

## Scope and limits

- Straight segments between exact real or Gaussian rational points. Complex
  segments, paths that cross real singular loci on the side of a `+i0`
  prescription (`plan_path`, `transport_prescribed`) and complex parameters are
  described in [complex-paths.md](complex-paths.md). Singular end points are not
  supported.
- Entries rational in the variables, registered square roots and epsilon, with
  rational or Gaussian rational coefficients, regular in epsilon at zero. Exponents
  beyond 16383 in an entry or a radicand, and degrees beyond 65535 of what is formed
  from them (norms, powers of radicands, the expansion in epsilon), end in
  `Error::Limit`.
- Both ends and the whole segment must avoid every zero of a retained
  denominator, of a root's norm and of a radicand, on every sheet, also where
  one sheet or one epsilon order is regular there.
- One source per call. Destinations in different directions do not share a
  chart.
- `digits + guard_digits` is at most 280: the error accounts are binary64.
- The number of charts grows like the logarithm of the distance from a singular
  point: a destination at relative distance `10^-n` from one takes about `8 n`
  charts. A distance below the binary64 range is an error.
- Poles of high order shorten the steps once their order exceeds about three times the
  Taylor order: with a pole of order 500 or 800, four units from a segment of length
  one, a transport takes about 6 or 11 charts at 16 + 4 digits. A factor of high degree
  whose zeros cluster does the same, since the norm of its inverse is bounded in binary64
  arithmetic.
- Far from all singular points the number of charts grows with the size of the
  connection. Solutions that turn by `k` radians take about `k / 3.6` charts, and
  those that grow or decay like `exp(k x)` about `k / 6` and `k / 18`, at 16 + 4 to
  30 + 10 digits. Where `max_steps` does not suffice, the call ends in `Error::Limit`.
- The entries of a strongly connected block of `A_0` may be of the size `k` and cancel
  to solutions that vary slowly. The tests reach every requested accuracy for blocks
  of two components with `k` up to `10^12`, with up to 508 bits and local budgets of up
  to 54 digits, and most with `k = 10^16`. Beyond, the call ends in `Error::Accuracy`,
  `Error::InsufficientPrecision` or `Error::Limit` where the estimate or the arithmetic
  does not suffice.
- The kernel's memory is that of the exact normal form, 0.4 GB for the two-loop
  system; a transport adds little.
- Very large strongly connected blocks of `A_0` (more than about a hundred
  components) use Gronwall's bound, and a system in which the dependency lists of
  all rows, counted with those of their columns, have more than about twelve
  million entries has no signed propagators: their error estimates may be too large
  to be useful.

## Tests

Every kernel result in `tests/algebraic_kernel.rs` and
`tests/algebraic_kernel_edges.rs` is compared with an exact solution, with the
general route or with another arithmetic, and the difference must lie within
the error that the kernel itself reports.

`tests/algebraic_kernel.rs`:

- powers and logarithms, complete elliptic integrals with an integral over them,
  an irregular singular point, entire solutions, roots on both sheets, imaginary
  roots and Gaussian radicands, in double-double and multiprecision arithmetic;
- errors that grow where the solution vanishes, in a scalar and in a block whose
  entries of `10^3` cancel;
- a randomized test: gauge transforms, with rational and algebraic entries, of
  diagonal systems with known solutions, which couple all components at `A_0`;
  real and Gaussian radicands that turn around the origin, both sheets, three
  accuracy requests, and boundaries moved by exactly their claimed errors. Forty
  cases by default; `RUSTFLOW_ALGEBRAIC_CASES` sets more. In 2,500 cases 7,298
  transports completed, 42 of them with a root on another sheet at the end, all
  within their reported errors (the largest ratio of the true to the reported
  error is 0.999999, for moved boundaries), and 1,256 paths were refused at a
  singular point;
- the one-loop Higgs+jet system and an elliptic two-loop sector of
  [`fixtures/qcd-hj`](../fixtures/qcd-hj/README.md) against the general route to 28
  digits and against stored grid records, in the bulk, in the energy and in the
  angle, on both sides of a threshold, at the collinear edge and in the soft and
  collinear corner, for both loop masses; an ignored test compares the elliptic
  sector with the general route on all of these segments, and another one the
  complete two-loop system with its records;
- `prepare_segment` against the prepared pullback: the same entries on every
  sheet, the same poles and the same transport;
- the canonical Higgs+jet systems of `fixtures/gg-hg`, given as plain algebraic
  entries, against the canonical kernel: differences within the sum of the two
  transport errors, at recorded and distant destinations;
- the three-loop banana with unequal masses, 15 masters with a coupled block of
  eleven, against the general transport of its compiled lines, between its
  thresholds (ten segments in an ignored test, one by default);
- kernels that hold more epsilon orders than a request, with other couplings, poles,
  roots and powers in the higher orders, and the fixtures: the same values, errors and
  diagnostics to the last bit;
- flows: evidence, hops, exact hits, banks with fallback, conditions of the
  caller, foreign boundaries, wrong germs, singular paths and end points,
  cancellation, more epsilon orders, reports that are the same before and after other
  calls, removable poles and poles on another sheet (refused exactly where
  `evaluate_to` refuses them), concurrent calls bitwise equal to sequential ones;
- boundaries from `10^-300` to `10^300` with constants from `10^-330` to `10^300`:
  every completed transport within its reported errors, double-double arithmetic
  only inside its domain; malformed requests.

`tests/algebraic_kernel_edges.rs` holds reproducers of the assumptions that an error
estimate could make:

- a connection that vanishes to a high order at the center and at the points at
  which the defect is tested (before the bound over the whole step: `2.6e-14` true
  against `1.7e-22` reported), and 428 lacunary ones that vanish at the end of the
  step, quotients and real and complex square roots (before the entries' own tails
  counted: `9.9e-25` true against `8.7e-29` reported at 12 + 4 digits);
- entries with poles of order 100 to 800 that vanish at the end of a step, or whose
  Taylor remainder vanishes there, scaled so that the first coefficients promise the
  accuracy (before the remainders were bounded: errors up to `2e70` times the reported
  ones): 168 transports in double-double, fixed-size and MPFR arithmetic, with a largest
  ratio of the true to the reported error of 0.025. Such poles also in blocks of `A_0`,
  under real and complex square roots, as complex pairs and for inherited errors alone,
  and a factor of degree 101;
- entries that fall by a hundred orders of magnitude along the segment, with Taylor
  coefficients of up to `10^30` times their values (before the absolute errors of the
  fixed-point recurrence were accounted for: `1.2e-15` true against `2.7e-24` reported at
  8 + 4 digits);
- blocks of `A_0` whose entries vanish to a high order at the center, whose propagators
  need fewer Taylor orders than that (before all coefficients of the entries belonged to
  their defects: an inherited error `1.4e6` times the reported one);
- random rational connections whose entries hide behind powers of `x` and `1 - x`,
  poles of several orders and lacunary denominators, against transports with
  60 digits: forty cases by default; in 3,000 cases all 15,000 transports completed
  with a largest ratio of the true to the reported error of 0.12;
- the same with poles and zeros of orders up to 400, and with boundary errors of single
  coefficients, which only the connection carries to the others: twelve cases by
  default; in 1,500 cases all 7,500 transports completed with a largest ratio of 0.13,
  and the 1,500 with a boundary error cover the solution that starts from it;
- solutions that vary faster than the singular points tell: rotations by up to 400
  radians, exponentials of -300 to 250 and of `x^4`, each with its digits and a bounded
  number of charts; connections that are too large for `max_steps` and solutions
  beyond the binary64 range, with the errors that say so; local budgets that follow the
  amplification of a path;
- random connections without singular points, `Y = T(x) exp((D + epsilon C) x) c` with
  rates and rotations of up to 120 that polynomial matrices `T` of determinant one and
  entries of up to thousands mix: forty cases by default; in 3,000 cases 11,988 of
  12,000 transports completed with a largest ratio of 0.083, and 12 were refused;
- blocks whose entries of `10` to `10^80` cancel, and a block whose components differ in
  size by `10^47`;
- chains of 17 integrals, at one and at successive epsilon orders, whose last
  component inherits the error of the first (before propagator errors were
  bounded: no error beyond the propagator's order);
- complex zeros down to `10^-35` from the segment, zeros `10^-60` beyond its end,
  lines tangent to a singular surface, and distances below the binary64 range,
  which are errors;
- entries of nearby roots that cancel by up to 30 digits;
- complex roots turning around the origin, products of them, radicands `10^-1100`
  from the negative real axis on either side, dependent roots and roots of
  squares, constant radicands, and products of twelve complex roots whose partial
  products leave the binary64 range;
- coordinates of `10^400`, segments of length `10^-2000`, compensating constants of
  `10^700`, and components of one block that differ by `10^100`;
- boundary errors down to `10^-5000`, errors that one segment diminishes by `exp(-800)`
  and the next amplifies, in a component and in a block, precisions up to 190 digits,
  rational dependence on epsilon, paths of several segments there and back, the step
  budget of all their segments and of arithmetics that a call gives up, and their digits;
- degrees that the exact polynomials do not represent: they are refused;
- forty and more charts in a block: the bounds stay within a factor of 200 of the
  largest change by a perturbation, where moduli would grow without limit.

Unit tests compare the double-double and the fixed-size arithmetic, their series
operations and recurrences with MPFR numbers, the bounds of the remainders of products,
quotients and square roots with longer series, the signed propagators entry by
entry with exact ones (within their own error bounds, also over a step whose powers lie
below the binary64 range), the bounds of blocks with their closed forms (for cancelling
entries of up to `10^16`), the binary64 zeros with exact ones, the normal form with the
general pullback, and the kernels that a flow shares while others are built.

On the complete two-loop system the kernel agrees with the general route to 41 to
71 digits on nine segments of both masses, among them the collinear edge at
450 GeV, as far as the general route's own accuracy goes. On 42 segments,
double-double results differ from 316-bit transports by at most `0.039` of their
reported errors at every coefficient, and 188-bit ones by at most `0.13`.
Random errors of `10^-24` of the boundary change the result by at most `0.93` of their
propagated bound; on the scale of every component, the bound of the component
that changes most is 1.9 to 5.4 times the largest change, for growth factors
between `10^2` and `10^11`.
