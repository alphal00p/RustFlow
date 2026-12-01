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
exact path admission (measured in the second review round; the selection code
is unchanged since, see the
[benchmark](gg-hg-transport-benchmark.md#source-selection-of-evaluate_single_pass)).
Sources whose coordinates are not real are skipped, not attempted.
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
relative distance `10^-8` of a collinear surface (both families) and of the
soft point (planar family), down to `10^-6` of the soft point for the nonplanar
family, and from a kernel boundary at `10^-4` down to `10^-14` of a collinear
surface. This is the tested range of that statement; nearer destinations were
not measured. The nonplanar soft destination at `10^-8`, 176 units from its
source, fails with `Error::Accuracy` in double-double time: the inherited error
of the 24-digit source no longer supports 16 digits there, and in general
destinations in the soft region that a far source cannot support fail that way. Guard 8 gives about 15 percent slower transports and
smaller estimates (see
[the benchmark](gg-hg-transport-benchmark.md#monte-carlo-scenarios)). More
guard digits buy margin for long paths, not accuracy: the requested `digits`
are checked either way.

## What is exact and what is numerical

`CanonicalKernel::new` extracts once per system, as exact Gaussian rationals:

- every letter with a nonzero matrix, as numerator and denominator polynomials
  in the variables and the root generators, up to a constant factor, which
  `dlog` does not see (an integer constant denominator is not stored);
- every radicand exactly, as numerator and denominator polynomials in the
  variables. A radicand's constant factor changes its root, so a denominator
  that is constant in the variables, such as the 4 of `x + 1/4 = (4x + 1)/4`
  or a Gaussian constant, divides the numerator's coefficients instead of
  being dropped;
- the nonzero positions of `sum_a M_a` with their letters and constants;
- the distinct irreducible factors of the system's retained nonzero conditions.
  Their zeros contain every singular point of the connection on any sheet.

Per transport, exactly computed are the two end points, every chart center (a
rational value of the segment parameter with a short binary expansion), the
restriction of each singular polynomial to the segment, and the decision
whether a zero lies on the closed segment. The ends are tested by evaluation.
The interior is decided in closed form for real restrictions of degree one and
two (the rational zero; the discriminant, the end values and the vertex), and
otherwise by Descartes' rule of signs on `(0, 1)` after one exact Taylor
shift, with Sturm's theorem on the square-free common divisor of the real and
imaginary parts when that rule leaves two or more candidates. A zero on the
segment, a singular end point or a segment inside a singular surface is
rejected. The zeros choose the steps, and a lower bound of the distance of the
nearest one bounds the tails of the letters that are polynomials along the
segment ([below](#tails-of-the-letters)). The zeros of linear restrictions,
real or complex, and the double zero of a real quadratic are exact Gaussian
rationals. Other quadratic zeros come from the exact discriminant, rounded
once, and a multiprecision formula without cancellation (a discriminant
recomputed from rounded coefficients cancels for complex zeros next to the
segment), and higher degrees from the checked MPFR root finder that compiled
systems use, applied to the exact square-free part when the restriction has
repeated zeros that the root finder refuses (a line tangent to a singular
surface). Where an approximation lies within `2^-20 max(1, |z|)` of the
segment, every zero of its polynomial lies within an inclusion radius of one
of the approximations `z_i`: `n |W_i|` for the degree `n` and the Weierstrass
corrections `W_i = p(z_i) / (a_n prod_{j != i} (z_i - z_j))`, evaluated with
64 bits more than the approximations and bounded with the a priori bounds of
their rounding. Where a radius exceeds `2^-30` of the distance of its
approximation from the segment, the zeros are computed again at twice the
precision, up to 2048 bits. The others keep their binary64 distance, which
never falls below the binary64 resolution. Because both ends are tested exactly
against every singular polynomial, the exact domain test of the destination is
not repeated when the identity carries no caller-supplied conditions.
Caller-supplied conditions are unknown to the kernel: `transport_from` tests
them along the whole straight path, and the full `CachedBoundary::validate`
runs on the result.

The sheets of the registered roots are defined at the two ends of the segment:
the request's germ names the sheet of every root at the source, and the
returned germ the sheet that the continued root reaches at the destination.
Both are decided from the exact Gaussian rational value of each radicand at
that end (a radicand with a denominator is divided exactly), rounded once: the
root takes its magnitude from the rounded value and its sheet from the exact
signs. The principal root jumps across the negative real axis (it is
`+i sqrt|r^2|` on the axis), and a rounded value, or a quotient formed in the
working arithmetic, can lie on its other side: `-1 - i/2^1080` rounds to `-1`
in double-double arithmetic, and the division of two complex polynomials whose
exact quotient is negative real leaves an imaginary part of either sign.
Between the ends no sheet is decided: at each chart center the kernel takes, of
the two roots of the rounded radicand, the one nearest to the continued root, a
pair that depends continuously on the radicand on both sides of the axis.

The source need not come from a bank, so `transport_from` checks it as a bank
would before either path reads it: its accuracy record and dimensions, and for
every coefficient of the requested orders the stored precision (at least the
declared working bits) and the claimed accuracy (error at most
`10^-verified_digits max(1, |c|)`). The accuracy comparison is decided in
binary64 where both sides differ by more than `2^-40` relative and in
multiprecision otherwise, which gives the multiprecision decision every time.
For a Higgs+jet source of five epsilon orders (240 or 305 coefficients) the
check takes 12 to 15 microseconds at 107 to 282 bits, 0.2 to 0.3 percent of a
median transport of the bank scenario. The check of every exported boundary,
which `transport_from` already ran, now takes the same binary64 decision
instead of the multiprecision comparison alone (68 to 133 microseconds), so
the net effect is a saving of about 45 to 55 microseconds per transport: paired
per transport, the bank scenario ran at a median ratio of 0.986 after / before
(quartiles 0.967 and 1.001), cost-neutral or slightly faster
([benchmark](gg-hg-transport-benchmark.md#third-follow-up-source-validation-on-the-kernel-path)).
An exact-coordinate hit returns the source without a kernel run, after the
exact domain test of the point (a source on a singular point or a branch point
is refused, as the kernel path refuses it).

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
Symbolica's 106-bit `DoubleFloat` while every number stays in the
[double-double domain](#double-double-domain), zero or a modulus in
`[2^-400, 2^400]`. The convolutions of the recurrence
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
them: a multiprecision run propagates the same inherited error and differs only
through its partition into charts, so its `Error::Accuracy` is returned at once
and says so. That share is the smaller of the weighted and the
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

Let `R` be a lower bound of the distance from the chart center to the nearest
singular point in the segment parameter: the distance from each zero or
approximation less its inclusion radius (see above). The distance is computed
in binary64, accurate to `1e-6`, and where that falls below `2^-30`
(relative), as for a zero within rounding of an end of the segment or next to
the real line, exactly from the exact center and the exact zero or
approximation, and rounded down (with the zero `1 + 9 2^-259` rounded to 256
bits, the distance from `1 - 2^-256` was 24 instead of 17 units of `2^-259`).
A step covers at most `R / 4`. Its Taylor order is the smallest that reaches
the local budget for the ratio `step / R`, at least 8 and at most
`series_order`; a small `series_order` shortens the step instead. A rejected
step is halved inside the same chart, up to eight times. A distance `R` or a
step below the binary64 normal range (`2.2e-308`) is `Error::Numerical`: the
step control cannot resolve it. Steps are rounded to 24 significant bits with
an exact power of two as unit, down to that range. A path that passes `10^-k`
from a zero takes about `8 k` charts on each side of it (steps of `R / 4`),
more where a small `series_order` shortens them, and zeros closer to the
segment than about `2^-2000` of their size are resolved only to their
inclusion radius at 2048 bits, so that a chart center may reach it; the
transport then fails cleanly. A letter is stored with its integer constant
denominator dropped, and a stored letter value outside the binary64 range at a
chart center (for example `(x + 10^-103)^3`, stored as `(10^103 x + 1)^3`,
near `x = 1`) is refused in either arithmetic (`Error::Numerical`: the value
lies outside the binary64 range of the error accounts). A letter value that is
exactly zero in the working arithmetic has cancelled, since the exact segment
decision excludes every letter zero from the segment: the run is repeated with
more precision.

Every series of a chart is expanded in `m = (l - center) / h`, where `h` is the
first proposed step of that chart, so the step ends at `m = 1`, or after
halvings at `m` at most `1/2`, `1/4`, ... (a halved step is rounded down to
24 significant bits). The Taylor coefficients then decrease like
`(h / R)^k <= 4^-k` instead of growing like `R^-k`, and no error account
overflows binary64 however close the destination lies to a singular surface.
A non-finite value or error account is a hard `Error::Numerical`; it is never
mistaken for insufficient precision.

A chart whose first proposed step misses its budget while a letter part that
is a polynomial along the segment has a higher degree than the order is
expanded once more, to that degree (at most `series_order`). The remainder of
that part's tail (see [tails of the letters](#tails-of-the-letters)) then
holds only products of its coefficients with those of its logarithmic
derivative, which a nearly constant letter of high degree keeps small where
halving the step would not. Letters of the Higgs+jet systems have degree three
or less on a segment, below the smallest order, eight.

## Error estimate

For the Taylor polynomial `P` of one chart, `D = P' - A P` is its differential
defect. The error `e = P - Y` of that chart solves `e' = A e + D` with
`e(center) = 0`, so it is determined by `D` and the growth of the connection.
For each step the kernel forms, per coefficient:

1. **Truncation over the whole step.** Every term of `D` has a degree of at
   least the series order `K` in the chart variable: `D` consists of the
   products `a_l y_k`, `l < K <= l + k`, of connection and solution
   coefficients that the recurrence leaves out, and of the tails of the
   connection entries beyond `K` times `P`. Both are bounded on the whole step
   by moduli, and the integral of `|D|` over the step by `step / (K + 1)` times
   that bound (with `step` in the chart variable): the left-out products of a
   row by `sum_l |a_l| step^l sum_{k >= K - l} |y_k| step^k` over its entries,
   and the tail of an entry by the moduli of its letters' constants times the
   bounds of the letters' tails ([below](#tails-of-the-letters)), times
   `sum_k |y_k| step^k`. The leading epsilon order is constant along the path
   and leaves no products out.
2. **Defect.** `step * max(|D(end)|, |D(middle)|)`, where `A` at the end and the
   middle of the step is recomputed from the exact letters at those exact
   points, independently of the chart's series. For a polynomial whose stored
   coefficients satisfy the recurrence this overestimates the integrated defect
   by about the Taylor order. It is kept as a further check of 1: it sees the
   letters exactly, but only at two points, where a connection can vanish to
   high order (see [tests](#tests)).
3. **Tail.** A geometric estimate of the neglected terms: the largest of the
   last six terms `|c_k| step^k`, carried to the truncation order `K` with the
   ratio `step / R` (one factor at a time where a power of the ratio would leave
   the binary64 range), continued as a geometric series in `step / R` and
   doubled.
   The solution is analytic inside the disk of radius `R`, so its coefficients
   fall like `R^-k` up to slowly varying factors. The estimate assumes that
   the singularities on the circle `|z| = R` are poles, logarithms or algebraic
   branch points, as they are for a canonical d-log system, and that order `K`
   is high enough for that asymptotic behaviour; the factor two covers the
   slowly varying factors, not arbitrary growth. Taking six terms keeps the
   estimate for even or odd series, whose every other term vanishes. It is
   kept as a further check of 1.
4. **Rounding.** The rounding unit times the magnitude of the terms of the
   defect evaluation and of the polynomial evaluation, plus the letters'
   rounding at the chart center propagated through the connection (see
   [binary64 accounts](#binary64-accounts) for how these products are formed).
   A letter part's rounding is the cancellation of the terms of its value times
   the size of its logarithmic derivative, and at least four plain operations
   (`2^-104` in double-double, `2^(1 - bits)` in MPFR) times the sum of the
   moduli of the terms of all its other Taylor coefficients over the value. The
   second covers derivative terms that cancel where those of the value do not,
   down to a computed derivative of zero (`10^b x - 10^b y + 5 + r` along
   `x = l / 3`, `y = l / 3 (1 + 10^-b)`). The defect cannot see such a loss,
   because the ends and the middles of the steps share the rounded direction.
   Products are expanded there without cancellation, and roots count with the
   sizes of their radicands' terms. Every term counts with its number of
   factors, coordinates and roots (at least one): the rounding of each factor
   moves the term by one unit, so `x^P - y^P`, zero in the working arithmetic
   where `x` and `y` round to the same number, errs by up to `P` units of its
   terms in its value and `P - 1` more in its derivative coefficients.

The largest of 1, 2 and 3, plus 4, must not exceed the local budget times
`max(1, |value|)`. A step that fails is halved; if rounding alone exceeds the
budget the arithmetic is escalated. The entries' tails are also added, like
their rounding, to the bounds of `|A_ij|` from which errors are propagated
(below), so that an error of a lower epsilon order is carried by the part of
an entry that its series lacks.

### Tails of the letters

A letter enters the connection through the logarithmic derivatives `S = L'/L`
of its numerator and denominator, its parts. The tail of a part beyond the
order `K` is bounded on the disk `|m| <= step` of the chart variable as
follows; `ratio = step / R` as above. What a part is along a segment is
decided once per transport from its restricted factors: the degree of a
group from its moving variables (a variable that does not move adds nothing),
and where that makes the part long to expand (beyond 64 coefficients), or the
part is a polynomial along the segment, from the exact restriction of the
group's factor, without the groups whose factor vanishes along the segment
(`2 + z x^512 r` is the constant two along `z = 0`). A
radicand is a polynomial along the segment where its restricted denominator
divides its restricted numerator exactly (`(5 + x)/(5 + x + z)` is one and
`((8 + x) p(x) + z)/(8 + x)` is `p(x)` along `z = 0`), and its root is
constant where that polynomial is.

- **A part that is a polynomial along the segment**: root-free, with every
  registered root constant there (as the roots of the Higgs+jet systems are on
  segments of constant `b`), or with roots that enter with even powers only
  and have polynomial radicands there, where `r^(2k) = p^k` makes it a
  root-free polynomial that is restricted exactly (`(21 - 20x) r^200` with
  `r^2 = 1 + x/4` is a polynomial of degree 101). With `S_K` its computed
  logarithmic derivative, `R = L' - L S_K` is a polynomial whose coefficients
  vanish below `K`, formed in binary64 relative to `L(0)` from all
  coefficients of `L`, beyond `K` too, and the last coefficients of `S_K`,
  with the rounding of those sums. In double-double arithmetic the largest
  derivative coefficient of the whole restriction, beyond `K` too, is tested
  against its domain: above it a coefficient would take its share of the tail
  with it, and a smaller one below it is kept within `2^-1075`, far below the
  rounding of the largest. In MPFR
  arithmetic, quotients `L_k / L(0)` below `2^-500` are scaled to about one
  before they are rounded to binary64, and the scale is kept with a wide
  exponent (with the underflow slack in their place, constants of `2^399`
  turned the tail of `1 + 2^-1120 p(m)` into an estimate of `1.4e29` and
  refused a transport that main completes). The tail is `R / L`. Every zero
  of `L` is a singular point, so `|L(m) / L(0)| >= (1 - ratio)^d` for the
  degree `d`, and also
  `|L(m) / L(0)| >= 1 - sum_k |L_k / L(0)| step^k`; the tail is at most
  `sup |R|` over the larger of the two. The zeros also bound it directly:
  `S - S_K = -sum_j (m / z_j)^K / (z_j - m)` gives at most
  `d ratio^(K+1) / (step (1 - ratio))`. The smaller bound is used: the first
  is tight where the contributions of the zeros cancel, as for a nearly
  constant letter of high degree, the second where they do not, as for a zero
  of high multiplicity. A polynomial of a degree beyond 1024 whose roots are
  constant is expanded to the order only and bounded by its zeros alone
  (`1 + 2^-2300 x^9 + 2^-2060 x^1025`, whose term of degree nine made an
  estimate from its first terms pass at `5.1e-72` units of `2^-2060` against
  more than 1024). Both are formed with a wide exponent (see
  [binary64 accounts](#binary64-accounts)): a far singular point gives a tail
  far below the binary64 range, which a large coefficient of the solution can
  multiply.
- **Any other part**: with a root that varies along the segment and enters
  with an odd power, or with even powers of a root whose radicand is a
  quotient of polynomials there. Its order of vanishing is bounded through its
  norm: written with `r = s / q`, `s^2 = p q`, for each restricted radicand
  `p / q`, the part `f` times the powers of `q` that clear them, minus `f(0)`
  times those powers, is a polynomial `h` in the segment parameter and the
  roots `s` of the varying roots `V` with an odd power, of weighted degree at
  most `D` when `s` counts half the degree of `p q`. A sign change of those
  roots changes the sign of each root monomial by the parity of its powers, so
  `h` has `2^rank` distinct conjugates, the rank over GF(2) of those parities
  (one for `P + Q m`, whatever the number of roots in `m`), which every sign
  change permutes. The product of `Y - h` over them has polynomial
  coefficients of degree at most `2^rank D`, and the minimal polynomial of `h`
  divides it; its constant coefficient, not zero unless `h` is, vanishes at
  least to the order of `h`. So `f - f(0)` vanishes to an order of at most
  `2^rank D` at every point, also when roots depend on each other, and the
  part, expanded to six terms beyond that bound (at most 1024 coefficients),
  shows a nonzero coefficient unless it is constant: `1 + (r - 1)^2` with
  `r^2 = 1 + 2^-95 x^36 (2x - 1)^2 (40x - 41)` differs from one from the
  degree 72 on, and its bound is `2 * 39 = 78`. Its tail is the sum of its
  terms beyond `K` and an estimate of the rest from all its terms: twice the
  smallest geometric series of `ratio` above every term, which keeps a
  lacunary series whose terms vanish for a while and return from looking
  finished, or the geometric continuation of its last six terms with their
  observed decay where that is slower than `ratio`. Where the last three are
  no larger than the three before, that is the cube root of the ratio of
  their largest terms; where they rise above them, the smallest decay to the
  largest of them from an earlier term that is not below `2^-40` of it, at
  their separation, which is that from the previous burst: of a lacunary
  series (the bursts of `(x/4)^9` in `r` with `r^2 = 1 + 2^-100 x + (x/4)^9`
  are nine terms apart, with terms of about `2^-500` between them, and with
  `2^-48 x` a term `2^-48` times a burst follows it), and of a slower mode
  whose burst rises above the trough of a faster one (`(2 + x) r` with
  `r^2 = 1 + x^4`, whose bursts every four terms fall by `1/4` per term and
  the pole of `2 + x` by `1/8` on a step of `1/4`; the ratio of the blocks
  refused it after every halving, where main completes it in one step).
  Where the last three vanish, the same holds for the three before them.
  Where that decay is slower than `1/2`, where no earlier term is
  significant, where the last significant one of the last six terms rises
  above every significant earlier one carried to it by `1/2` per term, or
  where the last three significant ones are consecutive, end the block and
  each exceeds half the one before while no earlier one of the last six,
  carried by `1/2` per term, reaches the last (growth after a decay or a gap,
  not three modes falling at different rates on consecutive terms, as in
  `(2 + x) r` with `r^2 = (9 + 4x^2)(1 + x^5)`), the terms have not reached
  the decay of the nearest singular point, which the step keeps below `1/4`,
  and the step is shortened instead (with a decay of `0.9` assumed,
  `1 - r^192`, `1 - r^204` and `1 - r^240` with `r^2 = 1/(4 - x)`, whose terms
  grow up to about the twentieth, were returned with 2.2 times their reported
  error). On a step short enough for a power of it to leave the binary64
  range the terms are formed with wide exponents, relative to the largest, so
  that their decay keeps falling with the step. A part whose bound exceeds
  1024 coefficients and whose expansion shows no term beyond `K` gets no
  estimate, and its chart is refused after its halvings, rather than taken as
  constant; where its expansion does show such a term, its estimate comes
  from the first 1024 terms only, which a term of contact beyond them
  (`1 + x/8 + (r - 1)^2` with `r^2 = 1 + c x^513 ...`) does not reach.

**Guarantees.** For a chart whose letters are polynomials along the segment,
1 bounds the integral of the truncation part of the defect, up to the binary64
rounding of the bound itself, which a few units per term cover, and the
relative accuracy `1e-6` of a binary64 distance of the nearest singular point,
which a margin covers, the distance being otherwise a lower bound; the
rounding of the computed series is 4. With the propagation
below, which carries the lower epsilon orders' errors through `|A|` including
the entries' tails, the reported errors bound the truncation error of the
transport. A connection that is not constant along its segment never gets a
zero truncation: a polynomial part that is not constant there has a positive
tail bound, in double-double arithmetic only from coefficients that its domain
holds, and any other part that is not constant has a nonzero coefficient among
the terms it is expanded to (up to 1024 coefficients; beyond, an expansion
that shows nothing past the order is refused).

**Limits.**

- For letters with roots that vary along the segment, 1 is an estimate from
  the letter's terms, not a bound.
- Moduli do not see cancellations: between the letters of an entry (in the
  lacunary reproducer, constants of about `10^24` that cancel to a sum of
  order one), between the entries of a row, and between the left-out products
  and the tails, which cancel where the solution itself varies slowly. The
  defect at two points sees them, and is then far smaller. On 1,214 Higgs+jet
  transports between neighbouring grid records the largest reported error
  grew by a median factor of 1.10 at 16 + 4 digits (90th percentile 1.36, at
  most 2.06; one verified digit less in 91 of them) and not at all at 16 + 8;
  at 12 + 6 digits and the series order 48, the setting of pp_hj's EW engine,
  where the truncation share is a larger part of the estimate, by a median
  factor of 4.6 (90th percentile 24, at most 59), with one to three verified
  digits less in 723 of them and 638 instead of 362 below 18 digits. On 400
  transports per family from a bank of boundaries (200 at 12 + 6), the Monte
  Carlo setting, the sum of the errors of the transports from two different
  sources grew by a median factor of 1.00 at 16 + 4 and 16 + 8 digits (at most
  1.6 planar and 5.7 nonplanar); at 12 + 6 digits and order 48 by 1.00 for the
  planar family (at most 2.2) and 11.6 for the nonplanar one (90th percentile
  58, at most 174; 14 instead of 2 of 200 below 18 digits). Values, steps,
  orders and working precisions are those of earlier versions but for four
  nonplanar grid transports at 16 + 4 digits and the same four at 14 + 6,
  which take one rejected step more (two of them also one accepted step more;
  a root letter whose last terms fell more slowly than one half), with values
  within `1e-24` of earlier ones and up to `4.7e-24` from the recorded ones;
  one nonplanar transport with `b` moved, at 16 + 4, with another step count;
  and the bank record `bank-NP_EW1-130` at 16 + 4, whose scaled difference
  to the second source moves from `2.356e-24` to `2.378e-24` in the same step.
  Recovering these cancellations needs signed sums of the defect's leading
  coefficients, which this bound does not form. Constructions with large
  cancelling constants need shorter steps than before.
- The bound `2^rank D` of an algebraic part's order of vanishing grows with
  the number of independent sign patterns of its roots and with their
  degrees; such
  parts are expanded further (at most 1024 coefficients), and a part whose
  terms still grow there takes short steps: `1 + (r - 1)^3` with
  `r^2 = 1 + 2^-69 x^11 (2x - 1)^2 (15x - 16)` at 50 + 10 digits exhausts the
  step budget (`Error::Limit`), where main returned zero.

Local errors and the inherited boundary error are then propagated to the
destination in two ways, and the smaller result is reported for each
coefficient.

- **Weighted.** The bound the checked interface uses for inherited errors: with
  weights `w_i = max(1, |boundary_i|)` and `I` an upper bound of the integral
  along the path of the weighted operator norm
  `||A||_W = max_{e,i} sum_j |A_ij| w_{e-1,j} / w_{e,i}`, every propagator
  between two points of the path has `||U||_W <= sum_{n < orders} I^n / n!`,
  because products of `orders` connection factors vanish. A coefficient's error
  is therefore at most `w_i * growth * (inherited + sum of local estimates)`,
  with `inherited = max_i(boundary_error_i / w_i) + floor` and
  `floor = 10^-verified_digits`, as in the checked interface; the evaluation
  rounding of the last chart is part of its local estimate and is added once
  more, which is conservative. `I` must bound the integral of the maximum over
  rows, not the maximum over rows of their integrals: rows that peak in
  different parts of a step make the first larger. Each chart therefore bounds
  every connection entry by its supremum `sum_l |a_l| b^l` (plus tail) at the
  right end `b` of each quarter of the step, and adds the quarter's length
  times the largest weighted row sum of those suprema. The supremum includes
  the entry's rounding estimate, and so do the integrals of `|A_ij|` of the
  componentwise bound: an entry whose letters cancel below the working
  precision still propagates errors.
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

The componentwise bound uses `sum_l |a_l| step^(l+1) / (l + 1)` plus tail as
the integral of `|A_ij|` over a step, and the bound of the lower epsilon order
at the end of the step, which dominates its bound inside the step because every
term added along the step is nonnegative; it is valid for the same local
estimates as the weighted one. The weighted bound multiplies the worst row of
every epsilon order by the worst growth; on long paths it exceeds the
componentwise bound by many orders of magnitude. When the weighted bound was
corrected (see above), its growth factor rose by 11 percent in the median and
24 percent at most on 2,428 transports between neighbouring Higgs+jet grid
records, and the largest reported error of every one of them stayed the same
to within `1e-4` relative (it moved by at most `6.2e-5`, through the letter
rounding that the same round took over the whole series) with identical
verified digits: it came from the componentwise bound
([benchmark](gg-hg-transport-benchmark.md#review-fixes-of-the-third-round)).

`KernelTransport::transport_errors` is the same estimate without the inherited
boundary error: the same two bounds, propagated from zero instead of from the
source's errors and the floor, so they never exceed the complete errors and
differ from them only by the propagated inherited error. Both contain the
rounding of the final polynomial evaluation, which exceeds the rounding of the
exported coefficients; neither has a separate term for the latter. The
advertised verified digits keep two digits beyond the estimate and never exceed
the boundary's digits or what the arithmetic can hold.

These are estimates in finite arithmetic, not interval proofs, as are the
comparison errors of the checked interface.

### Binary64 accounts

The estimates are binary64 numbers, while the coefficients are double-double
or MPFR numbers of any precision and magnitude. Three rules keep an account
from vanishing below the binary64 range, from being dropped by a minimum and
from overflowing into a refusal, at every working precision. With the
double-double domain of the next section, every completed case of the tabulated
test below (coefficients from `10^-300` to `10^300`, constants from `10^-330`
to `10^300`) lies within its reported errors:

- **Rounding units by exponent arithmetic.** A rounding estimate is a magnitude
  times the unit `2^(1 - bits)` (`2^-100` in double-double arithmetic, whose
  dot products accumulate their low parts in binary64), formed by scaling the
  magnitude's binary exponent, never as a product with the unit, which leaves
  the binary64 range above 1075 bits. The rounding estimates of the letters
  keep a wide exponent through the constants and coefficients that multiply
  them, so that a unit far below `2^-1074` times a coefficient of `10^300` is
  still the right error. A zero estimate stays zero whatever exponents its
  factors bring, and an infinite one absorbs every other. An exact zero factor
  gives zero also next to an infinite estimate or size, which stands for a
  finite bound beyond the binary64 range: the letter
  `10^200 x - 10^200 y + (r + s)/10^200` is stored as
  `10^400 x - 10^400 y + r + s`, and along a segment on which it is constant
  its rounding estimate is zero.
- **Positive floors.** A positive error, modulus, constant, product or
  quotient whose binary64 value would fall below the normal range is raised to
  `f64::MIN_POSITIVE = 2.2e-308`, an upper bound of it: an inherited error of
  `10^-330`, the quotient of an error of `10^-35` by a weight of `10^290`, or
  the relative floor `10^-verified_digits` beyond 307 digits. The absolute
  floor `10^-verified_digits max(1, |c|)` of the componentwise bound is, beyond
  307 digits, the exact product rounded upward, so `10^290 10^-325 = 10^-35`
  is kept; a claim beyond `i32::MAX` digits is no longer negated into an
  `i32`. Up to 307 digits the relative floor is within one unit (`2^-52`
  relative) of the exact power: `powi` where it is that close, as in earlier
  versions for every count up to 64 digits, and the exact power rounded upward
  where `powi` falls further below it (up to 3.4 units); the export widens
  every estimate by four units, so that after the products with the weight
  and the growth bound an exported floor is never below the exact one (unit
  test over 210 weights from one to `f64::MAX` and 1 to 700 digits). The
  plain products of the hot loops (series terms times powers of the step,
  their integrals, tails and the Horner sums of the weighted norm), whose
  factors after the first are at most one, keep their binary64 form: each
  loses at most half a subnormal unit below the normal range, and every bound
  of a nonzero series carries a slack of three such units per term,
  `(3 terms + 8) 2^-1074` in all. That slack is below half a unit in the last
  place of every bound of at least `2^-1012` for series of up to 167 terms
  (81 at the series order 80 of the Higgs+jet benchmark) and of at least about
  `2^-1001` at the largest series order, and vanishes in its rounding. The
  whole-step truncation bound multiplies such products by sums of the other
  series, up to `10^300`: where a modulus or a power is floored, or the
  smallest nonzero modulus of the connection or the solution times the power
  of the step at the order leaves the normal range, it forms its products with
  wide exponents instead (connection coefficients of `8e-303` on a halved step
  lost their products with the step's powers, and a result claimed 47 digits
  of which 30 held). The moduli of the constants keep a wide exponent too: an
  MPFR constant of `2^1184`, whose products with the letters stay in the
  binary64 range, was an infinite account that refused every transport, and
  one of `2^-1184` was raised to `2^-1022`, which lifted the tails of its
  entry by `2^162` (the 23 steps of its test transport at 30 + 10 and order 24
  are those that order allows, on main too). A whole-step bound or an
  integral of the connection beyond the binary64 range, which the entries'
  tails can bring, misses the budget like any other, so the order is raised or
  the step halved (a cancelling pair with constants `+-2^550` from `2^550`
  ended with a nonfinite account at once); a NaN, rounding beyond that range,
  or a coefficient of the connection or of the solution beyond it, which no
  shorter step brings back, ends the run.
- **A bound that overflows loses the minimum.** When the weights of two epsilon
  orders differ by hundreds of decimal orders (for example `10^250` and one),
  the weighted bound overflows; it is then no bound, and the componentwise one
  is reported instead of a nonfinite account.

Inside the binary64 normal range every account is computed by the same
operations in the same order as without these rules: the Higgs+jet records are
identical bit for bit, and their transports retire 0.3 percent more
instructions
([benchmark](gg-hg-transport-benchmark.md#fourth-follow-up-binary64-accounts)).
A consequence: a coefficient of modulus at most one whose error is not
exactly zero is advertised with at most about 305 digits, whatever the working
precision, since its error is at least `2.2e-308`. The divisor of a letter's
rounding estimate is a lower bound of the modulus of its value.

### Double-double domain

A double-double number keeps its 106 bits only between `2^-969` and about
`2^996`: below, its low part is subnormal and has an absolute error of up to
`2^-1075` (below `2^-1075` the number is zero), and above, the splitting of a
product overflows. The rounding estimates are relative to the numbers they
describe, and the differential defect, recomputed from the same rounded
constants, letters and coordinates, cannot see such a loss; a large constant,
letter coefficient or boundary value then multiplies it. Tests of single kinds
of numbers against `2^-969` (constants, restrictions, coordinates, logarithmic
derivatives) left others: the powers of a coordinate below that range times
the large coefficient of a letter, the reciprocal by which double-double
division multiplies for a divisor above `2^969`, and boundary coefficients
imported as zero.

A run in double-double arithmetic therefore keeps to one conservative domain:
each component of every number that it imports, or forms where the estimates
rely on it, is zero (exactly, as in the source, or because a factor is exactly
zero) or has a modulus in `[2^-400, 2^400]`; a series is measured by its largest
coefficient. The components are tested one by one, not by the modulus of the
number: the sign of a component can decide a branch, and a component rounded
from an exact one must not vanish next to a large one (`-1 - i/2^1080`). Where a
number leaves the domain, the call runs in MPFR arithmetic, whose exponent range
holds every such number:

- **From the start**, for the numbers of the system and of the request: every
  constant of the connection and every coefficient of a letter part with
  registered roots (tested once per kernel), every boundary coefficient and its
  error, and, when some letter part has registered roots, the coordinates of
  both ends of the segment and of its direction. The coefficients of root-free
  letter parts and of radicands are not imported: they are restricted to the
  segment in exact arithmetic.
- **After a double-double run**, for the numbers formed at a chart center or at
  the end or middle of a step: coordinates and the chart's direction; the
  powers of the coordinates that letter parts with roots contain, with their
  Taylor coefficients; every partial product of a letter term and the
  polynomial factor of a root monomial (a product that is exactly zero because
  its leading zeros reach beyond the truncation order is no such number);
  rounded restrictions and their derivative coefficients; radicands, roots and
  products of roots; letter values, and so the reciprocals by which the
  division multiplies; the derivatives and logarithmic derivatives of letters,
  and the smallest and the largest constant of each letter times the latter;
  and the solution's series and the coefficients at the end of every chart.

**Coefficients below their errors.** A component of a coefficient of the
solution below the domain, imported or formed, keeps the run in double-double
arithmetic when the coefficient's own error bound (with the floor of supplied
evidence) lies in the domain, and so exceeds it. Stored boundaries hold such
coefficients: numerical zeros, about `10^-200` with errors of `10^-26` in the
Higgs+jet grids, and numbers of true value zero are formed from them. A nonzero
component below the domain with a zero error bound, or one below the domain
itself, selects MPFR arithmetic. An error that is not zero must lie in the
domain too.

**Why these bounds.** A product or quotient of two numbers of the domain lies in
`[2^-800, 2^800]`, `2^169` above `2^-969` and `2^196` below `2^996`, a margin
for sums of `2^18` terms and their integer factors (bounds of `2^500` would let
a product fall to `2^-1000`). Higher coefficients of a series in the domain may
be smaller; each errs absolutely by a few units of `2^-1074`, and a product
with another such series by a few more, at most `2^-170` rounding units of its
largest product. Later operations amplify these losses as they amplify the
rounding of the same coefficients, which the estimates account for. The same
holds for a coefficient below its error bound `b`: it loses less than `2^-1047`
in a chart (`2^27` products of at most `2^-1074`), at most `2^-647` of `b >=
2^-400`, and its losses enter the next orders and charts through the same
connection as `b`. The numbers that the estimates divide by or are relative to
lie in the domain themselves.

**What it costs.** A coefficient above the domain, a zero error with a
coefficient below it (with complete errors, or with supplied evidence of more
than 120 digits, whose floor `10^-digits` would otherwise put the bound in the
domain), a coordinate outside it when some letter part has registered roots,
or a constant, root letter coefficient or error with a nonzero component above
`2.6 10^120` or below `3.9 10^-121`, costs the transport in MPFR arithmetic.
The Higgs+jet transports never leave the domain: every number they form lies
within `10^+-40`, except for the numerical zeros above, and the guard leaves
their records identical bit for bit, also with each component tested
([benchmark](gg-hg-transport-benchmark.md#sixth-follow-up-one-double-double-domain),
[seventh follow-up](gg-hg-transport-benchmark.md#seventh-follow-up-exact-root-sheets-and-factor-counts)).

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
- Root germs are continued along the segment, and a request for another
  destination germ than the continuation reaches is refused. The sheets at
  both ends are decided from the exact radicand values. With real radicands the
  germ cannot change on a segment free of branch points; a complex (Gaussian
  rational) radicand can cross the negative real axis, where the principal
  root jumps, and the continued germ then differs from the start's.
- One source per call. Destinations in different directions do not share a
  chart, because the expansion is in the segment parameter.
- The error accounts are binary64 numbers (see
  [binary64 accounts](#binary64-accounts)): a coefficient of modulus at most one
  with a nonzero error is advertised with at most about 305 digits, whatever
  the working precision.
- Double-double arithmetic is used only in its
  [domain](#double-double-domain): a system with a component of a constant or
  of a root letter's coefficient outside `[2^-400, 2^400]` (and not zero), a
  request with a coefficient above it, a component of a coefficient below it
  without an error bound in it (a zero error counts when the errors are
  complete or the supplied evidence claims more than 120 digits), an error
  outside it, or a coordinate outside it when some letter part has registered
  roots, is transported in MPFR arithmetic, at MPFR's cost, and so is a
  transport that forms such a number, unless a component of a coefficient of
  the solution lies below the domain and the coefficient's error bound in it.
- No trajectory checkpoints are returned; only the destination.
- The rounding estimate of a letter's logarithmic derivative does not cover
  the amplification of its rounding by zeros of high multiplicity, which the
  recurrence of the derivative raises by about `k^(m-1) / (m-1)!` at order `k`
  for multiplicity `m`: the letter `(x^2 - 2 a x + a^2 + b^2)^27`
  (`a = 75/64`, `b = 25/32`) on `[0, 5/8]` in double-double arithmetic is
  returned with true errors up to 4.7 times the reported ones, before and
  after the whole-step bound (a scan of the multiplicities 18 to 30 found no
  other one outside its errors: the defect usually sees the noise). Canonical
  systems write one letter per distinct factor.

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
- source selection in a shared bank with accuracy fallback;
- review fixes, each failing on the kernel before them: two rows of
  `dlog(1 - x)` and `dlog(1 - x^2)` that peak at opposite ends of `[0, 1/4]`,
  whose error grows by 76.1 at the second epsilon order (a Dyson bound from the
  larger row integral gave 61.8; now the reported errors cover the propagated
  perturbation of a shifted boundary, through `CanonicalKernel::transport` and
  `KernelRequest::new`); a destination `2^-60` before the zero of its letter
  (before: `chart center reached a singular point`); a boundary with a short
  coefficient vector (before: a panic) or NaN entries, and NaN or negative
  errors given to the kernel; an identity condition crossed inside the segment
  (before: transported); a complex source in a bank (before: the whole call
  failed);
- a segment tangent to the cubic surface `y = x^3` and a cubic whose complex
  zeros lie `10^-30` from the segment, transported in more than 200 charts;
- version 9 persistence of the evidence kind, hop count and origin through
  `RustFlowCache::save` and `load`, and JSON without the evidence field read as
  supplied evidence with the floor;
- second review follow-up, each failing on the kernel before it: radicands
  with a constant denominator (`x + 1/4`, `(4x + 1)/4`, `x/9 + 1`, `1 - x/2`,
  `(2 - x)/(-2)` with an imaginary root, `(x + i)/4`, and `x + 2^-7` with the
  letter `2r - x - 3`) on both sheets, through `transport_from` at 16 + 4 and
  30 + 10 digits and `evaluate_single_pass`, against `evaluate_to` and the
  exact logarithm (before: `0.26928` with an error estimate of `4e-25` for
  `3 + r`, `r^2 = x + 1/4`, against `0.16261`, and a failure after eight
  halvings for `2r - x - 3`); a randomized test (fixed seed, 300 cases, about
  7 s) over rational and Gaussian rational radicands of degree one and two
  with small denominators, letters `a(x) + b(x) r` and random real segments on
  both sheets at 16 + 4, 16 + 8 and 30 + 10 digits, in which every completed
  transport lies within its reported error of the exact logarithm, continued
  with the root along the path, and every path through a zero of the radicand
  or the letter is refused (more cases with
  `RUSTFLOW_RANDOM_RADICAND_CASES`; 3,000 cases: 2,464 completed, largest
  ratio of the true to the reported error 0.10); exact-coordinate hits of a
  boundary with a NaN coefficient, errors far beyond its claimed digits or a
  coefficient below its declared precision are rejected (before: returned
  unchanged with the source's verified digits);
- third review follow-up, each failing on the kernel before it: the same
  coarse coefficients (53 bits, and a 10-bit approximation of `1/3`) and loose
  errors (`1e-5` against 40 claimed digits, at a request of 3 digits) on the
  kernel path (before: transported, and the exported boundaries passed
  validation with the source's digits); a singular point `10^-323` and
  `10^-310` from the start at 16 + 4 digits and a step limit of `10^-327` at
  200 + 80 digits and series order 8 (before: a panic, a division by a zero
  chart unit, for `10^-323` and `10^-327`, and a conversion error of a
  non-finite step for `10^-310`), and a singular point `10^-303` from the
  start, transported in about 3,100 charts from steps of `2.5 10^-304`
  (before: the step rounding returned NaN below `2^-1000`); the quadratic
  letters `(2x - 1)^2 + 4 10^-80` and `(3x - 1)^2 + 10^-78`, whose complex
  zeros lie `10^-40` and `3.3 10^-40` from the segment, transported past them
  (before: `chart center reached a singular point`); and, passing before, radicands
  with polynomial denominators, `(x + 1/4)/(4x + 4)` and the Gaussian
  `(x + i/2)/(3x + 2 + i)`, on both sheets, and the complex radicand
  `-1/4 + (1/2 - x) i`, whose continued root changes sheet where it crosses
  the negative real axis, against exact logarithms;
- fourth review follow-up, each failing on the kernel before it (reported
  errors of zero, the rounding unit having vanished from 1024 bits on and the
  supplied floor from 309 digits on): `x + 10^50` from a supplied 600-digit
  source with `Y_1 = 10^305 + 1/3` at 50 + 10 digits and 250 arithmetic guard
  digits (1073 bits; true error `5.8e-19`); `Y_0 = 1/3` at 1040 bits (true
  error `1.4e-314`); a cancelling root letter `10^-20 + r - w` whose rounding
  escalates the arithmetic from 575 to 1173 bits (true error `3.7e-104` of
  `U_0 = 10^250 + 1/3`; with `U_1 = 0` a nonfinite account before, the
  componentwise bound now); the exact norm of `1 - r` from `1 - 10^-250` to
  `1 - 10^-251` at 200 + 80 digits and 1040 bits (`Error::Accuracy` before); a
  309-digit source whose floor is the only error at the destination (true
  error `5e-70`; now `Error::Accuracy` at 100 digits and covered at 60); a
  325-digit source with an error of `10^-35` on a coefficient of `10^290`
  (true errors `1e-35` and `1e-85`; with `Y_1 = 0` a nonfinite account
  before); an error of `10^-330` on a zero coefficient in double-double and
  MPFR arithmetic; claims of 309, `2^31` and `u32::MAX` digits (the last
  failed with a floor of ten, its negation having wrapped); and a tabulated
  test from double-double to 2,300 bits (digits plus guard digits up to 280,
  arithmetic guard digits up to 400) with coefficients from `10^-300` to
  `10^300` and three kinds of evidence, in which every transport completes and
  lies within its reported errors of the exact transport of the boundary moved
  by its full error or floor (84 cases, all 756 with
  `RUSTFLOW_PRECISION_SWEEP=full`);
- fifth review follow-up, each failing on the kernel before it (`Ok` with
  errors below the true ones): constants of `10^-324` (with `x + 1/1000` and
  `Y_0 = 10^308` at 16 + 4 digits, true error `6.9e-16` against a reported
  `5.4e-29`), `10^-305`, `10^-321` and `10^-330` times boundary coefficients
  of `10^300` to `10^308` at 16 + 4, 20 + 5 and 24 + 3 digits, now in MPFR
  arithmetic from the start, through `CanonicalKernel::transport` and
  `transport_from`; a segment of length `10^-300`, the letter `x + 10^299`,
  the constant `10^-200` times `dlog(x + 10^100)` and the root letter
  `10^290 x + r` at `x = 10^-300`, now repeated in MPFR arithmetic; the
  cancelling root letters `10^-200 + r - w` (`w^2 = x + 10^-150`, 16 + 4
  digits) and `10^-300 + r - w` (`w^2 = x + 10^-250`, 150 + 10 digits), whose
  values cancel to zero in the first arithmetic (before: refused as a chart
  center on a singular point), now resolved with more precision; supplied
  claims of 330, 400 and 500 digits with the truth moved by the full floor at
  100 + 10 and 270 + 10 digits (350 and 400 arithmetic guard digits), now
  covered; and the tabulated test extended to the constants `10^-330`,
  `10^-305`, `10^-150`, `10^100` and `10^300` (by default one of them per
  setting and magnitude; with `RUSTFLOW_PRECISION_SWEEP=full` every case,
  4,536 in all), in which every completed transport lies within its reported
  errors and the constants below `2^-969` run in MPFR arithmetic.

- sixth review follow-up, the first three failing on the kernel before it
  (`Ok` with errors below the true ones): `10^290 x^2 + r` and `10^300 x^3 + r`
  with `r^2 = x` on `[1, 2] 10^-190`, `10^-195` and `10^-200` and on
  `[1, 2] 10^-125` (true error 0.35 against a reported `1.4e-24` in the first
  case), now in MPFR from the start; `10^300 x + r` on
  `[1, 1 + 10^-280]` and `10^300 x + 1` on `[1, 1 + 10^-291]`, `10^-285` and
  `10^-290`, whose reciprocals fall below `2^-969`, with boundary values of
  `10^300/3`; boundary coefficients of `10^-330` and `10^-325` under complete
  zero errors (refused with `Error::Accuracy` in MPFR under constants of
  `10^300` and `10^305`, whose `2.2e-308` floor misses the request; covered
  with a constant of `10^100`). A test of the domain's edges in every kind of
  number (constants, boundary coefficients and errors, coordinates and powers
  of letters with roots, letter coefficients, letter values and reciprocals,
  radicands, coefficients at the end of a chart), each just inside and just
  outside, asserts the arithmetic of both entry points and the reported
  errors. Entries whose letters cancel to zero, at 16 + 4, 24 + 3 and 40 + 10
  digits (before the change, errors reported as exactly zero: a second order
  of `9.7e-75` for a shift of `2^-120`), and coefficients below their errors, and
  truncated zero products, staying in double-double. Derivative terms that
  cancel in root letters (one and two roots, a stationary product, radicands
  that are quotients of nearly equal polynomials; before, a true error of
  `1.4e-2` against a reported `9.0e-31` at 16 + 4 digits, and `1.4e-2` against
  `5.6e-63` in MPFR at 40 + 10) within their reported errors. The tabulated test extended to the constants `2^-395` and
  `2^-401`, coefficients of `10^-121` to `10^121` at the domain's edges and
  complete errors of the request's digits, asserting MPFR from the start
  wherever a double-double request has a number outside (12,672 cases with
  `RUSTFLOW_PRECISION_SWEEP=full`).
- seventh review follow-up, each failing on the kernel before it: the root
  letter `2 + r` from `x = 0` to `x = 1` on both sheets with radicands next to
  or on the negative real axis at the ends, `-1 - x - i/2^1080` (before: `Ok`
  at 16 + 4 digits with a true error of 0.30 against a reported `2.0e-25`),
  `-1 + (1 - x - x/2^1080) i`, which crosses the axis `2^-1080` before the end
  (before: the wrong destination germ), two rational radicands whose exact
  values at both ends are negative real, and
  `(-1 + i)(1 + x)/((1 - i)(1 + 2x) - i/2^b)` at `b = 120` and `200`, below
  the axis by `2^-(b+1)` relative, at 16 + 4 to 80 + 10 digits through
  `transport_from` and `CanonicalKernel::transport`, against the continued
  logarithm, with the destination germ; root letters whose terms `x^P - y^P`
  vanish in the working arithmetic, at `P` from 16 to 64, along the review's
  segments (both coordinates moving up to `P = 36`, one up to `P = 24`) and
  along segments on which a factor `u` or a summand `w` moves, in
  double-double arithmetic and in MPFR at 40 + 10 digits (before: true errors
  up to 1.9 times the reported ones at `P = 16` in MPFR); and the letter
  `10^200 x - 10^200 y + (r + s)/10^200`, constant along the segment and stored
  with terms beyond binary64, whose zero rounding estimate was a NaN account
  (before: `Error::Numerical`).
- truncation over the whole step (wrong `Ok` found by an independent
  verification, each failing on the kernel before it): `dY = eps 10^52 dlog(L) Y` with
  `L = 1 + x^15 (x - 1/2)^2 (x - 20/19) / 2^210` on `[0, 1]`, whose added
  polynomial vanishes to order 15 at the start and has a vanishing derivative
  at the end and the middle of the one-chart step (before: `Y_1 = 0` with an
  error of `1e-60` through `transport_from` and of exactly zero through
  `CanonicalKernel::transport`, 25 and 46 verified digits, against
  `Y_1 = -7.996e-14`), the same with the constant one and `Y_0 = 10^52`, and the
  degree-84 letter `1 + x^81 (x - 1/2)^2 (x - 86/85) / 2^190` with `10^46`; and
  lacunary letters `1 - (x/4)^P` on `[0, 63/64]` with the periods 20, 40, 80 and
  8, 16, 24 and constants that make the connection's tail beyond the order 71
  or 38 vanish at the end and the middle of the step (before: a reported
  `7.4e-51` against a true `1.29e-50` at 30 + 10 digits); at 16 + 4 and
  30 + 10 digits through both entry points. A randomized sweep (fixed seed,
  30 cases, about 7 s; more with `RUSTFLOW_TRUNCATION_CASES`) builds letters
  against the estimate: added polynomials that vanish to random orders at the
  start and have vanishing derivatives at the tested points, in numerators and
  denominators; lacunary letters with constants built for the order the kernel
  takes; letters of degree 40 to 100 and powers of quadratics whose complex
  zeros have multiplicities two to six; destinations `10^-1` to `10^-10` before
  a letter's zero next to such letters; constants and boundary values scaled by `10^+-40` to
  `10^+-250`; and root letters with such added parts. Two to four epsilon
  orders, 16 + 4 to 50 + 10 digits, both entry points, each against its exact
  value at 704 bits. With 1,200 cases (3,196 transports) every completed one
  of 2,997 lies within its reported errors, the largest ratio of the true to
  the reported error being 0.12; the kernel before the whole-step bound
  returned 511 of 3,012 completed transports outside their reported errors,
  the worst with a reported error of zero. `RUSTFLOW_TRUNCATION_CASE=<n>`
  transports case `n` alone and `RUSTFLOW_TRUNCATION_VERBOSE` prints every
  outcome.
- review of the whole-step bound (Astra, an independent verification and
  Gemini), each failing on the kernel before it unless noted: the chain
  `A -> B -> C` with the constants `2^399`, the letters
  `1 + x^40 (2m - 1)^2 (44m - 45)`, `m = 2^28 x`, and `9 + m` on `[0, 2^-28]` from
  `A = 2^398` (before: `C = 0 +- 0` with 25 verified digits at 16 + 4 against
  `-3.281893e20`; now refused below 30 + 30 digits and covered there), and its
  scalar form on `[0, 2^-30]` with `10^120`; `y` times
  `76 2^750 + 76 x^15 (x - 1/2)^2 (x - 20/19)` along `y = 2^-1149 / 76` (before:
  `Y_1 = 0` against `-1.412818e7`); `1 + (r - 1)^2` with
  `r^2 = 1 + 2^-95 x^36 (2x - 1)^2 (40x - 41)` at 30 + 10 digits and its
  double-double variant (before: zero with 79 verified digits against
  `0.00159309191`), `2 - 2r + r^2` and `r^3 - 3r^2 + 3r` with constants up to
  `2^180` (before: up to `1.3e63` times the reported error);
  `1 + 2^-111 (21 - 20x) r^200` with `r^2 = 1 + x/4` at 2 + 0 (before:
  `0.000235 +- 0.00247` against `0.0189`); `1 - r^192`, `1 - r^204` and
  `1 - r^240` with `r^2 = 1/(4 - x)` and constants that make the remainder beyond
  the order vanish at the tested points (before: 2.2 times); the chain of
  Gemini's second finding at 40 + 10 digits, whose products of moduli and
  powers of a halved step vanished (before: 47 verified digits, of which 30
  held); the constant `2^1184` (before: a nonfinite account); and, passing
  before, `5 + (1 + x) r` with `r^2 = (5 + x)/(5 + x + z)` along `z = 0` and
  `x = z`, and `2 + (1 + z^4096) r` along `z = 0` in one step; through both
  entry points. Unit tests assert the shapes of letter parts on segments (a
  constant quotient, an even power reduced exactly, the bounds 78 and 243 of
  `1 + (c - 1)^2` and `1 + (1 - x) b^241`, a stationary power), the tails of
  polynomial and other parts (growth, slow decay, lacunary bursts, rounding,
  incomplete expansions) and the wide accounts. A second randomized sweep
  (fixed seed, 25 cases by default, more with `RUSTFLOW_ROOT_SWEEP_CASES`)
  builds nine families from these findings: tails below the binary64 range on
  tiny segments, letters `1 + beta (r - 1)^n`, powers `r^P` from 8 to 64, constant
  and varying quotients, stationary powers up to `z^1024`, letters scaled by a
  second variable, the chain of underflowing products, powers of roots with
  rational radicands and constants beyond the binary64 range. With 270 cases
  (694 transports, about 30 minutes) every completed one of 612 lies within its
  reported errors and verified digits, the largest ratio of the true to the
  reported error being 0.10; main returned 142 of its 540 completed ones
  outside them (with reported zeros for the tails below the binary64 range and
  the letters scaled by a second variable) and refused all 84 with constants
  beyond the binary64 range, of which 42 complete now (the others reach values
  beyond that range at the second order). The 82 refusals are 30 step limits
  (letters whose terms still grow take short steps), 50 numerical and 2 for
  accuracy. `RUSTFLOW_ROOT_SWEEP_CASE=<n>` transports case `n` alone.
- second reviews (Astra and Gemini), each refused or outside its errors on the
  kernel before them: `dY = eps 2^-8 dlog((x - a + i b)/(x - a - i b)) Y`
  with `a = 1 - 22 2^-262` and `b = 2^-266` at 3 + 0 digits and order 8
  (before: `Im Y_1 = -0.001092 +- 0.000057` against `-0.0245215`, main
  outside its error too), 16 + 4 and 30 + 10, and Gemini's three letters
  `x - (1/2 + 2^-257 + k 2^-300) - i k 2^-258 / 100` (and `/ 10`) at 16 + 4
  and 2 + 0; `r` and `r^2` with `r^2 = 1 + 2^-100 x + (x/4)^9`, the second
  as the quotient `((8 + x)(...) + z)/(8 + x)` along `z = 0`; `2 + z x^512 r`
  along `z = 0` and `2 + (x - y) x^512 r` along `x = y`, exact in one step as
  on main; `2 + x^260 r` from `2^1000` (now main's 129 steps instead of 168);
  the cancelling pair `+-2^550 dlog(...)` from `2^550` (before: a nonfinite
  account at once); and the constant `2^-1184`; through both entry points.
  Unit tests assert lower bounds of distances (a linear zero `9 2^-259`
  beyond the end, an irreducible cubic `2^-256` beyond it, complex zeros
  `2^-266` from the segment), the shapes of letters with vanishing groups and
  divisible radicands, the tail of `1 + 2^-2300 x^9 + 2^-2060 x^1025` from its
  zeros at 3,000 bits, and observed decays (growth after a decay or a gap,
  bursts followed by small terms, short steps). The review sweep has five more
  families from them, with a seed of their own: singular points `2^-20` to
  `2^-300` from the path, nearly lacunary roots, groups that vanish along the
  path, radicands divisible there and polynomials with a constant root. With
  270 cases of each set (1,422 transports) every completed one of 1,338 lies
  within its reported errors (largest ratio 0.10); main returned 142 of its
  1,258 outside them and refused 164; per transport none that main returned
  within its errors is refused.

`tests/gg_hg.rs` transports supplied Higgs+jet boundaries with the kernel and
compares with the original solver's end points and with an independent
boundary record. Its ignored test covers all sixteen records, their sixteen
partner paths, the checked interface on each record, a long nonplanar path
whose rounding exceeds a `10^-27` budget and is repeated in double-double
arithmetic with a relaxed budget (asserted), and the same path in MPFR
arithmetic. Unit tests in `src/algebraic/kernel/tests.rs` cover the series
arithmetic, the double-double accumulation against MPFR, double-double division
and square roots at magnitudes `1e±200` and `1e±250`, the exact segment tests
(tangent lines, near-real complex zeros, zeros within rounding of an end,
quadratics whose discriminant exceeds binary64, quadratic zeros `10^-40` from
the real line), step rounding at the bottom of the binary64 range, the bound of
the weighted norm against the integral of the row maximum, tails of even series, the
letter rounding at a stationary point, the multiprecision acceptance test of
the widened estimates, the exact Taylor shift of root-free polynomials, and
the exact norms and shape detection of letter parts `P + Q m`, including the
counts 48 of 48 (nonplanar) and 8 of 11 (planar) for the Higgs+jet kernels,
and the exact constant content of radicands (rational, negative and Gaussian
constant denominators, a polynomial denominator) in their restrictions and in
the norms of root letters; the rounding estimates from 53 to 100,000 bits
against the exact products, the decimal floors, conversions, quotients and
moduli below the binary64 range, the wide letter accounts against binary64,
and the double-double escalation of a letter value outside the domain; the
decimal floors against the exact ones for 210 weights and 1 to 700 digits
(beyond 307 digits rounded upward, up to 307 within one unit and covered after
the export widening, unchanged up to 64 digits), the choice of MPFR
arithmetic for constants and root letter coefficients outside the
double-double domain, and the restart of double-double runs at imported values,
derivative coefficients, logarithmic
derivatives, letter values and partial products outside the domain, coefficients
below their errors against their bounds, products zero by truncation, the
propagation of entry rounding estimates in both bounds, and the letter rounding
of cancelling derivatives; the principal roots at the ends of the segment from
exact values next to and on the negative real axis, the domain test of each
component, wide accounts that are zero after factors with large exponents or
infinite, tails whose powers of the ratio leave the binary64 range, and the
letter rounding of spreads above `f64::MAX / 4`.

Measured times are in [the Higgs+jet transport benchmark](gg-hg-transport-benchmark.md).
