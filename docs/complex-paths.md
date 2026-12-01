# Transport along complex paths

The [algebraic kernel](algebraic-kernel.md) transports along straight segments between
points with exact Gaussian rational coordinates, and plans paths through complex
kinematics that cross the real loci of a system's singular polynomials on the side that a
`+i0` prescription selects. Together they serve:

- targets that no real path reaches from a boundary: a locus of the singular set lies
  between them, and the masters are the boundary values of functions analytic on one side;
- thresholds and other branch loci crossed with `s + i0` or `m^2 - i0`;
- complex parameters, such as masses in the complex-mass scheme `mu^2 = m^2 - i m Gamma`,
  either as Gaussian rational coefficients of the system or as variables moved from a real
  value into the complex plane.

## Interfaces

```rust,ignore
// Waypoints and destinations with Gaussian rational coordinates.
let point = BTreeMap::from([(s, Atom::num(Complex::new(re, im))), (t, Atom::num(t0))]);
let solution = kernel.transport_path(&request, &[point], &options, &context)?;
solution.germ;   // sheet of every root at the destination, relative to its principal value

// A path across real loci on the prescribed side.
let prescription = PathPrescription::new(vec![
    // m^2 - i0 for variables that are invariants over m^2: Im x = eta x
    SideRule::Direction(ImaginaryDirection { constant: BTreeMap::new(), scaling }),
    // where that direction is tangent to a locus: s, t, u + i0 with given parts
    SideRule::Direction(ImaginaryDirection { constant, scaling: BTreeMap::new() }),
]);
let plan = kernel.plan_path(&source, &destination, &prescription,
    Some(&germ_at_source), Some(&physical_germ_at_destination), &context)?;
plan.points;      // the waypoints and the destination
plan.crossings;   // every bridged locus: polynomial, its interval, side, rule, roots, bridge
plan.germ;        // the sheets at the destination, decided exactly

// Plan, transport and check the sheets in one call.
let (solution, plan) = kernel.transport_prescribed(&request, &prescription,
    Some(&physical_germ), &options, &context)?;
```

`ImaginaryDirection { constant, scaling }` is the prescription
`Im x_v = eta (constant_v + scaling_v x_v)` with a small `eta > 0`: `{m2: -1}` is
`m^2 - i0` for a variable `m2`, `{s: 1}` is `s + i0`, and `scaling` equal to one for all
variables is a common mass `m^2 - i0` when the variables are invariants over `m^2`.
`SideRule::Polynomial { polynomial, prescription }` declares the imaginary part of one
polynomial where it vanishes, as for the [univariate contours](prescribed-contours.md).
The rules are tried in their order at every crossing; the first that decides chooses the
side. A boundary with complex coordinates is given like any other; values, errors and
sheets pass from one segment of a path to the next.

## Complex segments

On `x(l) = x0 + l (x1 - x0)` with Gaussian rational ends, `x_v = (a_v + b_v l) / q` with
Gaussian integers `a_v`, `b_v` and one common denominator `q`. Every polynomial of the
exact normal form becomes `q^-D (P(l) + i Q(l))` with integer polynomials, formed in
integer arithmetic as for real segments. The charts work with real factors:

- a factor `F` that is complex on the segment is replaced by `|q^d F|^2 = P^2 + Q^2`. Its
  zeros are those of `F` and their complex conjugates, at the same distances from the
  segment, so the steps, the norms of the inverses and every bound of the series hold as
  they are;
- the conjugate `(P - i Q)^n` of every power in a denominator moves into the numerator of
  its term, which becomes complex. Its real and imaginary parts are two series with the
  phase apart, combined with the term's roots like those of complex radicands;
- every root is followed by its value, as the roots of complex radicands are on real
  segments: the radicand `constant * prod F^p` of a root of a real radicand is restricted
  exactly, its square root normalized at every chart center is a series with the bounds
  of [the kernel](algebraic-kernel.md#error-estimate), and the series must tell the sheet
  at the end of the chart;
- whether a singular polynomial vanishes on the closed segment is decided exactly: a zero
  is a common real zero of the real and imaginary parts of its restriction (greatest
  common divisor and Sturm's theorem).

The error estimate is that of real segments: truncation, rounding and the entries' own
errors, propagated componentwise and by signed propagators. Real segments are restricted
and transported exactly as before, to the last bit.

**Sheets.** The germ of a request and of a solution gives every root relative to its
principal value at the point (`Principal` or `Opposite`). The principal square root of a
negative real radicand is `+i sqrt(|R|)`, the value of `R + i0`. A root that the path takes
around its branch point arrives on the other sheet, and the solution reports it.

## Prescribed paths

`plan_path` restricts every singular polynomial of the connection to the straight segment
between two real points (rational coefficients in the segment parameter `l`):

1. **Crossings.** Real zeros in `0 < l < 1`, isolated with Sturm sequences. An end on a
   locus, a multiple zero (of order two or more: a locus that the segment touches, or
   crosses with a higher contact), two loci at one point, a complex singular polynomial that vanishes on the segment and
   more than `max_crossings` crossings are refused.
2. **Side.** At a crossing `l_c` of `P`, `Im P = P'(l_c) Im lambda` in the complex line
   `x0 + lambda (x1 - x0)`. A direction rule gives `Im P` the sign of
   `v . grad P (x(l_c))`, the sign of a polynomial at an isolated algebraic zero, decided
   exactly; where it vanishes, the locus is tangent to the direction and the next rule
   is tried. A polynomial rule decides where its polynomial vanishes simply at `l_c`.
3. **Bridge.** Between two short rationals `a < l_c < b` of the segment the path passes
   through `(a + b)/2 + i eta (b - a)` with the sign of `eta` from the side. The closed
   triangle `a, b, (a + b)/2 + i eta (b - a)` must hold no zero of any singular
   polynomial but `l_c`. This is certified in exact arithmetic by the argument principle:
   around a polygon that also dips a little below `[a, b]`, the number of zeros of every
   restricted polynomial is half the sum of the Cauchy indices of its real over its
   imaginary part along the edges, each from a Sturm sequence. The crossing's polynomial
   must count one zero, every other none. Every bridge stays in its own cell, between the
   middles of the gaps to the neighbouring crossings, so bridges neither overlap nor turn
   back. The crossing's isolating interval is first made small against its distance from
   both ends of the cell; the base starts at half that clearance, and heights and bases
   are reduced by quarters until the certificate holds. The crossing is reported with
   that interval (`PlannedCrossing::interval`, inside the bridge's base), and with the
   roots whose radicands vanish or have a pole there.
4. **Sheets.** The sheet of every root at the destination follows exactly from the
   crossings of its radicand with the cut of the principal square root along the path
   (the zeros of odd multiplicity of the radicand's imaginary part on every edge, where
   its real part is negative; at an end on the cut, the side it leaves to or arrives
   from). The principal root of a negative radicand is that of `R + i0`, so a radicand
   that touches the cut from above keeps its sheet and one that leaves it downwards
   changes it. A sheet that cannot be decided is an error. Sheets name exactly the
   registered roots; physical sheets for the destination need sheets at the source, and
   a path that brings a root elsewhere is refused. `transport_prescribed` also requires
   the transport to report the predicted sheets.

The bridge and an infinitesimally shifted chord `x(l) + i eta v` pass every crossing on
the same side and enclose no other singular point between them, so they continue the
masters in the same way: to the boundary values that the prescription defines, provided
it is a direction in which they are analytic. That is the caller's statement about the
integrals, as for every boundary.

Where an end is complex the planner returns the straight segment, which must avoid every
singular point.

## Complex parameters

A system whose parameters take Gaussian rational values is a system with Gaussian
coefficients, which the kernel takes as it is: complex denominators are made real by
their conjugates when the kernel is built, and complex radicands are followed. Its
singular loci leave the real section, and real or complex straight segments between
them need no prescription. A boundary at a complex mass can be reached by making the
mass a variable: from a real value with its boundary, where the prescription `m^2 - i0`
selects the physical sheet, along a complex segment to `m^2 - i m Gamma`; the segment
must avoid every singular point, which the kernel decides exactly.

**Conjugate poles of fixed Gaussian denominators.** A denominator `F` with Gaussian
coefficients, such as `x - (1 + i)` at a fixed complex mass, is made real when the kernel
is built: its factor is `|F|^2 = F conj(F)`, with `conj(F)` the polynomial of conjugate
coefficients. On real segments `|F|^2` vanishes only where `F` does. On complex segments
it also vanishes where `conj(F)` does, at the mirror image of the pole (`1 - i`
here), which is a regular point of the system: a complex segment through it is refused,
and one next to it takes short steps there. `y' = y/(x + i)` from `x = i/2` to `x = 2i`
is refused at `x = i`, although its only pole is `-i`. Where a path must pass such a
point, make the parameter a variable: its denominators are then real polynomials.

## Cost

On the two-loop Higgs+jet system of [the kernel's cost table](algebraic-kernel.md#cost)
(447 masters, 35 roots), one thread of a busy host, 16 + 4 digits:

- the restriction of a complex segment takes 1.3 to 1.7 s, against 0.2 to 0.3 s for a
  real one: Gaussian products, and the conjugates of the complex factors in every term;
- a chart costs 0.5 to 0.6 s, against 0.3 s on a real segment: complex numerators give
  two series;
- the planner's exact work takes 0.04 s for a crossing of the top threshold.

End to end, the bridges matter: an application's two-loop evaluation at one point next to
the collinear edge (all pieces and subprocesses, eight threads) took 371 s along this
planner's bridges, whose base is a part of the straight segment from the source, and 48 s
on the same kernel along the application's own bridges, short bases along one coordinate
with few digits.

Building a kernel for every complex segment instead, from the system restricted to it,
takes 20 to 45 s per segment.

## Tests

`tests/algebraic_complex_paths.rs`: closed forms along triangles of complex segments on
both sheets of a root and to complex end points; a branch point passed above and below,
with the sheets reported; two variables with Gaussian points; a complex mass as a
Gaussian coefficient and as a variable moved into the complex plane; planned paths with
`x +- i0`, a declared polynomial, refusals of other sheets, of ends on loci, of two loci
at one point and of tangent directions; a bridge that avoids nearby complex zeros; the
one-loop Higgs+jet system across the top threshold with `m^2 - i0` against the stored
records on the other side; three loci whose first isolating intervals overlap; random
gauge transforms with a root along random complex triangles to real and complex ends
(forty cases by default, `RUSTFLOW_ALGEBRAIC_CASES` sets more); radicands that touch the
cut from above and from below, in both directions; physical sheets without sheets at the
source and sheets with other roots, refused; lone poles next to either end, nearby
crossings whose bridges stay ordered, and crossings reported in their intervals inside
their bridges; the roots reported at a crossing for even powers and complex radicands with
denominators. Unit tests of the planner
check the argument principle, the crossings of the cut and the exact signs at algebraic
points.

Outside the repository the kernel and the planner were also checked against SeaSyde
(arXiv:2205.03345) on its one-loop box with a W mass, against a Frobenius expansion at a
threshold, against the complete two-loop Higgs+jet
system's records across the top threshold, and inside an application against an
independent implementation (a kernel per complex segment) and a reference code.

## Limits

- Only straight segments; the planner bridges crossings of the straight segment between
  two real points, at most `max_crossings` (default 8), each simple and at its own point.
- The bridge's certificate needs every singular polynomial on the segment's complex line;
  a locus that clusters many zeros next to a crossing makes the bridge small and its
  segments long in charts.
- Singular end points are not supported, as on real segments.
- Fixed Gaussian denominators also exclude their conjugate poles on complex segments
  (above).
