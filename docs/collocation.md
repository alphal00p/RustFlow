# Collocation transport

`symbolica_amflow::collocation` carries the solution of a linear system between two
regular points of a straight line. It is a separate mode, called by name; nothing
else in RustFlow uses it.

## Method

On the line `v(x) = v_0 + x (v_1 - v_0)`, `0 <= x <= 1`, the system is
`y'(x) = A(x) y(x)`. Poles of `A` where `y` is regular (false poles, which another
basis would not have) limit every power series, because the series of `A` stops
there. They do not limit a polynomial in `x` that approximates `y` itself. They are not free:
in the [measured](collocation-benchmarks.md) synthetic systems 36 samples became 96 with
52 false poles.

With a variable `u(x)`, points `x_0 = 0, x_1, ..., x_N` and the derivative `D` of the
polynomial through the points (barycentric weights), `y` solves

```text
sum_j D_ij y(x_j) - A(x_i) y(x_i) = 0,   i = 1 ... N,   y(x_0) given.
```

* **Digits per point.** `r = log10(rho)`, where `rho` is the sum of the half axes of
  the largest ellipse with foci at the ends in `u` that contains no true singular
  point of `y`. The planner takes the best of `u = x`, `log(x - a)`, `-log(b - x)` and
  `log((x - a)/(b - x))` for the walls `a`, `b` next to the ends, divides the way where
  `r < 0.4`, and starts with `(digits + reserve_digits)/r` points. They are nested
  (Leja order, exact fractions): more points reuse all samples.
  The reserve that a system needs hardly depends on the digits, but much on the system:
  2 to 27 in the tests, more with more false poles. The default is 9. Too few points cost
  another solution of the equations, too many cost samples. For many transports of one
  system give the `reserve_digits` of the first report, and 3 more, to the next plans; the
  report is up to 9 too large where the points went beyond the need.
* **Walls** are the true singular surfaces, polynomials with exact coefficients. An
  exact test refuses a way that meets one and names it.
* **Solution.** Coupled blocks are solved one after the other. The factors are in
  binary64; corrections with residuals in full length give every digit. A block that
  gains too little per correction is factorised and solved in longer numbers.
* **Lanes** are fixed values of one parameter, for example epsilon. They share the
  points of the line and nothing else.

## Errors

The report gives three estimates of relative errors for every function, over its largest
modulus on the way, and `target_met` is true only if their sum is below the target. A
function smaller than the resolution of the arithmetic next to the largest one is judged on
that resolution instead: its error is then not relative to itself.

* `last_coefficients`: the last three Chebyshev coefficients of the polynomial;
* `defect`: `|y' - A y|` at points that the solution did not use, with the rounding
  and the errors of the samples, carried to the end;
* `inherited`: the errors of the start values, carried to the end.

"Carried" means: twelve solutions with errors that have weights go through the whole way
and take up the errors of every cell; the largest of them times 8 is stated. A weight is a
sign times a number between 1/2 and 3/2. The weights are pseudo-random but fixed: the seed
is part of the report, and the same transport gives the same numbers. The errors of the
start values are carried in this way for more than 64 functions only. For up to 64 every
function has a solution of its own with its error alone, and the moduli are added.

**These are estimates and no bounds.** The number of solutions decides how often an
estimate is below the largest error that errors of the stated sizes can cause. Two
measurements, on random systems with known propagation:

| Solutions, weights | 813120 values from 600 systems | two equal errors |
|---|---|---|
| 4, signs (first version) | 0.39 % [8e10] | 3.2 % [no limit] |
| 4, 1/2 to 3/2 | 0.16 % [2.7] | 0.96 % [7.5] |
| 6, 1/2 to 3/2 | 0.016 % [1.8] | 0.13 % [4.0] |
| 8, 1/2 to 3/2 | 0.0023 % [1.2] | 0.022 % [1.6] |
| 12, 1/2 to 3/2 (now) | none [0.50] | none [0.84] |
| sum of moduli | none [1.0] | none |

In brackets the largest ratio of the error to its estimate. The other one had 168000 values
of systems with 2 to 30 functions, and sums of 100 equal errors:

| Solutions, weights, factor | random systems | 100 equal errors |
|---|---|---|
| 4, signs, 8 (first version) | 0.7 % | 43 % |
| 4, 1/2 to 3/2, 12 | 0.08 % | 11 % |
| 8, 1/2 to 3/2, 12 | 0 to 0.0006 % | 1.3 % |
| 12, 1/2 to 3/2, 8 (now) | none | 4.3 % |

So many errors of the same size that all add up can still exceed the estimate; with random
signs they never did. The share grows with their number: 4 % for 100 equal errors that all add
up, 33 % for 200, 63 % for 300 and 88 % for 447, by up to a factor of 4.

There are also combinations of errors that all twelve solutions miss, without any limit to the
factor. Chance does not find them, a search does: for `y' = c_1 y_1 + ... + c_30 y_30` with
certain integers `c_i` up to 41 the estimate was `10^4` times too small, for 14 functions 45
times. So the errors of the start values of up to 64 functions are not estimated in this way,
and for more `StartErrors::SumOfModuli` in the options carries them one by one too. This is the
largest error that start values with the stated errors can cause, up to the accuracy of
the solutions in binary64 and except for false poles, see below. Its cost is one more
right-hand side for every function. The errors of the cells are always estimated.

At a single point of the check the defect can vanish by chance: one in 6000 random equations
had an error above the stated one with one such point, none with two. At least two are
needed; the default is 2.

The estimates are of first order. If the errors of a cell reach a tenth of the solution, or
if the coefficients do not fall, **no error is known**: the transport then divides the way or
takes more digits, and if this does not help it is refused and gives no number.

If the target is missed at the end although every cell was good by itself, the transport
is repeated, at most twice, with more digits everywhere: as many as the errors of the cells
grew by on the rest of the way, or as were missing if these are more. The second
repetition is made only if some cell still reached its own target in the first. The
samples of an earlier run are not used again, since they were asked for with fewer bits.

`growth` states how much the equations enlarge relative errors of the start, function by
function; for small functions next to large ones factors of `1e8` and more occur.
`required_start_digits` gives the digits that the start values need before the transport
is made.

## If the target is missed

The transport adds points, divides the way and repeats itself with more digits before it
gives up. `shortfall` in the report then says what is left to do:

| `shortfall` | Cause | What to do |
|---|---|---|
| `StartValues` | errors of the start values, enlarged on the way | give start values with `start_digits` digits |
| `Points` | the errors still fell when the points ran out | raise `max_points` or `max_cells`, or declare the missing wall |
| `Samples` | noise of the samples or rounding | raise `guard_digits`; if the supplier does not follow the requested bits, better samples |

A way on which the polynomials do not converge at all is refused with an error that names
the place: a singular point is missing among the walls, the samples are worse than asked
for, or the options allow too few points or cells.

## What it cannot see

* **A start value that is wrong in a way the equations allow.** Such an error is
  another solution, and no check on the line finds it. Use a second start, or a
  relation that is not part of the equations.
* **Lanes exchanged everywhere.** Two lanes exchanged in one sample leave a defect.
  Exchanged in all samples, or in the start values together with their labels, they
  do not. Every boundary therefore carries its lane values and the identity of its
  equations, and others are refused.
* **Singular points in a gap between two points, if the source does not know its
  denominators.** A true branch point that is no wall shows itself as missing
  convergence only if it is farther from the way than the points around it are from each
  other. A pair of poles at the distance `1e-12` changes the solution by a finite factor
  and leaves no trace at the points. `ExplicitSource` therefore gives the zeros of its
  denominators, and the transport takes a sample next to each one that is so close:
  a singular point is refused with its place, and a false pole is no obstacle. What the
  equations leave next to a zero can also come from the errors of the solution, its start
  values included, times the large matrix. Then the two cannot be told apart, and the whole
  change that a singular point of this strength would make enters the errors, of this
  function and of those that follow from it. Next to a false pole the errors can therefore
  be larger than elsewhere; more digits or better start values make them smaller. The errors
  that come into a cell excite the same poles, and this is carried too. A singular point whose
  rest is cancelled by the error of the solution to many digits would be missed. In 24000
  random systems with such a zero, two thirds of them singular, no error was above the stated
  one where the target was met, and two, by at most one percent, where it was not. Another
  0.4 % were refused although they had no singular point or named none.
  Farther zeros that can limit the rate of the cell are tested too, for the errors only: one
  sample where the defect is largest, a second one for a pair of conjugate zeros, whose
  parts can cancel at one place, and the integral of the shape through them. A zero at
  the distance `1e-12` of an end or less counts as a pole there. For a function, stored
  samples, an unreduced linear system and other suppliers that do not give their zeros
  `denominator_zeros` in the report is `None`: then all singular points must be declared as
  walls, and **a singular point between two samples that is not declared is not noticed**.
  Essential singularities whose residue is hidden under the error of the solution
  times the matrix are not found either.

## When to use it

| Case | Mode |
|---|---|
| many values of epsilon at once | collocation |
| many false poles, or false poles on the way | collocation |
| the matrix is known only at points | collocation |
| one value of epsilon, some hundred functions, a system that `AlgebraicKernel` accepts | `AlgebraicKernel`, 2.5 to 3.3 times as fast |
| the same with some ten functions | either; the [measured times](collocation-benchmarks.md) differ in both directions |
| several Laurent orders in epsilon, or proven error bounds | `AlgebraicKernel` |
| start or end at a singular point | the other engines |

"Many values" is measured for eight on one system with 447 functions (loaded machine, one
core, 16 digits): per value the collocation was faster than `AlgebraicKernel` with one
value on two segments; on the third the difference was within the variation of the times.
These times, and the factor 2.5 to 3.3, are of the first version. The present one tests the
zeros of denominators and carries more errors; it takes more samples in some cases, and has
not been measured in full.

A wall *on* the way must be declared; one next to it can cost more samples declared than
not, because the way is divided there.

A way on which the matrix has a pole at its start or end is refused, also where the solution is
regular there: start values at a pole do not determine the solution. With stored points this
needs the start among them. `TabulatedSource::record` adds it; for another supplier without it
`start_tested` in the report is false, and nobody has looked. Do not use it to start or end at a singular point, to go around a branch point (choose
complex points and one call for every line), for Laurent coefficients in epsilon (take
several values as lanes), for functions smaller than about `2^-1020 10^digits` or larger than
`2^1000`, whose errors have no binary64 number (refused; multiply them by a power of two. Only
next to a function larger by more than the bits of the arithmetic a small one is accepted down
to `2^-1020`; its error is then stated as `2^-1022` at least), where a proof of the error is needed, or beyond 1024 bits.
Lines with complex coordinates are refused for explicit systems with square roots.

## Open point

Singular points beside the way limit the number of digits per point. In one corner of a
447-integral system an elliptic singularity at a distance of 0.1 of the way makes 92
points necessary; a way bent through complex points, or a variable that moves this
singularity away, could help. Neither is built or tried.

## Example

```rust
use rug::{Complex, Rational};
use symbolica::prelude::*;
use symbolica_amflow::{Result, RunContext};
use symbolica_amflow::collocation::*;

fn example(source: &ExplicitSource, eps: Symbol, x: Symbol) -> Result<()> {
    let lanes = LaneSet { parameter: eps, values: vec![Rational::from((1, 100))] };
    let start = LaneBoundary::supplied(
        source,
        ExactPoint::real([(x, Rational::from((1, 3)))]),
        lanes,
        vec![vec![Complex::with_val(200, 1); source.dimension()]],
        50, // good digits of the start values
    );
    let target = ExactPoint::real([(x, Rational::from(2))]);
    let options = CollocationOptions { digits: 25, ..Default::default() };
    let plan = plan(source, &start, &target, &options)?;
    let result = transport(source, &start, &plan, &RunContext::default())?;
    assert!(result.report.target_met, "{:?}", result.report);
    // The same solution at a point inside the line, without new samples.
    let _middle = result.solution.at(&Rational::from((1, 2)))?;
    Ok(())
}
```

`ExplicitSource` takes exact rational and algebraic systems, `SampleSource` a function,
`TabulatedSource` stored samples, one of them at the end of the way, and
[`linear_source::SystemSource`](linear-system-source.md) an unreduced linear system; other
suppliers implement `ConnectionSource`. A supplier sets every entry of the pattern in every
lane, zeros too (`SampleValues::set_zero` sets all at once); a sample with entries that were
never set, or of another shape, is refused. Stored points at which the matrix has a pole are
left out, and `left_out` in the report names them.
[Measured times](collocation-benchmarks.md) include cases where the other engines are
faster.
