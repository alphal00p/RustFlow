# Collocation transport

`symbolica_amflow::collocation` carries the solution of a linear system between two
regular points of a straight line. It is a separate mode, called by name; nothing
else in RustFlow uses it.

## Method

On the line `v(x) = v_0 + x (v_1 - v_0)`, `0 <= x <= 1`, the system is
`y'(x) = A(x) y(x)`. Poles of `A` where `y` is regular (false poles, which another
basis would not have) limit every power series, because the series of `A` stops
there. They do not limit a polynomial in `x` that approximates `y` itself. They are not free:
in the [measured](collocation-benchmarks.md) synthetic systems 34 samples became 69 with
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
is part of the report, and the same transport gives the same numbers. **These are estimates
and no bounds.** The number of solutions decides how often an estimate is below the
largest error that errors of the stated sizes can cause. Two measurements, on random
systems with known propagation:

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
signs they never did. `StartErrors::SumOfModuli` in the options carries the errors of the start
with one solution for every function instead and adds the moduli. Within one cell this is
the largest error that the start values can cause; the other errors stay estimates.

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
  a singular point is refused with its place, a false pole is no obstacle, and a singular
  point too weak to be told from the error of the solution enters the errors. Farther
  zeros that can limit the rate of the cell are tested too, for the errors only: one
  sample where the defect is largest, a second one for a pair of conjugate zeros, whose
  parts can cancel at one place, and the integral of the shape through them. A zero at
  the distance `1e-12` of an end or less counts as a pole there. For a function, stored
  samples, an unreduced linear system and other suppliers that do not give their zeros
  `denominator_zeros` in the report is `None`: then all singular points must be declared as
  walls. Essential singularities whose residue is hidden under the error of the solution
  times the matrix are not found either.

## When to use it

| Case | Mode |
|---|---|
| many values of epsilon at once | collocation |
| many false poles, or false poles on the way | collocation |
| the matrix is known only at points | collocation |
| one value of epsilon, some hundred functions, a system that `AlgebraicKernel` accepts | `AlgebraicKernel`, faster by 2 to 3 |
| the same with some ten functions | either; the [measured times](collocation-benchmarks.md) differ in both directions |
| several Laurent orders in epsilon, or proven error bounds | `AlgebraicKernel` |
| start or end at a singular point | the other engines |

"Many values" is measured for eight on one system with 447 functions (loaded machine, one
core, 16 digits): per value the collocation was faster than `AlgebraicKernel` with one
value on two segments; on the third the difference was within the variation of the times.

A wall *on* the way must be declared; one next to it can cost more samples declared than
not, because the way is divided there.

A way on which the matrix has a pole at its start or end is refused, also where the solution is
regular there. Do not use it to start or end at a singular point, to go around a branch point (choose
complex points and one call for every line), for Laurent coefficients in epsilon (take
several values as lanes), for functions smaller than about `2^-1020 10^digits` or larger than
`2^1000`, whose errors have no binary64 number (refused; multiply them by a power of two),
where a proof of the error is needed, or beyond 1024 bits.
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
