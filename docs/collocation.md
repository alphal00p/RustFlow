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
  2 to 29 in the tests, more with more false poles. The default is 9. Too few points cost
  another solution of the equations, too many cost samples. For many transports of one
  system give the `reserve_digits` of the first report, and 3 more, to the next plans; the
  report is up to 13 too large where the points went beyond the need, so it says how many
  points to plan and is no measure of precision.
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
the solutions in binary64 and except next to zeros of denominators close to the way, whose
changes are estimates, see below. Its cost is one more
right-hand side for every function. The errors of the cells are always estimated, from the same twelve
solutions, and can be too small in the same way. A repeat can show that, since its points are new.

**With `Estimated` and more than 64 functions the stated errors can be too small if the errors of the
start values have a common cause.** With start errors that all add up they were 1.64 times too small
for 200 functions and 1.74 times for 400; no limit is known, see above. No repeat shows this, since
both transports start with the same values. **If you use the stated errors, take `SumOfModuli`**: it was
exact for every number of functions. Its memory grows with the square of the number of functions, so
it is not the default. `start_errors` in the report says which of the two was used.

**The defect is seen at the points of the check only, and the largest one can lie between them.**
With one such point one in 6000 random equations had an error above the stated one, with two
none. But next to a weak pole that the points of the cell just resolve two are not enough: if the
polynomials have not picked it up, nearly its whole effect is missing in the solution, and it is
chance whether a check sees that. In 80 random systems with a pair of zeros next to which a
solution is as small as the sixth power of the distance, the true error was up to 5.8 times the
stated one with two points, 2.9 times with 8 and still 2.1 times with 16; it was above the stated
one in six, three and one of them. Such pairs are refused now, or the cell is divided until its
points resolve them; then the largest ratio is 0.007. At least two points are needed; the default
is 16. **More of them make a miss rarer and do not exclude it.** Stored samples give these points
from their own, so that a table needs 19 points, or fewer with a smaller `check_points`.

The estimates are of first order. If the errors of a cell reach a tenth of the solution, or
if the coefficients do not fall, **no error is known**: the transport then divides the way or
takes more digits, and if this does not help it is refused and gives no number.

**The stated error belongs to the written value, provided the points resolve the true solution.**
The true solution is one of those that the errors of the start values allow, and it can need
many more points than the one that belongs to the written start values. For
`y1' = p (y1 - y2)`, `y2' = 0` with `p = 10 d / ((x - 2/5)^2 + d^2)` the solution `y1 = y2 = 1` is a
constant, but for `d = 1/300` an error of `y1` grows by `4e13` on the way from 0 to 1. If the
points do not show this growth, the stated error is too small by any factor, and a repeat with
more points has no reason to show it. `error_growth` in the report says whether the growth of the
equations between the points was tested:

| `error_growth` | Source | Meaning |
|---|---|---|
| `Tested` | `ExplicitSource`, or its samples stored with `TabulatedSource::record`: all zeros of the denominators are known. Every other source with the option `nothing_nearer`, if its statement is true | by an estimate, the points show the growth in every cell to a tenth. **This does not say that the stated errors are right**: they can be too large by many orders of magnitude, see "Known to be wrong", and too small by up to this tenth for every cell |
| `BeyondBinary64` | the same | not tested: errors fall so far, or fall and grow again by so much, that binary64 numbers do not show their growth. Either in one cell that could not be made shorter, because `max_cells` did not allow it or the points are stored, or below the rounding of other errors on the way, where shorter cells do not help. **The stated errors can be wrong by any factor and must not be used, and `target_met` is false** |
| `NotTested` | all others: no zeros are stated or found and there is no statement, or the points are too far apart for it | not measured, and `target_met` is false: the stated errors hold if the points resolve the true solution and errors do not fall and grow again as above; nobody has tested this |

**A target needs growth that is `Tested`, for every source.** The growth is not about the start
values alone: the errors that the transport makes itself grow in the same way. In four systems made
for this, with exact start values and one cell, a solution falls to about `1e-22` next to a pair of
zeros and rises again behind it: the true error was up to 1100 times the stated one. In four others,
from a source without zeros and with a true statement `nothing_nearer`, it was up to 600 times the
stated one before the growth was measured there, and two values missed their target. With more
cells the growth was tested, and the errors were right in these systems. After `BeyondBinary64` `shortfall` is
`UntestedGrowth`. **The stated errors are not raised**, since nobody knows by how much. A repeat that
agrees changes nothing: it can agree on a wrong value here, see `value_test` below.

The test takes samples. With `nothing_nearer`, where a solution falls and rises as above, a
transport took 1052 samples instead of 288. A source without zeros and without the statement pays
nothing, and has no test: only `repeat` can give a sign of the fault there, and it does not always do
so.

With `require_tested_growth` a transport that cannot be `Tested` is refused. For the test a
cell counts as solved only if

* one solution for an error of each function of a coupled block leaves so little of the equations
  at the points of the check that further errors of this size, at any point of the cell, change
  the end by less than a tenth of what the errors of the start do;
* the same holds for four sets of errors of the functions before a block: for the last
  coefficients of the derivatives that they cause in it, and for what they leave of the equations
  at the points of the check.

The test is made in binary64 numbers. They do not show the growth from a point at which a
solution is below about `1e-160` of its largest value, or, for some tens of points, below about
`1e-12` if it rises again behind it, and an end of a cell that is less than ten times its own
rounding shows nothing. Such a cell is divided.

The solutions that carry the errors are made of binary64 numbers too. If two functions are mixed,
an error can fall below the rounding of another one although neither function is small, and what
grows again later is rounding. No single cell shows this. So twelve more solutions carry what
rounding takes from the first ones, `2.2e-16` times the moduli of the terms of the equations at
every point, and at the end of the way they must stay below a tenth of the stated errors.

The test costs samples only where the solution is smoother than its neighbours, mostly next to
poles of the matrix that are not declared. A cell whose points do not show the growth is divided
early, and a way on which this does not help is refused. Stored points are not divided among cells:
more of them can help, or a way in parts, each with its own points. The test is an estimate; what lies so
close to the way that no point sees it is left to the rule for the zeros below.

`value_test` in the report belongs to the written values only. With the option `repeat` the
transport is solved a second time. Every cell then takes all points of the first transport, those
that only tested it included, and at least 60 % as many new ones: only at new points can the
matrix show something else. This takes the samples there and a second solution with more
unknowns. The values and errors are always those of the first transport:

| `value_test` | Meaning |
|---|---|
| `TestedByRepeat` | no value changed by more than a tenth of its stated error; `new_points` is the least number of new points of a cell. **No proof that the values are right** |
| `NotSettled` | a value did, and `target_met` is false |
| `RepeatFailed` | the transport reached its end, but its repeat did not: a pole at a further stored point, or samples or a solution that failed with more points. The reason is given, and `target_met` is false |
| `TooFewPoints` | the source has stored points, and too few of them for a repeat; `target_met` is the same as without the option |
| `NotTested` | no repeat was asked for, which is the default |

**`target_met` speaks of the end of one transport.** A boundary carries its values and errors, but
not the report, and the next transport takes the errors as they are: on a way in several transports
each one has to meet its own target. Values at points inside the way (`LineSolution::at`) have
errors too, but the growth is tested up to the end of every cell only: errors that grow and fall
again inside a cell can be stated too small there.

**A repeat can raise a doubt, and cannot remove one.** It says nothing about the growth of errors, and
nothing about singular points that the points of both transports miss: both make the same mistake
there. In one system, from a source without zeros and with 64 cells, a solution falls and rises as
above. The repeat agreed, `error_growth` was `BeyondBinary64`, and the true error was 203 times the
stated one.

**What to read before a stated error is used.** Each of these can be a reason not to:

* `error_growth` is not `Tested`,
* `value_test` is not `TestedByRepeat`, which it is only with the option `repeat`,
* `close_poles` is not `Tested`, `Resolved` or `Stated`,
* `start_errors` is `Estimated`, and the start values are not exact.

**If none of them holds, the error is still an estimate**, see "Known to be wrong". `target_met` is false
whenever the start values are not good enough, so for such values with their errors read these four.
`inherited`, `growth` and `start_digits` speak of the start values alone. They are tested only together
with the errors of the transport itself: far below these they can be wrong by any factor.

**To get an estimate that was tested,** give the matrix as rational functions, so that its zeros are known, or
state `nothing_nearer` if you know that no singular point is nearer to the way. Then set `repeat`, and
`StartErrors::SumOfModuli` for more than 64 functions. A source of which neither is known never has
one.

If the target is missed at the end although every cell was good by itself, the transport
is repeated, at most twice, with more digits everywhere: as many as the errors of the cells
grew by on the rest of the way, or as were missing if these are more. The second
repetition is made only if some cell still reached its own target in the first. The
samples of an earlier run are not used again, since they were asked for with fewer bits.

`growth` states how much the equations enlarge relative errors of the start, function by
function; for small functions next to large ones factors of `1e8` and more occur.
`required_start_digits` gives the digits that the start values need before the transport
is made.

### Known to be wrong

**The stated errors are estimates, tested on examples: no bounds and no certificate.** Neither
`target_met` nor `Tested` nor a settled repeat makes them more. **The stated error of a transported
value can be too large by many orders of magnitude, with all of them in order.** This happens where
functions fall and rise next to pairs of zeros: the estimate of the errors that the transport adds
itself is made of pseudo-random errors at every point, and these grow there far more than the true
ones do. In nine systems from pseudo-random numbers, with 3 to 6 functions and 1 to 4 pairs, whose
growth counted as `Tested`, the stated error was right in four and 270 to `5e10` times too large in five;
in a tenth system it was `1e42` times too large. The values were right, and far better than stated.
Since a transport takes more digits also where the start values miss the target by themselves, two of the
nine are cured, to a factor of 1.1 and 9, and the growth in the tenth is `BeyondBinary64`. In the other
three the stated error is still `1e4` to `2e7` times too large, and in two systems made for this `5e6` to `7e6` times.

No error that is too small by more than a tenth was found with this version: in 76 systems with 3 to
11 pairs of zeros, in 90 mixtures of two functions, each with three targets and with known zeros or a
stated distance, in 12 systems made for this, and in the ten above. **This is no proof.** Before the
last two tests were added, on 29 December 2026, the same kind of system gave errors `1e12` times too
small, with a repeat that agreed and the target met.

What was found while the tests were made shows which cases are hard:

* a solution that falls next to a pair of zeros and rises again, by more than about `1e12`;
* the same in a mixture of functions, none of which is small;
* errors that grow where the value does not show it: 203 and `4e12` times too small, with a repeat that
  agreed;
* start errors of many functions with a common cause and `StartErrors::Estimated`: 1.74 times too small.

The tests whose names begin with `known_to_be_wrong` hold the systems that are wrong now and those that
were. **If an error matters, test it by itself**: transport start values that are changed by their
errors, and compare the ends.

The tests of the growth refuse sound results too, since their estimate of the rounding is mostly ten to a
thousand times too large. A true bound needs an equation of comparison for every cell and
outward rounding, and does not exist here.

## If the target is missed

The transport adds points, divides the way and repeats itself with more digits before it
gives up. `shortfall` in the report then says what is left to do:

| `shortfall` | Cause | What to do |
|---|---|---|
| `StartValues` | errors of the start values, enlarged on the way | give start values with `start_digits` digits |
| `Points` | the errors still fell when the points ran out | raise `max_points` or `max_cells`, or declare the missing wall |
| `Samples` | noise of the samples or rounding | raise `guard_digits`; if the supplier does not follow the requested bits, better samples |
| `ClosePoles` | the errors are small enough, but nobody knows whether a singular point lies between the points, see `close_poles` | if the source states no zeros: give the matrix as rational functions, or state with `nothing_nearer` that there is none. If the zeros were not found: go another way, or choose other functions. More digits do not help |
| `UntestedGrowth` | the stated errors are small enough, but can be wrong by any factor, see `error_growth` | raise `max_cells`, or divide the way if the points are stored. If this does not help, an error falls below the rounding of others and grows again: another way, or start values with errors of their own behind the fall. More digits do not help, and a repeat that agrees changes nothing |
| `Unsettled` | the errors are small enough, but a value changed in the repeat, or the repeat failed, see `value_test` | raise `reserve_digits`, or give the matrix as rational functions |

A way on which the polynomials do not converge at all is refused with an error that names
the place: a singular point is missing among the walls, the samples are worse than asked
for, or the options allow too few points or cells.

## Across a threshold

`transport` refuses a way that meets a wall. `cross` passes one wall on a straight real way, if it is a
threshold at which the solutions are

```text
y = a(x) + (x - x0)^p b(x),    a, b regular at x0,
```

with one exponent `p` that is known and no whole number. Then `a' = A a` and `b' = (A - p/(x - x0)) b`, and samples
of `A` at real points on both sides of `x0` are enough; nothing is sampled at complex points. Both
parts are polynomials on one cell around `x0`. The start values, and the condition that the equations hold at points
that are no nodes, fix how much of each part there is.

```rust
let crossing = Crossing {
    wall: "s = 9".into(),
    power: lanes.values.iter().map(|eps| Rational::from(eps * -2)).collect(),
    order: 1,               // the solution grows at worst like (x - x0)^(p - 1)
    above: true,            // the form of the wall has a small positive imaginary part
    least_digits: None,
    other_places: false,    // true for values that are stored
};
let crossed = cross(&source, &start, &target, &crossing, &options, &context)?;
```

`meetings` lists the walls on a way with their exact places. One call passes one of them: with several, stop
at a real point between them.

What is noticed, and what is not:

* **The side is not tested by anything.** The other one gives the values of another function, with small errors and
  `target_met: true`. It has to follow from an argument about the integrals, not from a guess or a setting.
* A wrong exponent, a wrong place of the wall, a logarithm, or an `order` that is too low leave parts that are
  not regular. The digits are missed then, which is an error. Whole powers do not matter for `power`; an
  `order` that is one too high costs about a digit. If in doubt take the higher one.
* Start values with errors that the equations enlarge very much can miss the digits for the same reason: the errors
  contain solutions that are singular at places where the true one is regular. In one system start values that were
  moved by `1e-28` were refused at 26 digits and gave 19.
* If the digits are missed and more bits do not help, stop at real points nearer to the threshold on both sides:
  `transport` to the first, `cross` to the second, `transport` from there. In one system `own` stayed at
  `5e-15` with 115 points on the whole way; with the crossing on the middle half of it 81 points gave `1e-33`.
* `least_digits` lets a result through that misses the target, with `target_met: false` and its errors.
* Errors are estimates from two solutions with different numbers of points. The samples of the second one are
  made worse on purpose, by what they state as lost and four bits more. With `other_places` they are also taken at other
  points, so that the two solutions share nothing but the equations; this takes 50 to 90 % more time. In 40 tests with
  known solutions the true errors were below the stated ones.
* Errors of the start values are carried to the end, as if they were independent of each other, and contained in the
  errors of the boundary. `target_met` speaks of the sum, `own` and `added` of what the crossing adds, `inherited` of the
  rest. More points do not help against the rest, so a crossing that adds too little to matter can miss the target
  because of its start. Two ways with the same start values cannot show that these are wrong: compare them by `added`.
* `own`, `inherited`, `total` and `target_met` are about the functions of the boundary, over the largest modulus on
  the way. Integrals that follow from them by relations can have much larger errors, if large terms of a relation
  cancel: in one case `own` was `5e-29` and an integral was good to `6e-15`. `all_values` states these errors, also for
  a boundary with `added` as its errors. Test them against what is needed.
* Singular points next to the way count as in a transport, see `close_poles`: `target_met` needs a source that
  knows them, or the statement `nothing_nearer`. One on the way, in the cell with the threshold, is refused, also if
  all solutions are regular there. One that the points do not resolve asks for more points.
* The matrix must have no pole at either end of the way. The form of the wall must be real and linear on it.

## What it cannot see

* **A start value that is wrong in a way the equations allow.** Such an error is
  another solution, and no check on the line finds it. Use a second start, or a
  relation that is not part of the equations.
* **Errors that grow between the points, if the source does not know its denominators and the
  option `nothing_nearer` is not used.** The report then says `NotTested` in `error_growth` and
  meets no target, see above.
* **Lanes exchanged everywhere.** Two lanes exchanged in one sample leave a defect.
  Exchanged in all samples, or in the start values together with their labels, they
  do not. Every boundary therefore carries its lane values and the identity of its
  equations, and others are refused.
* **Singular points in a gap between two points, if the source does not know its
  denominators.** A true branch point that is no wall shows itself as missing
  convergence only if it is farther from the way than the points around it are from each
  other. A pair of poles closer than that changes the solution by a finite factor, and at
  the points it leaves little. As a rule of thumb, a pair `c d / ((x - a)^2 + d^2)` at the
  distance `d` multiplies the solution by `exp(pi c)`, but among `N` points its trace is only
  of the order `N^2 c d`: about `4e3 c d` for 75 points. So with 24 digits a pair with `c d`
  below about `3e-28` passes, and at the distance `1e-28` this is a factor of `10^4`.
  `close_poles` in the report says whether this was tested. It has to be read together
  with `target_met`:

  | `close_poles` | Source | `target_met` |
  |---|---|---|
  | `Tested` | `ExplicitSource`, and an unreduced linear system with its [singular surfaces](linear-system-source.md#singular-surfaces); all zeros of the denominators are known | as the errors say |
  | `Resolved` | samples of an `ExplicitSource` stored with `TabulatedSource::record`: no zero is closer to the way than the stored points to each other | as the errors say |
  | `NotTested` | functions, other stored samples, an unreduced linear system without its singular surfaces: `denominator_zeros` in the report is `None`, and nothing was tested | false |
  | `Stated` | the same, but the option `nothing_nearer` states that there is no singular point nearer to the way than a given distance | as the errors say, if the statement is true; nobody has tested it |
  | `ZerosNotFound` | `ExplicitSource`, but the search for the zeros failed | false |

  **A singular point between two samples that is not declared is not noticed** in the last
  three cases. **The refusals below do not protect such a source**: they need the zeros. So the
  errors behind a false pole can be stated too small there as well, without a word. With `Stated`
  the growth between the points is tested, but not what happens next to a zero.

  If only the statement is missing and the errors are small enough, `target_met` is false with
  the shortfall `ClosePoles`. Then `value_test` can still say `TestedByRepeat`: with the option
  `repeat` and at least 60 % as many new points no value changed. This is no proof of the values and no
  replacement: a repeat does not see a pole between the points of both runs, and it can agree on a
  wrong value where a solution falls and rises again.

  `nothing_nearer` is a statement about the matrix, in units of the length of the way, that
  only its author can make: from the known singular surfaces, for instance. **A false pole counts
  as a singular point too**, also if every solution is regular there. Walls are
  excepted, since they are tested exactly. The transport uses it to divide the way until
  the points are closer to each other than the distance, and measures how errors grow between
  them. If it is not true, the values can be wrong by any factor.

`ExplicitSource` gives the zeros of its denominators with their orders. A zero that is farther
from the way than the points around it are from each other needs no such test: the points show it.
Every other one is **refused with its place, with one exception**. What it changes can be small
next to it and grow behind it, where a solution is small at the zero and large later, by any
factor; neither the points nor a repeat with more points show that. So nothing is accepted
because it is small: not a weak pole, and not a logarithm in the solutions next to a false pole.
The cell is divided first if this can help.

The exception is a false pole by itself: **all solutions are regular there, none starts with a
higher power of the distance than the first, and no other zero that needs this test lies in the
same cell.** Then the points lose nothing, however large the matrix is and however it mixes the
functions. The transport takes 16 samples or more next to the
zero, at places in an interval of six times its distance from the way.

* The matrix without its small denominator is a polynomial through 14 of the places. The
  others test it: two, or more if the denominators vanish there with a higher order. Next to
  the zero, with `s` the distance from it, the equations are `s y' = (B_0 + B_1 s + ...) y`, and a
  regular solution `y_0 + y_1 s + ...` obeys `(k - B_0) y_k = B_1 y_(k-1) + ... + B_k y_0`. If
  these equations have as many solutions as there are functions, all of them are regular. The
  test goes up to `k = 4`.
* The numbers have errors, so that the conditions hold up to a rest only. **This is shown
  numerically and not proved.** The rest is carried to the end of the way by itself, with all that
  the equations make of it, and has to stay below `2^-40` of its share of the target there and
  before. If it grows too much, the transport starts again with a lower limit, up to twice: the
  samples get more bits, or the cell is divided. If this does not help, the way is refused with
  the place, and the error says so if more cells could help: eight false poles at the distance
  `1/1000` need 32 cells, and the default is 16. The rest enters the stated errors too.
* **From the second power on a false pole is refused.** If a solution starts there like the `k`-th
  power of the distance, what a cell misses next to the zero is enlarged behind it by the `k`-th
  power of a ratio of distances. This matters if something else is close that the points just
  resolve, a weak pole for instance. The estimates find most of it but not all: in tests the true
  errors were up to 1.02 times the stated ones for `k = 2`, 4 times for `k = 3` and 5 times for
  `k = 4`, and the longer the search the larger the ratio. A pair of conjugate zeros counts twice,
  so that every pair is refused that the points do not resolve, unless no solution is small there.
  Functions that are not so small at the zero help, or another way.
* For `k = 1` what a cell adds to the errors itself is multiplied by 2. This factor is a reserve,
  **chosen and not derived**.
* Regular solutions next to a matrix with a pole of second or higher order are not recognised.
  Other functions help, for which the pole of the matrix is simple.

If two or more such zeros lie in one cell, the cell is divided between them, and if this is not
possible the way is refused with the places of all of them. A larger `max_cells` can help, and so
can a way through complex points that stays farther from the zeros.

**Stored samples** cannot be asked for others next to a zero. `TabulatedSource::record` keeps the
zeros of its source, if that knows them, and the transport refuses every one that is closer to
the way than the stored points to each other.

All this is an estimate and no proof. What stays hidden: a pole of higher order than its
denominator shows, if its numerator vanishes at all places of the test.

Farther zeros that can limit the rate of the cell are tested too, for the errors only: one
sample where the defect is largest, a second one for a pair of conjugate zeros, whose
parts can cancel at one place, and the integral of the shape through them. Zeros share a sample where
the defect of each is at least half as large as at its best place. A zero at
the distance `1e-12` of an end or less counts as a pole there. A pole just outside the way,
next to its start or its end, changes the solution up to the first point by the logarithm of
the distances, and the errors contain this.

## When to use it

| Case | Mode |
|---|---|
| many values of epsilon at once | collocation |
| many false poles, or false poles on the way that are not too close to each other | collocation |
| the matrix is known only at points | collocation |
| one value of epsilon, some hundred functions, a system that `AlgebraicKernel` accepts | `AlgebraicKernel`, 2.5 to 3.3 times as fast |
| the same with some ten functions | either; the [measured times](collocation-benchmarks.md) differ in both directions |
| several Laurent orders in epsilon, or proven error bounds | `AlgebraicKernel` |
| start or end at a singular point | the other engines |

"Many values" is measured for eight on one system with 447 functions (loaded machine, one
core, 16 digits): per value the collocation was faster than `AlgebraicKernel` with one
value on two segments; on the third the difference was within the variation of the times.
These times, and the factor 2.5 to 3.3, are of the first version. The present one tests the
zeros of denominators and carries more errors; it takes more samples in some cases, sixteen or
more for every zero that the points do not resolve, and has not been measured in full.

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
