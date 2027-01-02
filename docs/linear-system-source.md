# Differential equations from an unreduced linear system

`linear_source::SystemSource` supplies the matrix `A(x)` of `dy/dx = A(x) y` for
a transport by collocation (`docs/collocation.md`) when the functions `y` are
known only through many sparse equations between more unknowns. Typical are the
integration-by-parts identities of a family of Feynman integrals: the
derivatives of the chosen integrals contain integrals with more dots, and the
identities express those by the chosen ones.

The usual way reduces the identities exactly and keeps large rational functions.
Collocation needs `A` only at a few points of a line, so here the system stays
unreduced. The order of one elimination is fixed once, modulo a prime, and every
sample repeats it with real numbers.

It is available with the feature `native`.

## Interface

```rust,ignore
let system = LinearSystem {
    variables,      // the variables of the points
    parameter,      // carried side by side in lanes, for example eps
    coefficients,   // polynomials in the variables and the parameter
    rows,           // equations: (unknown, number of the coefficient)
    order,          // all unknowns, the lowest first
    free,           // the functions of the connection
    derivatives,    // their derivatives in terms of unknowns
    walls,          // the known singular surfaces of the functions, see "Limits"
};
let source = SystemSource::record(&system, &RecordOptions::default())?;
source.report();                        // rows, products, entries, relations
std::fs::write(path, source.to_bytes()?)?;
let source = SystemSource::from_bytes(&std::fs::read(path)?)?;

// Once for all lines: where the solutions are singular, see "Singular surfaces".
let surfaces = source.singular_surfaces(&SurfaceOptions::default(), &context)?;
std::fs::write(path_of_surfaces, surfaces.to_bytes()?)?;
let source = source.with_surfaces(surfaces)?;       // or SingularSurfaces::from_bytes

// The matrix on one line, as the transport asks for it.
let on_line = source.on_line(&line, &lanes)?;
let mut values = SampleValues::new(on_line.pattern().entries().len(), lanes.values.len(), 220)?;
let report = on_line.sample(&x, 160, &mut values)?;

// A transport: `y[lane][k]` is the value of the unknown `free[k]`, good to 32 digits.
let (start, tested) = source.start(&from, &lanes, &y, 32)?;
if tested.stated_too_much() { /* the relations leave tested.digits digits */ }
// Without the surfaces, `options.nothing_nearer` has to state that no singular point is next
// to the way, see "Limits".
let plan = plan(&source, &start, &to, &options)?;
let end = transport(&source, &start, &plan, &context)?;
let all = source.all_values(&end.boundary)?;    // all.values[lane][k], all.errors[lane][k]

// Linear combinations of unknowns at one point, for example an amplitude.
for row in source.reduce_words(&point, &lanes, &words, 160)? {
    match row {
        Ok(row) => { /* row.values[function][lane], as in source.functions() */ }
        Err(why) => { /* this word is refused, the others are given */ }
    }
}
```

## Words

A `Word` is a linear combination of unknowns that is wanted in terms of the free
ones, for example the integrand of an amplitude after its projection. It has one
factor for every lane or one for all, so the factors may depend on the parameter
in any way. `RecordOptions::words` names the unknowns outside the derivatives
that later words may contain. One record then serves both: the matrix of the
transport and the coefficients of the amplitude at its end.

A word need not reduce term by term. The equations at hand may leave further
unknowns in a single integral that cancel in the amplitude. The record keeps
these *open* unknowns (`RecordReport::open`), and `reduce_words` looks at each
word as a whole: it replays the elimination modulo the prime with the exact
numbers of the point, of every lane and of the word. If an open unknown stays
with a factor that is not zero, the word is refused, its place in the result
holds the reason, and the other words are given. Therefore the factors must be
exact; a rounded one does not cancel. The same replay controls that the record
left out nothing that a word needs.

## Functions that depend on each other

The equations may express some of the functions in `free` by others: the list is
then longer than a basis, often unnoticed. The matrix for all of them is one of
several, and the relations between them hold only as far as the start values
satisfy them. What violates a relation is a solution of the matrix that the
functions themselves do not have. It may be singular at false poles on the way
where the functions are smooth, and then grows by many orders of magnitude, or
the transport finds no convergence.

Therefore the record finds the relations, with the reduction that chooses the
rows, and takes the dependent functions out: `RecordReport::dependent_free` names
them, and `RecordReport::relations` counts them by block. The connection has the
independent functions only, in the order of `SystemSource::functions()`. Its
matrix is unique.

* `SystemSource::start` takes values of all functions in `free` and gives the
  start of the transport. It puts the values into the relations at the start
  point. For every relation `y_d = sum_k c_k y_k` the violation
  `|y_d - sum_k c_k y_k| / (|y_d| + sum_k |c_k y_k|)` is a bound from below for
  the largest relative error of these values: if all were better, the relation
  would hold better. If the largest violation is above the stated accuracy,
  `StartReport::stated_too_much()` is true, and the start values get the measured
  error instead of the stated one. That is no refusal, since the result states
  what follows from it. The test sees only errors that violate a relation, and
  nothing where there is none; so the values may be worse than measured.

  The bound is relative to the large terms of a relation, not to the dependent
  function, which may be a small remainder. Take `y_3 = y_1 - y_2` with
  `y_1 = 1`, `y_2 = 1 - 10^-12`, and a given `y_3` that misses the difference by
  `10^-32`. That is `10^-20` of `y_3`, but it does not show that `y_3` has only
  20 digits: errors of `5 * 10^-33` in `y_1` and `y_2` explain it as well. The
  violation is `10^-32 / 2`, and the test says 32.3 digits.
* `SystemSource::all_values` gives all functions in `free` at the point of a
  boundary, for example the end of a transport, with their errors. The dependent
  ones follow from the relations at that point. Their errors are the sums of the
  moduli of all terms, so nothing cancels in them; they cover the truth if those of
  the independent functions do, which are estimates.

If you did not expect any relation, look at the equations: one of them may be
wrong. A wrong one shows as a basis that is smaller than it should be.

## The record

`record` replaces the variables and the parameter by random residues modulo
`2^62 - 57`, at two points and two values of the parameter at once.

1. It goes through the equations in the order of the unknowns, the free ones
   as the lowest, and keeps those that the derivatives need. Dependent equations
   drop out. Free unknowns that lower ones express leave the functions, and it
   starts again with these as the lowest of the others.
2. It eliminates the kept equations once more, always with the pivot that
   creates the fewest new entries. The result is a program: for every row its
   entries in the equations, the rows that are subtracted, and the entries that
   remain.
3. It marks the rows whose numbers do not depend on the point. They are formed
   once for a line.

An entry is left out if it vanishes at all four combinations of point and
parameter. That is a statement about random numbers. If a polynomial of total
degree `d` is not zero, it vanishes at a random point with a probability of at
most `d / 2^62`; for `d = 100` and `10^7` entries the chance that a single point
hides any entry is `2 * 10^-10`, and an entry must be hidden at both points. To
exclude also what is not accidental, an exact control forms a random combination
of all derivatives from the *original* equations, with all their unknowns, and
compares with the entries that the program states. A coefficient that `2^62 - 57`
divides would count as zero everywhere, so the control uses `2^61 - 1` as a second
prime. It runs

* at the end of `record`, at a third independent point,
* in every `on_line`, at a random point of the line,
* on request with `SystemSource::control`, at any point.

The rows that are formed once for a line are taken at another point in this
control, so a wrong mark is seen as well. The control costs a small part of a sample
and says nothing about rounding.

## Samples

Eight values of the parameter are computed side by side. A row has one unit
(a power of two) per lane, and its entries are integers of 3 to 12 limbs of 52
bits in two's complement. The working row has one guard limb. If a sum outgrows
the unit, a larger unit is taken on the spot; if a pivot is much smaller than its
row, the row to which it is added gets a larger unit first.

The kernels exist three times: with the instructions of AVX-512 with IFMA, with those of
AVX2 and FMA, and in ordinary Rust for everything else. The program takes the fastest
that the processor has when it runs; one library serves all. All three give the same
bits, and so does any number of threads and any grouping of the points.
`collocation::instructions()` says which is running: `"avx512"`, `"avx2"` or `"plain"`. To
force a slower one for a test, set the environment variable `RUSTFLOW_VECTORS` to `avx2` or
`plain` before the program starts. A word that is none of the three, or one that the
processor cannot do, changes nothing or gives the next slower one, so ask
`instructions()` in such a test. Lanes that do not fill a vector share it with
those of other points if the transport asks for several samples at once
(`sample_many`): with 11 lanes, two points take three vectors and not four. With 8
or 16 lanes there is nothing to share. In whole samples of 3 * 10^5 to 4 * 10^6 products
at 160 good bits, five or six limbs, one product for all eight lanes took 40 to
60 ns with AVX-512, everything included (measured on one core of a
server processor). In three whole transports with 100, 250 and 433 functions AVX2 took
2.5 to 3.3 times as long, and ordinary Rust 11 to 13 times, on a processor that has all
three. Beyond twelve limbs,
or if limbs cannot hold the numbers, the program runs with ordinary
multi-precision numbers, one lane after the other. That is slower by more than
an order of magnitude, but has no limit.

With whole vectors of lanes a sample is one replay and not two: every
number has beside its limbs, in binary64, how far it moves to first order if every number of
every row is changed at random by up to 8 units in the last place, and this gives the loss that
the next section describes. Such a replay cannot see a fault of the arithmetic by comparison, so
every row also carries a checksum, the sum of its entries with one weight per column, which goes
through the same steps and has to be the sum again in every finished row. If a checksum is wrong,
a pivot moves by a noticeable part of itself, or an entry has no 32 good bits, the sample is done
in the other way, with two replays. So are systems with a row of 16,384 or more eliminated and
remaining entries. Which entries vanish exactly is found modulo three primes of 50 bits, eight
lanes at once. With 4, 2 or 1 lanes the vectors hold the lanes of two, four or eight points that
start with the same length, if the transport asks for several; each point has the same bits as
alone.

A transport asks how many bits suit a line between those that it needs and those that its words
hold (`suited_bits`). The answer comes from the loss at the first few points: as many as the same
limbs give, or those of one limb less if that is at least half of what is offered. Digits in hand
cost little that way and keep a transport whose errors grow from a second attempt with new samples.

The work space of a thread stays in the line object. Its size follows from the
lifetimes of the rows and not from their number.

## Accuracy

`sample(x, bits, ..)` aims at `bits` good bits of every entry, relative to its own
size. **What it finds out about its errors is an estimate and not a bound.**

* **The loss is measured at every sample, for every lane and every entry.** All
  numbers of a row are rounded relative to the unit of the row, a small one as much
  as a large one. A second, shorter replay changes every number of every row at
  random by up to `2^16` units in the last place, more than the roundings of the
  row. By how many bits more than that an entry moves, relative to its own size, is
  its loss. An entry that is small in its row, a cancellation, and a chain of small
  pivots that each lose a little are all contained, because the elimination itself
  carries them.
* **These changes can cancel, but hardly ever to many bits.** Every change has 64 random
  bits, 47 of them below the last place, when a number is used in its row and in the entries
  of the matrix. The numbers of a finished pivot row are rounded to the last place and made
  odd: else one of them could be equal to its true value, if that is a short binary number,
  and hide a loss of any size. The replay for the value is always at least one limb longer.
  Where the two agree by 32 bits more than the shorter one has, this counts as an accident
  and not as a loss of zero, and both are repeated with longer and with other random
  numbers. The random numbers differ from point to point, and with the number of bits that
  are asked for.
* **The length follows from the loss**, with a margin of 20 bits. The loss at
  three points of the line, in the middle and near both ends, only serves to guess the
  first length. If the measured loss asks for more, the sample is repeated with
  longer numbers, up to 64 limbs.
* **Two replays that both give zero agree in nothing.** The entry is zero if exact
  arithmetic modulo two primes says so; otherwise longer numbers are taken
  until 32 leading bits agree. If the longest do not suffice, the point is
  reported as a pole.
* **The pivots of the two replays agree in 8 leading bits**, or longer numbers are
  taken. If the numbers are so short that a pivot is nothing but noise, an entry can
  come close to a limit that does not depend on the noise, and two replays agree in a
  wrong number. Without this test `reduce_words` gave wrong numbers for single words
  with 10 to 36 bits at a point of size `10^16`. Random systems at points of size `10^10` to
  `10^19`: 936 of 51159 entries were wrong like this, and in all of them a pivot of the two
  replays had no bit in common. In the 2276 lanes whose entries all agreed every
  pivot agreed in 32 bits or more. Asked for alone, 2 % of the right entries are
  computed once more than needed.
* At the first of the three points one lane is compared with a replay in
  ordinary multi-precision numbers, which shares no arithmetic with the limbs.

So a sample either has the bits that were asked for, by this estimate, or it is
reported as a pole or refused. `SampleReport::lost_bits` is always 0.

A random number can be small by accident, and then the loss of an entry comes out too small. In
811000 entries of random systems, of wide rows and of chains of 5 to 34 small pivots
the true rounding exceeded the measured loss by `m` bits or more in a fraction of at
most `0.15 * 2^-m`; the largest excess was 16 bits. If this law goes on, then with the margin
of 20 bits about one entry in `10^7` has a last bit that is wrong, and one in `10^10` ten of
them. So many entries were not tested. The 811000 were computed with an earlier form of the
random changes, which had no bits below the last place, and with values that could be as short
as the disturbed replay, and not again with the present one.
The largest loss of all entries and lanes counts, so
one that is alone with its loss is the least protected. In a long calculation with very
many entries single misses are therefore to be expected.
What sees them:

* **In a transport, the test of the equations.** An entry that is wrong at one point
  does not fit the samples beside it. It leaves a defect and larger last coefficients
  and so enters the stated errors. In 3000 random transports with one wrong entry in one
  sample, each with a relative error between `10^12` and `10^-8` times the target, 543
  results were wrong by more than the target, and none of these stated that the
  target was met. The stated errors were too small in 10, by up to 15 times. This holds
  for a miss at one point. Misses at different points are independent, because the random
  numbers of a replay depend on the point; only the rows that are formed once for the
  whole line have the same ones everywhere. The samples also have more bits than the target
  needs, `guard_digits`.
* **In `reduce_words` and `all_values`, nothing.** They compute at one point. If a
  number matters, compute it again with at least 64 bits more and compare. The second
  value then usually has longer numbers, and its loss is measured with other random changes
  also where it has not. In 14461
  words of random systems, computed with the same earlier form, the loss was made too small on
  purpose, by 21 to 60 bits, in every run. 565 of 34177 entries came out wrong by more
  than two units of the last requested bit, and the run with 64 bits more showed
  all of them. With 16 more, 114 stayed hidden: the length was the same and so were the bits.
  A miss of more than 84 bits could stay hidden also with 64 more.
  Another `RecordOptions::seed` does not help. It gave the same bits in all 14461 cases,
  because the random changes of a replay do not depend on it. `all_values` takes the
  number of bits from the precision of the values in the boundary, so give it the
  same values with a longer precision.

The result depends on the line, `x`, `bits` and the set of lanes. The length follows
the lane that loses most, so a lane that is asked for alone can have other last bits, beyond
the requested ones.

An unknown whose size differs from that of the others by many orders of magnitude
makes its pivots small in every row, and each of them costs digits with limbs.
Longer numbers are then used. It is better to normalise the unknowns to similar
size.

## When a transport misses its target

`CollocationReport::target_met` is false if the estimated error of some function
is above the target, if nobody has stated that no singular point is next to the way,
if errors grow by more than the transport can see,
or if a repeat that was asked for did not settle the values. The values are given
all the same, with their errors in `LaneBoundary::errors`. `CollocationReport::shortfall`
tells the reason.

| `shortfall` | Reason | What to do |
| --- | --- | --- |
| `StartValues` | The equations enlarge the errors of the start values. More points do not help. | Start values with `start_digits` digits; `required_start_digits` finds this number beforehand with a few samples. Or use the stated errors as estimates, after "What to read before a stated error is used" in `collocation.md`. |
| `Samples` | Rounding, or errors of the samples. The transport has already repeated itself with longer numbers, which this source follows. | More `guard_digits`. |
| `Points` | The errors still fell when the points ran out. | More `max_points` or `max_cells`; another way, if a singular point is near. |
| `ClosePoles` | The errors are below the target, but this source was not given its singular surfaces, and nothing was tested between the points. | `singular_surfaces` and `with_surfaces`, see "Singular surfaces". Or, if you know that no singular point is nearer to the way than some distance, except on the walls, state it with `CollocationOptions::nothing_nearer`, see "Limits". |
| `UntestedGrowth` | Only with `nothing_nearer`. Errors fall, or fall and grow again, by more than binary64 numbers show, in a cell or below the rounding of others. The stated errors can be wrong by any factor and must not be used. | More `max_cells`. If this does not help, an error falls below the rounding of others: another way. More digits do not help. |

`Shortfall::Unsettled` comes only with the option `repeat`, if a value changes with more
points or the repeat fails;
`CollocationReport::value_test` says which. Without `nothing_nearer` the shortfall stays
`ClosePoles` also then, so after a repeat always read `value_test`: `NotSettled` and
`RepeatFailed` are a reason to doubt the values themselves, and `TestedByRepeat` is no proof that
they are right. For this source the growth of errors is not tested without `nothing_nearer`, and the values are not without
`repeat`. For more than 64 functions the start errors are only estimated without
`StartErrors::SumOfModuli`, unless the start values are exact. So if you know the singular surfaces, state
`nothing_nearer` and set `repeat`. **The stated errors stay estimates then as well, and can be too large by
many orders of magnitude**, see "Known to be wrong" in `collocation.md`.

All errors are estimates. If a number matters, compare: a transport with other
digits, or from another start.

The transport cannot see start values that are worse than stated. Take them from
`SystemSource::start`, which tests them where the functions depend on each other
(see above).

A refusal with *no convergence* names the part of the way. If the source is a
`SystemSource`, the matrix there is unique, so the reason is a singular point of
the functions, or an apparent one: the functions are smooth there, but errors of
the start values excite solutions that are not. Better start values help in the
second case only.

A pole of the matrix at the start or at the end of the way is refused as well, also a
false one: end at another point. Between them poles are avoided.

## Singular surfaces

The entries of the matrix are rational functions of the variables. Their denominators vanish on
surfaces that belong to the equations, not to a line. On most of them, the false ones, all
solutions are regular. `SystemSource::singular_surfaces` finds the others, **once for a system**;
`with_surfaces` gives them to the source, and a transport then only needs the zeros of a few
polynomials on its line:

* `close_poles` is `Tested`, the growth of errors is tested between the points, and `target_met` says
  what the errors say. No statement `nothing_nearer` is needed.
* A way across a surface is refused by the test of its zero. The surfaces are no walls: for a wall near the
  way the planner takes more points from the start, and values that do not feel the surface do not need
  them. Give those that they feel as `walls` of the system.
* False poles cost nothing: a transport does not divide its cells because of them.

The search works modulo primes of 62 and 61 bits, so the size of a residue plays no part:

1. On a random line the common denominator of all entries follows from the values at somewhat more
   than twice its degree many points, and is factored.
2. At every irreducible factor the matrix is expanded in the extension of the field by that
   factor, and the equations are solved by powers of the distance. The surface is false if there
   are as many solutions without negative powers and logarithms as functions.
3. For a factor with a singular solution the entry of the lowest degree with this pole
   is reconstructed over the rational numbers, by Symbolica, and its denominator contains the surface.
   If the degree, numerator and denominator together, is above `SurfaceOptions::max_formula`, the
   surface gets no formula: only the entry and its degrees on a line are kept.
4. Steps 1 and 2 are repeated on another line, in another direction, with another value of the
   parameter and the other prime. The factors with singular solutions have to be those of the surfaces,
   no more and no less. The entries of step 3 need the same degrees.

On a line, surfaces with a formula are polynomials with rational numbers. For the others the
source takes the kept entry at as many points as its degrees `n + d` need, and a few more as a
test, for one value of the parameter and with at least 500 bits. Only one
quotient of polynomials with these degrees has these values, so its denominator is known, and with it every zero,
also those of a pair of poles that is too weak for the samples of the transport to show.
The degrees on this line, and how many zeros are different, follow modulo a prime. So a pair of zeros
that its numbers do not tell from a double zero is noticed too. Values that do not fit, two zeros
that stay too close to each other, or a zero that cancels on this line and not on others with the same
direction, are an error: the zeros count as not found, `close_poles` is `ZerosNotFound`, and no
target is met. This takes `n + d + 5` samples of one entry for each line, and about as many modulo
the prime. Most of its false poles are
sorted out by a second entry that has the same singular surfaces and others of the false ones. A zero on
the way itself that stays is tested with two samples of the whole matrix next to it: if its residue `R` and the
next term `B` obey `R^2 = R` and `R B (1 - R) = 0`, to 160 bits, all solutions are regular there. The
others are treated like singular ones. A larger `max_formula` moves the work to the search, which is done once.

The search of a large system can take half an hour. With `SurfaceOptions::progress` every decision of step 2
goes to a file as soon as it is made, and a search that was interrupted goes on from there.

What is refused, and what is not seen:

* Surfaces that move with the lane parameter are refused.
* A regular solution that starts with a higher power than the fourth is not looked for, and functions
  are scaled by three powers at most to make a pole simple. Such a surface counts as singular, which can
  cost samples or a refusal but hides nothing.
* A decision of degree `d` is wrong by accident with a probability of about `d / 2^61`.
* False poles at the **ends** of a way are still refused, and errors of the start values can excite solutions
  only as far as the equations have them: at a false surface none of them is singular.
* A surface where only other solutions are singular, and the transported values are not, such as a
  threshold on another sheet, stops a way that crosses it. `SingularSurfaces::state_regular` lets it
  through, with a reason **and a number**: the measured difference between values transported across it
  and values from a way around it or from a start on the other side. Without the number it is refused.
  Both stay in the file, and nobody repeats the measurement. Only a surface with a formula can be
  named. If the statement is wrong on the way
  itself, the transport does not converge.
* The surfaces belong to the equations **and** the functions; `with_surfaces` refuses others.

`source.on_the_way(&line)` gives the answer for one way, to be printed beside a result:

| `OnTheWay` | Meaning | `may_pass` |
|---|---|---|
| `Clear` | no singular surface is crossed; the distance of the nearest singular point | yes |
| `RegularBySecondWay` | surfaces are crossed, and for each the transported values were found to be regular by a second way; every surface is named, with its place, the reason and the largest difference | yes |
| `Stopped` | surfaces are crossed, and for at least one nobody has shown that; the values need not be singular there | no |
| `NotTested` | the source has no surfaces, their zeros were not found, or the way goes through complex points | no |

## Files

`to_bytes` writes everything that a sample needs, with a digest of the content.
`from_bytes` refuses a file with any changed bit, one from another version of the
method, and one whose numbers refer to nothing. `identity()` covers the
equations, the order, the functions, their derivatives and the walls, but not
the choices of the record: two records of one system describe the same functions.

## Limits

* Words, relations and start values need real points. A way may go through complex points: one
  transport for each straight part, each from the boundary of the one before. Its samples come from
  a replay with two numbers for every one of a real line, about five times the work. This source
  does not know on which side a threshold has to be passed, nor which other singular surfaces
  lie between a straight way and one with a corner: the caller decides both. Such a part is never
  tested for singular points, also if the source has its surfaces: `on_the_way` and `close_poles` say
  `NotTested`, and `target_met` is false. On such a line the
  record is not controlled modulo a prime, and entries that vanish are found with
  two lengths at one point.
* The denominators of the derivatives must be coefficients of the system. A zero
  of one, or of a pivot, is reported as a pole of the sample.
* **Without its [singular surfaces](#singular-surfaces) a transport is not protected between two samples.** The source
  does not know the zeros of its denominators then (`CollocationReport::close_poles` is
  `NotTested`, in words "close pairs of poles not tested", and `denominator_zeros` is
  `None`), and `target_met` is false. The option `nothing_nearer` states that no singular
  point is nearer to the way than a distance, in units of its length, except on the walls.
  Then `close_poles` is `Stated`, and `target_met` rests on this statement, which nobody
  tests. The statement is about the matrix: a false pole of it, where all functions are regular,
  counts as a singular point too. A singular point of the functions that is not among the `walls` and lies in a gap
  between two points of the transport is not noticed, and the stated errors do not contain what it changes. As a rule
  of thumb, a pair of poles
  `c d / ((x - a)^2 + d^2)` multiplies the solution by `exp(pi c)` and leaves a trace of
  the order `N^2 c d` among `N` points: at 24 digits and 75 points one with `c d` below
  about `3e-28` passes. Use `singular_surfaces`, or give every singular surface that you know, also those that
  you believe to be far from the way. If you know none, compare with a transport on
  another way.
* **Without surfaces and `nothing_nearer` the growth of the equations between the points is not tested**, for
  the same reason: `CollocationReport::error_growth` is `NotTested`. The stated error belongs to the written
  value, provided the points resolve the true solution. If the given start values belong to a
  smooth solution and the true ones, within their errors, do not, the stated errors can be too
  small by any factor. The same holds for the errors of the transport itself where a solution
  falls by many orders of magnitude in a cell and rises again. The option `repeat` compares the
  values with those from more points. It does not test this, and can agree on a wrong value. With
  `nothing_nearer` the growth is tested between the points, at the price of more samples where a
  solution falls and rises; next to a zero that the source does not know nothing is tested.
* The free unknowns must suffice for the derivatives, see below.
* A relation is found only if the equations contain it. Functions that depend on
  each other by equations that are not given stay in the matrix.

## Refusals

| Message | Meaning | What to do |
| --- | --- | --- |
| the equations do not reduce unknowns to the free ones | With all equations used, the derivatives still contain the unknown that is named. The equations need not be wrong; they, or the functions, are too few. | Add equations that contain it, or make it a function of the connection with its own derivatives. |
| other rows at two random points; a denominator vanishes at a random number | An accident of the random numbers. | Another `RecordOptions::seed`. |
| the pivot of an unknown vanishes at the point of the control; the elimination divides by a number that vanishes on the whole line, or at the point of a word | The record is good, but its elimination does not exist at this point, on this line or for the lane that is named. | Leave the value of the parameter out, go another way, take another point, or record the equations in another order. |
| the record does not reproduce its equations | Something was left out that does not vanish, for example a coefficient that the first prime divides. | Use no sample of this record. Record with another seed; the same error once more is an error of the module. |
| two ways to compute the matrix do not agree | The limbs and ordinary numbers give different matrices. | An error of the module. More digits do not help. |
| an entry of the matrix is not zero, but too far below the other numbers of its elimination | Even 64 limbs do not suffice at any point that was tried. | Normalise the unknowns to similar size, or choose another line. |
| the point is too close to one where a pivot vanishes; a factor of a word is not zero, but too far below the other numbers | The same at the point of a word. | Another point, or normalised unknowns. |
| a linear system gives at most 1048576 bits | More bits were asked for, by the options of a transport or by the precision of the values in a boundary. | Fewer digits. |
| the variable is given twice | A name occurs more than once among the variables of the system. | Name it once, with all its derivatives. |
| the denominator of the derivatives by a variable is zero | It is the coefficient zero, so there are no derivatives. | Correct it. |
| a start value is not finite | A value given to `start` is infinite or no number. | Correct it. |
| the equations do not reduce the word to the free unknowns | This word contains an open unknown that does not cancel. | Exact factors, more equations with the unknown that is named, or it as a function of the connection. |
| the record did not keep an unknown for words | The word contains an unknown that `RecordOptions::words` did not name. | Record once more with its name. |
| the record does not reproduce the words modulo a prime | The control of the words failed. | Another point; if it fails there too, another seed. |

A sample that reports a pole is no refusal: a pivot or a denominator vanishes at
this point only, and the transport takes a point next to it.
