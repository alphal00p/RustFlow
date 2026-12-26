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
    walls,          // the known singular surfaces of the functions
};
let source = SystemSource::record(&system, &RecordOptions::default())?;
source.report();                        // rows, products, entries, dependent functions
std::fs::write(path, source.to_bytes()?)?;
let source = SystemSource::from_bytes(&std::fs::read(path)?)?;

// The matrix on one line, as the transport asks for it.
let on_line = source.on_line(&line, &lanes)?;
let mut values = SampleValues::new(on_line.pattern().entries().len(), lanes.values.len(), 220)?;
let report = on_line.sample(&x, 160, &mut values)?;

// Linear combinations of unknowns at one point, for example an amplitude.
for row in source.reduce_words(&point, &lanes, &words, 160)? {
    match row {
        Ok(row) => { /* row.values[free][lane] */ }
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

## The record

`record` replaces the variables and the parameter by random residues modulo
`2^62 - 57`, at two points and two values of the parameter at once.

1. It goes through the equations in the order of the unknowns, the free ones
   as the lowest, and keeps those that the derivatives need. Dependent equations
   drop out. If the equations relate the free unknowns to each other,
   `RecordReport::dependent_free` names those that lower ones express: there is a
   smaller basis, or an equation is wrong. The matrix is then one of several, and
   right for start values that satisfy the relations.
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
compares with the entries that the program states. It runs

* at the end of `record`, at a third independent point,
* in every `on_line`, at a random point of the line,
* on request with `SystemSource::control`, at any point.

The rows that are formed once for a line are taken at another point in this
control, so a wrong mark is seen as well. The control works modulo the prime and
costs a small part of a sample. It says nothing about rounding.

## Samples

Eight values of the parameter are computed side by side. A row has one unit
(a power of two) per lane, and its entries are integers of 3 to 8 limbs of 52
bits in two's complement. The working row has one guard limb. If a sum outgrows
the unit, a larger unit is taken on the spot; if a pivot is much smaller than its
row, the row to which it is added gets a larger unit first.

The instructions of AVX-512 with IFMA are used if the processor has them. The
portable version gives the same bits, and so does any number of threads and any
grouping of the lanes. In whole samples of 3 * 10^5 to 4 * 10^6 products
at 160 good bits, five or six limbs, one product for all eight lanes took 40 to
60 ns with these instructions, everything included (measured on one core of a
server processor). The portable version is many times slower. Beyond eight limbs,
or if limbs cannot hold the numbers, the program runs with ordinary
multi-precision numbers, one lane after the other. That is slower by more than
an order of magnitude, but has no limit.

The work space of a thread stays in the line object. Its size follows from the
lifetimes of the rows and not from their number.

## Accuracy

`sample(x, bits, ..)` aims at `bits` good bits of every entry, relative to its own
size.

* The loss by cancellations is measured where a line is first used: at three
  points, in the middle and near both ends, with two lengths. The length of all
  samples follows from the larger loss and a margin of eight bits. At the first
  of these points one lane is compared with a replay in ordinary multi-precision
  numbers, which shares no arithmetic with the limbs. These points are not those
  of the transport: that would save a small part of its time, but the samples
  would then be judged by themselves.
* Every replay notes how much each pivot has lost. If one lost more than 16 bits
  beyond the measured points, for example near a false pole, the sample is
  repeated with longer numbers until two lengths agree. If that fails with twice
  the length, a pole is reported.
* An entry that is much smaller at `x` than at the measured points, for example
  near one of its zeros, may miss some bits relative to its own size.
  `SampleReport::lost_bits` states an upper estimate.

These are estimates and not bounds. The result depends on `x` and `bits` only.

An unknown whose size differs from that of the others by many orders of magnitude
makes its pivots small in every row, and each of them costs digits with limbs.
The loss is then seen, and longer numbers are used. It is better to normalise the
unknowns to similar size.

## When a transport misses its target

`CollocationReport::target_met` is false if the estimated error of some function
is above the target. The values are given all the same, with their errors in
`LaneBoundary::errors`. Three lists of the report tell the reason.

| What is too large | Reason | What to do |
| --- | --- | --- |
| `inherited` | The equations enlarge the errors of the start values. More points do not help. | Start values with `start_digits` digits; `required_start_digits` finds this number beforehand with a few samples. Or accept the stated errors. |
| `defect`, but not `last_coefficients` | Rounding, or errors of the samples. The transport has already repeated itself once with longer numbers. | More `guard_digits`. |
| `last_coefficients`, or the error *no convergence* | The solution has a singular point on the way or next to it. | Another way; more `max_cells` or `max_points` if the point is only near. |

The transport cannot see start values that are worse than stated. If the
functions depend on each other, the relations between them are a test: name the
functions in `RecordReport::dependent_free` as words, reduce them at the start
and compare.

Such functions are also a reason for slow or missing convergence. A small
violation of the relations by the start values is a solution of the matrix at
hand that the functions themselves do not have. It may be singular at false poles
on the way, where the functions are smooth, and then grows by many orders of
magnitude. The remedy is a smaller basis: record the system without the functions
in `dependent_free`, transport the others, and take the rest at the end from
`reduce_words`.

## Files

`to_bytes` writes everything that a sample needs, with a digest of the content.
`from_bytes` refuses a file with any changed bit, one from another version of the
method, and one whose numbers refer to nothing. `identity()` covers the
equations, the order, the functions, their derivatives and the walls, but not
the choices of the record: two records of one system describe the same functions.

## Limits

* Points must be real. A line through complex points is refused as unsupported.
* The denominators of the derivatives must be coefficients of the system. A zero
  of one, or of a pivot, is reported as a pole of the sample.
* The free unknowns must suffice for the derivatives, see below.

## Refusals

| Message | Meaning | What to do |
| --- | --- | --- |
| the equations do not reduce unknowns to the free ones | With all equations used, the derivatives still contain the unknown that is named. The equations need not be wrong; they, or the functions, are too few. | Add equations that contain it, or make it a function of the connection with its own derivatives. |
| other rows at two random points; a denominator vanishes at a random number | An accident of the random numbers. | Another `RecordOptions::seed`. |
| the record does not reproduce its equations | Something was left out that does not vanish. | Use no sample of this record. Record with another seed; the same error once more is an error of the module. |
| two ways to compute the matrix do not agree | The limbs and ordinary numbers give different matrices. | An error of the module. More digits do not help. |
| cancellations leave no digits of the matrix on this line | Even 48 limbs do not suffice, or a pivot vanishes everywhere on the line. | Normalise the unknowns to similar size, or choose another line. |
| cancellations leave less than the requested bits of a word | The same at one point. | Another point. |
| the equations do not reduce the word to the free unknowns | This word contains an open unknown that does not cancel. | Exact factors, more equations with the unknown that is named, or it as a function of the connection. |
| the record did not keep an unknown for words | The word contains an unknown that `RecordOptions::words` did not name. | Record once more with its name. |
| the record does not reproduce the words modulo a prime, or a pivot vanishes at the point | The control of the words failed. | Another point; if it fails there too, another seed. |

A sample that reports a pole is no refusal: a pivot or a denominator vanishes at
this point only, and the transport takes a point next to it.
