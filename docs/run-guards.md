# Guards of a run

A flow or a transport that runs for hours in steps can give a wrong value without a word: it
goes on from the state of another run, starts from values that belong to something else,
or leaves a singular power in the result. The module `guards` makes each of these an error that
names its reason. They are parts for the program that runs the flow; no engine of RustFlow uses
them by itself or changes its results.

## Which guard for which fault

| Fault | Guard | What it does |
| --- | --- | --- |
| Start values that do not solve the equations | `guards::check_start`, `StartReport::refuse_contradiction` | The rest of every equation against the size of its own function; the relations between dependent functions. |
| A singular power that is not named | `Turns::regular_part` | Needs one turn more than there are powers. Gives no value for any function if two sets of turns differ, if a turn changes nothing although a power is named, or if more good bits are claimed than the tails allow. |
| A turn whose series does not converge | `Turns::push` | Refuses it, after its tail is in the log. |
| A state from other settings, inputs or another program | `guards::StateFile` | Refuses it and names every place that differs. |

## Order of a run

1. `RunIdentity::new(&settings)` with **all** settings, then `with_file` for every input and
   `with_bytes` for the identity of the equations. It contains the SHA-256 of the running program.
2. `StateFile::load`. If there is a state, go on from it.
3. Otherwise make the start values and call `check_start` with a matrix that is computed anew at
   the start point and derivatives that are not computed from it. For functions with relations
   also `SystemSource::start` and `StartReport::refuse_contradiction`; without relations
   (`measured` is `None`) that says "nothing tested", as an error.
4. Every step: `StateFile::save`.
5. Every turn around the end point: `Turns::push`, then `StateFile::save` with the `Turns`.
6. `Turns::regular_part` with all singular powers that the functions have, and no others: if no
   function has a named power above the noise, good turns are refused too. A power with `log(x)^k`
   is named `k + 1` times. Look at the answer for every function (see below).
7. Write `StateFile::identity` and `StateFile::earlier` beside the result.

A difference that is meant, for example more orders after a stop, is accepted by its place:
`StateFile::accept("settings/start/orders")`. The old identity stays in all later states and in
`earlier()`.

## The three answers of `regular_part`

No error does not mean that every function has a value. Each one gets its own answer:

| Answer | Meaning |
| --- | --- |
| `Value` | Two sets of turns agree on it, to the bits that were asked for. |
| `NearNoise` | It is larger than the noise, but fewer bits are certain than were asked for. No number is given. |
| `BelowNoise` | It is smaller than what rounding leaves of the singular parts. It can be zero, but that is not shown. A function that is exactly zero in all vectors is here too, with minus infinity: perhaps it was never filled in. |

The noise comes from `noise_bits`: how many bits of the vectors are good, relative to the largest
size of each function. The program states it. Take the smallest of

* the bits that the largest tail of a turn leaves (a tail of `2^-300`: at most 300; more is
  refused),
* the working precision less what rounding lost on the way,
* the good bits of the start vector and of the matrix.

A second run with more bits and more orders shows how many bits of the vectors stay the same.

## What the guards do not see

* `Turns::regular_part`: **`noise_bits` is taken on trust below the bound of the tails.** If it is
  too large, for example because rounding or the start vector is worse than the tails, a turn that
  was not made can look like one that changed something. The value then contains the singular part.

* `check_start`: a factor common to all functions that depend on each other, or any other
  solution of the same equations. Only a second source of the start values shows that.
  An error of a function that shows only in the equation of a much larger one. Anything, if the
  scale is much too small or if the derivatives were computed as `A y`.
* `Turns::regular_part`: a missing power with an exponent much nearer to an integer than `eps`.
  A power that is an integer for the value of `eps` is refused if it is named, and cannot be seen
  if it is not. Without named powers, turns around nothing look like a regular function.
* `Turns::regular_part`: **the estimate of the error holds for one missing power.** Several that
  nearly cancel at small `eps`, as poles in `eps` do, show less. Error of a value of size 1 that is
  let through with 60 bits asked for:

  | Missing powers | `eps = 1/601` | `eps = 10^-9` |
  | --- | --- | --- |
  | 1 | `2^-60` | `2^-60` |
  | 2 | `2^-53.4` | `2^-32.8` |
  | 3 | `2^-46.8` | `2^-5.5` |

  Ask for `log2(1 / (2 pi |eps|))` more bits for each further power that could be missing.
* `Turns`: the tail is the number that the program gives. The series after the last turn, to the
  end point itself, has a tail of its own that the program has to judge.
* `RunIdentity`: settings that the program does not put in, shared libraries, and the machine.
  Floating-point settings that are no numbers become `null` in JSON; write them as text, like
  integers above 64 bits, which are refused. If the program read its settings into a
  `serde_json::Value` before, such an integer is rounded already.
* `StateFile`: two programs that write the same file at the same time.
* A pole of the matrix that nobody knows, between two points of a transport or a flow.
