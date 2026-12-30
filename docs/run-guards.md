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
| A singular power that is not named | `Turns::regular_part` | Needs one turn more than there are powers, and gives no value for any function if two sets of turns differ. |
| A turn whose series does not converge | `Turns::push` | Refuses it, after its tail is in the log. |
| A state from other settings, inputs or another program | `guards::StateFile` | Refuses it and names every place that differs. |

## Order of a run

1. `RunIdentity::new(&settings)` with **all** settings, then `with_file` for every input and
   `with_bytes` for the identity of the equations. It contains the SHA-256 of the running program.
2. `StateFile::load`. If there is a state, go on from it.
3. Otherwise make the start values and call `check_start` with a matrix that is computed anew at
   the start point. For functions with relations also `SystemSource::start` and
   `StartReport::refuse_contradiction`.
4. Every step: `StateFile::save`.
5. Every turn around the end point: `Turns::push`, then `StateFile::save` with the `Turns`.
6. `Turns::regular_part` with all singular powers. A power with `log(x)^k` is named `k + 1` times.
7. Write `StateFile::identity` and `StateFile::earlier` beside the result.

A difference that is meant, for example more orders after a stop, is accepted by its place:
`StateFile::accept("settings/start/orders")`. The old identity stays in all later states and in
`earlier()`.

## What the guards do not see

* `check_start`: a factor common to all functions that depend on each other, or any other
  solution of the same equations. Only a second source of the start values shows that.
* `Turns::regular_part`: a missing power with an exponent much nearer to an integer than `eps`.
  The error is estimated as if the missing power were `x^eps`. A power that is an integer for the
  value of `eps` is refused if it is named, and cannot be seen if it is not.
* `Turns`: the tail is the number that the program gives. The series after the last turn, to the
  end point itself, has a tail of its own that the program has to judge.
* `RunIdentity`: settings that the program does not put in, shared libraries, and the machine.
  Floating-point settings that are no numbers become `null` in JSON; write them as text.
* `StateFile`: two programs that write the same file at the same time.
* A pole of the matrix that nobody knows, between two points of a transport or a flow.
