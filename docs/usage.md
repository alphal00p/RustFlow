# Library usage

The integration measure is `d^D l/(i pi^(D/2))` per loop, without an
`exp(epsilon*EulerGamma)` prefactor. All family coefficients must be exact.

```rust
use symbolica::prelude::*;
use symbolica_amflow::*;

fn tadpole() -> Result<Vec<LaurentExpansion>> {
    let family = IntegralFamily {
        name: "massive_tadpole".into(),
        loops: vec!["l".into()],
        external: vec![],
        external_gram: vec![],
        propagators: vec![Propagator::quadratic(&[1], &[], Atom::num(1), &[])?],
        physical_propagators: 1,
        epsilon: symbol!("eps"),
        dimension: 4,
    };
    solve_integrals(
        &family, &[Integral(vec![1])], &KinematicPoint::default(), 0,
        &FlowOptions::default(), &RustRedBackend::default(), &RunContext::default(),
    )
}
```

`LaurentExpansion::coefficients` is keyed by the epsilon power. Coefficients are
Symbolica `Complex<Float>` values. `verified_digits` records stability under an
independent calculation; `working_bits` records arithmetic precision.
`comparison_errors`, `validation_samples`, and `refinements` expose the evidence
used for that stability estimate. This is a numerical estimate, not an interval
arithmetic proof. The accuracy convention is relative for resolved nonzero coefficients. When
both fits have magnitude below `10^-digits`, only absolute accuracy is claimed.

For repeated evaluations, construct `PreparedFlow::new` and use
`evaluate_samples` with exact rational, nonzero epsilon values and a
`recursive::RecursiveBoundary`. A system prepared using `new_at_epsilon` belongs
to that one epsilon value. `solve_prepared` accepts a custom `BoundaryProvider`.
A `TerminalProvider` can augment recursive terminal integrals through
`RecursiveBoundary::with_terminal`.

For automatic AMF boundary matching, a reduction condition may have roots
far outside every pole of the differential equation. RustFlow still plans
the contour with all exclusions. If those roots inflate the outer radius by
more than a factor of eight, it can evaluate the infinity series farther
along that same contour. The skipped prefix stays in one half-plane outside
eight times the connection pole radius (with a minimum matching radius of
eight). The new point lies exactly on the retained segment. RustFlow checks
the matched values with 16 additional orders and 64 extra arithmetic bits
at the nominal boundary tolerance. It then fits this extended basis to the
original solution at a distinct, farther point on the same contour. It
requires that fit to reproduce both the farther point and the proposed start
at the local transport tolerance. The accepted seed comes from the original
physically matched basis. Region matching and independent regulator fits
supply the separate physical accuracy checks.
An unsuccessful numerical check retains the original start. When the
exclusions put the outer start at least 2 but fewer than 512 matching radii
out (a matching radius is the matching ratio, at least eight, times the
connection pole radius) and no candidate fits there at the sized or a lowered
ratio, RustFlow plans the candidates from 512 matching radii on the same ray,
where the sized match and one outward retreat fit. Only the candidates move:
the outer start keeps its own boundary check and path, and if no candidate is
accepted the transport starts there, exactly as without them. Starting the
transport farther out would not be equivalent: a chart's budget is absolute
for components below one, so a decaying component would carry a larger
relative error inward. Supplied
connections, spectral arms and providers that lack complete region matching
use their original matching points.

The outer start of an ordinary flow is placed where its infinity series meets
the transport's check digits: at the matching radius the check digits and the
series order size (the matching ratio above), when that is farther out than
eight times the largest pole or exclusion root, and at most 64 connection pole
radii out. An order-`N` series at `r` connection pole radii truncates at about
`r^-(N+1)`, and that error enters every transported value, the boundary
constants matched at the endpoint and every recursive parent. The recursive
children's orders follow a per-digit law sized for a matching ratio of 16
(order 83 at 93 check digits), and no nearer match fits between an outer
start at ratio 8 and a match at ratio 16, so the start used to carry that
order at ratio 8: 76 digits against 93 check digits. D2603's 65- and
66-master boundary flows then left endpoint buckets of 1e-54 against an
allowed 5e-70 that fell with the order (`log10 8` digits per order) rather
than with the working digits. From the sized start the truncation is six
digits below the check digits, about 25 digits below what ratio 8 gave. A
start twice as far out costs about 1.5 charts and the `lambda log10 2` digits
a component decaying like `eta^-lambda` loses under the absolute part of the
chart budget. The start's own boundary check is unchanged, and a flow whose
order already reaches the check digits at ratio 8 starts where it did.

A divergent bucket of the physical endpoint projection (a negative power or
a logarithm of the auxiliary mass) must cancel to the endpoint check ceiling,
`10^-e max(scale, 1)` with `e` a fifth of the working bits and `scale` the
finite part's term sum. When the reduction weights of such a bucket are much
larger than the finite part's, as with high epsilon poles at small epsilon,
the cancellation needs constants more accurate than the working precision
(`digits + guard_digits`). That accuracy comes from the boundary data and
recursive children the constants are matched from; the transport's own
tolerance and precision do not change it. Before the boundary data, an
ordinary evaluation therefore estimates, from the endpoint basis and the
weights alone, the largest `log10(F_b / F_0)` of a divergent bucket's factor
sum over the finite part's, and starts with `log10(F_b / F_0) + e - w`
arithmetic guard digits when that is positive (`w` the working digits). No
tolerance or target changes, and flows whose buckets need no more than the
working precision keep their options. A bucket that still misses its ceiling
is retried as before. The estimate never decides how an evaluation fails: a
flow without masters is not estimated, and one whose estimate fails starts
unsized and reports its own error.

A bucket within the ceiling that fails is projected again, with the same
constants, on the endpoint basis at `pt + max(pt / 2, 64)` bits (`pt` the
transport precision): an analytically zero basis entry is left at the
rounding of the recurrence that built it, and times a nonzero constant looks
like a pole. The bucket is zero if it shrank by at least half the added bits.
The fixed-width sums can leave such an entry far below its precision's
rounding: D2603's 36-master boundary flow (epsilon = -1/100000) had one of
1.36e-312 at 518 bits and 3.66e-235 at 777. Nor do their residuals shrink
steadily with the precision: its 109-master single-mass flow had one of
1.5e-458 at 518 bits and 9.0e-477 at 777, 60 bits less where the check asks
for 129. The refined bases therefore take the MPFR sums, on which that entry
was 2.2e-693 at 777 bits; the endpoint basis at `pt` keeps the fixed-width
sums. A bucket that the first refinement changed by more than a factor of
two without settling it, still within the ceiling, is projected once more at
`pt + 2 max(pt / 2, 64)` bits and is zero if it shrank by at least half the
bits added between the two refinements. A genuine entry is the same at every
precision and passes neither. Before, those buckets took a retry at 108 to
114 more working digits; the 25- and 36-master ones still failed and failed
their sample. A refined basis settles a bucket only if it has the structure
of the endpoint basis (the same columns, exponents and components at every
order and logarithm power both have); a bucket it has no term in is zero only
where it trimmed a trailing logarithm row, which the recurrence does only
once the row is certified zero. Each refined basis is admitted for the memory
budget like any other phase and charged for what it holds while the
projection reads it, and so is a full endpoint basis once built.

A definite bucket (above the noise the tolerance on every constant allows,
and cancelled through fewer than 20 digits among its terms) is a genuine
divergence, unless it lies at least 20 digits below its weights at the
largest constant. Such a bucket is an analytically zero constant matched from
transported values, which are checked at `digits + guard_digits - 10` digits
and amplified by the endpoint match: D2603's 17-master five-loop flow left a
bucket of 3.27e-67 against an allowed 1.26e-69, with nothing cancelled among
its terms. The ordinary evaluation repeats such a flow with 1.5 more working
digits per digit of the bucket's excess over its allowed noise, and 8 more (at
most 160), judging it by the first attempt's accuracy bits and check digits,
so its tolerance, ceiling and allowed noise do not change. Such buckets fall
by less than a digit per working digit: D2603's 9-, 65- and 66-master
buckets fell 0.72, 0.70 and 0.55, and a retry sized one-to-one left eight
66-master buckets 1.35 digits above their allowed noise. Its series order rises by the
recursive children's per-digit law (4/5 of an order per digit): the physical
endpoint is sized for the transport check digits at the series order, and at
the same order the retry would match nearer the endpoint, where the constants
of high-power columns are amplified more (D2603's bucket fell by 2.8 digits
for 11 added at order 80). The bucket then passes only if it
is at or below the allowed noise and fell by at least half the added digits.
Still above the allowed noise, it takes one follow-up, sized from two falls
per working digit the retry measured, `e` of its excess over the allowed
noise and `r` of the bucket itself: enough to end two digits below the
allowed noise at `e` and to fall one digit more than half the added digits at
`r`, at most 160 digits, judged again by the first attempt's thresholds. The
allowed noise scales with the weights of the bucket's terms, so it can fall
with the bucket: D2603's negligible 25- and 36-master buckets fell two digits
per working digit and stayed 66.2 and 70.0 digits above it. A bucket that
fell by at most half a digit per working digit could never pass and is
rejected at once, as is one whose excess did not shrink, and one still above
the allowed noise after the follow-up or with no retry left; its message
says that it persisted. Below
the allowed noise but fallen by less than half the added digits, it is
treated like an unresolved bucket (retried at more arithmetic precision while
a retry remains, then rejected).

An unresolved bucket that lies at least 20 digits below its weights at the
largest constant takes the evaluation's retry at more working digits (12 more
digits, the same thresholds) when first seen, where that retry is still open,
rather than a retry at more arithmetic digits. Its constants were matched from
transported values, whose accuracy the working digits set, and the working
retry raises the arithmetic precision by as many digits, so rounding falls
with it too. D2603's 9-master flow at epsilon = 1/50000 left a bucket of
1.35e-67 against an allowed 1.92e-63 that 36 more arithmetic digits did not
move, and all 27 of that flow's arithmetic retries in one D2603 run were
followed by the working retry that resolved them. The bucket then passes only
if it fell by at least half the added digits, and is rejected if it persists.
Any other unresolved bucket is first retried at more arithmetic digits; if it
stays within a factor of ten there it is not their rounding, and if it is
then suppressed and the working retry is open it takes that retry instead of
being rejected.

A definite bucket at least 20 digits below the projection's scale
(`max(scale, 1)`, the size of the finite part's terms) takes the same retry
however close it lies to its weights. It is far below anything the finite
part shows, so the retry costs less than the sample recomputation it replaces,
and the bucket is judged just as strictly. D2603's flow at epsilon = 3/100000
left a power-(-1) bucket of 2.38e-527 against an allowed 5.11e-594, only
3.3 digits below its weights. A bucket within 20 digits of both the scale and
its weights is rejected at once, as before.

If large Frobenius coefficients leave a residual in a homogeneous region
equation, the recursive provider can regenerate the infinity basis once
at higher arithmetic precision. It reuses the evaluated region values
and checks every equation in the regenerated basis at the original tolerance.

Inconsistent asymptotic boundary constraints whose largest relative residual
lies at least 20 digits below the terms of its equation are taken to be a
precision limit, not a missing region or a wrong boundary value. The ordinary
evaluation repeats such a flow once at more working digits: 1.5 per digit of
the residual's excess over the tolerance and 8 more, with the series order of
the per-digit law. Its children and region series are then planned at the higher precision,
but the new match is judged at the check digits of the attempt before, with
the same endpoint thresholds. D2603 at epsilon = 1/187500 violated 2 of 2,419
equations by a relative residual of 1.67e-68 against a tolerance of 1e-71,
and recomputed its whole sample for 44 minutes. This retry is the
evaluation's first retry at more working digits, shared with the endpoint
buckets. A residual that persists, or a match the flow cannot repeat, fails as
before. A genuine inconsistency, within 20 digits of its terms, fails at once.

When reducing at a fixed epsilon, a redundant differential system can contain
homogeneous solutions outside the physical hard/soft expansion. At multiloop
auxiliary-mass infinity, the recursive provider matches the full inventory
of region powers. A rational indicial root without a dimensional lift can
pass this check only when its matched integration constant is exactly zero.
Such roots may lie at integer distances from one another (a generic
resonance, or an accident of the sample, with logarithms): every region power,
and every lifted root, is in `Z/2 + Z eps`, and an unmatched root is in none of
those classes, so the region match sets each unmatched column's constant to
exactly zero whatever their spacings. An ambiguous lift (several dimensional
classes reaching the sampled root) still fails. The physical endpoint retains
the original dimensional-lift requirement.

For unrelated linear ODEs, construct `DifferentialSystem { variable, matrix }`,
compile at a `Precision` and parameter map, then call `transport` with supplied
`BoundaryData` and a path. `plan_path` constructs pole-avoiding paths with a
specified side of real singularities. `frobenius` constructs singular endpoint
and infinity expansions; `invert_variable` maps infinity to zero.

For several parameter samples or precision refinements, call
`system.prepare_frobenius(&context)` once, then
`prepared.evaluate(precision, &parameters, order, &context)`. The immutable
`frobenius::PreparedFrobenius` retains exact normalization, indicial exponents,
generalized eigenspaces, and leading logarithmic chains. Each evaluation owns
its numerical recurrence workspace, so an `Arc` can share the preparation
between workers. Original denominator restrictions remain visible through
`nonzero_conditions()`: a singular expansion center is allowed, but parameter
samples that annihilate an entire restriction or change the indicial resonance
pattern are rejected. Such nongeneric parameters require a separately prepared,
exactly specialized system.

`PreparedFlow` lazily shares these exact preparations at zero and infinity
across its epsilon samples and refinement attempts. Public changes to its exact
ODE matrix or variable invalidate the cached preparation; supplied declarations
also retain their existing mutation seal. Cancelled or failed preparation does
not install an entry and can be retried with a fresh context. Cancellation is
checked between exact owner operations, matrix rows, eigenspaces, and numerical
recurrence steps; a single Symbolica matrix operation remains indivisible.
Progress callbacks may request cancellation but must not reenter the same
calculation while its exact preparation is in progress.

`ReductionBackend` supports native RustRed and explicit tables. A table must
cover requested derivatives as well as initial targets. Search residuals are
candidates in a spanning basis, not certified masters: the port requires stable
exact differential closure and consistent asymptotic constraints.

Set `cache_directory` to persist prepared systems. Wrap the reducer in
`cache::CachedBackend` to persist intermediate reductions too. Entries include
source digests, exact inputs, backend settings and relevant flow options.
An incompatible or corrupt entry is an error. Cache writes are atomic.

Numerical boundary memoization identifies equivalent denominator permutations,
unused numerator slots, and family display-name changes. Symbolic system caches
retain the caller’s integral ordering.

`MassMode::{Mass, Propagator, Branch, Loop, All, Propagators}` selects the
auxiliary-mass placement. `Mass` groups equal nonzero intrinsic masses; `Branch`
chooses parallel loop-momentum directions; `Loop` uses independent branch spans,
equivalent to completing monomials of the first Symanzik polynomial. The default
`Auto` shifts all physical lines at one loop and a preferred massive line at
higher loops. Explicit modes return an error when no eligible placement exists.

`RustRedBackend::factorized` (enabled by default) selects RustRed’s exact factorized rational-polynomial
field for shared finite-corner replay. It uses the same native sources, modular
search and exact replay, and does not enable experimental reconstruction.
This path emits per-sector reduction progress, completes higher sectors before
searching lower ones, and removes exactly canceled intermediate contributions
before the next search round. For large frontiers, `max_exact_frontier` (512 by
default) instead permits extra dependency searches and postpones coefficient
substitution. Setting it to zero disables intermediate coefficient pruning;
final reductions remain exact, and unsearched nonzero contributions are errors.
Set `checkpoints` on
the backend to resume unfinished reductions after increasing a target budget;
the acceptance examples enable this alongside their ordinary reduction cache.

Use `RunContext::progress` for progress callbacks and its shared
`CancellationToken` for cooperative cancellation. Native IBP calls check
cancellation at their boundaries; the current RustRed adapter cannot interrupt
an in-progress native reduction.

See `docs/coverage.md` for the current completion status and explicit limits.

## The pole depth of the Laurent fit

`FlowOptions::epsilon_fit` chooses how automatic fits find the Laurent
coefficients (`options.epsilon_fit` in a CLI card, `epsilon_fit=` in Python's
`EvaluationOptions`). The default `EpsilonFitDesign::Narrow { pole_depth: 2 }`
(`"narrow:2"`, or `"narrow"`) fits the window `epsilon^-2..epsilon^last` on
two small grids and checks with a union fit over every power from the proven
bound (`-2` per loop) that no deeper pole was left out. Set the depth `n` of
`"narrow:n"` (1 to 64) to the deepest pole you expect: a graph with an
`epsilon^-4` pole runs fastest with `"narrow:4"`. A wrong `n` never gives a
wrong value. Too small, the first pair is rejected and a second pair fits the
window from the pole the union fit found (or the wide design takes over);
too large, the extra powers are fitted and come out zero, on somewhat larger
grids at more digits. `"wide"` fits every power from the bound. Every result
records the requested design, the bound, the accepted window (`fit_window`)
and each grid batch in `LaurentExpansion::epsilon_fit`, so a receipt shows
whether `n` was confirmed or corrected. See
[`epsilon-reconstruction.md`](epsilon-reconstruction.md) for the grids, the
acceptance conditions and the costs.

## Supplied auxiliary-mass equations

`PreparedFlow::from_supplied` accepts an `engine::SuppliedAuxiliarySystem` with
an ordered ordinary-integral basis, its closed differential matrix and target
maps, nonzero conditions, an explicit propagator deformation mask, and source
provenance. The family is specialized once with the given exact kinematic
point; the supplied matrix and maps must already belong to that point. Their
coefficients must be exact rational functions of the declared auxiliary
variable and epsilon. The declared dimension must agree with the evaluation
options.

This interface checks structure and domains, not the mathematical truth of
caller-supplied IBP identities. Unresolved map leaves are rejected. Automatic
recursive boundary generation uses the declared deformation throughout, even
when the evaluation options would otherwise choose another mass placement.
Target maps are applied before extracting the physical endpoint limit. Retained
nonzero conditions restrict the continuation path even if they canceled out of
the differential matrix; a condition annihilated by an exact epsilon sample is
an error.

Prepared supplied declarations are sealed against later mutation, and completed
sample cache keys include their matrix, basis, maps, mask, conditions, and source.
Changed declarations require preparation of a new system. The specialized
`HiggsJetIntegralSystem` exposes its associated mathematical inputs through the
read-only `basis_map()`, `canonical_system()`, and `transport()` accessors so its
boundary identity cannot be detached from those inputs. Its verified boundary
identity also includes the extracted map contents, independently of upstream
file provenance.

## Long acceptance runs

Use `two_loop_acceptance --sample 1/2700` to evaluate all four targets at one
exact nonzero epsilon, with an independent increase in working precision and
series order. This mode prints the change for each target. Omit `--sample` for
the complete Laurent reconstruction, additional sample grid, and upstream
reference comparison; a successful individual sample does not satisfy that
acceptance test.

The recorded four-target sample used the following settings (about six minutes
from an empty cache on the recorded host):

```sh
cargo run --release --example two_loop_acceptance -- \
  --sample 1/2700 --symmetry-rules --parametric-rules \
  --depth 3 --case-batch 32 --max-targets 262144 \
  --max-exact-frontier 512 --max-backward-frontier 4096
```

The default reduction budget is intended for smaller families. The
[sample report](../reports/validation/2026-10-04-paper-four-samples.json)
records the exact executable, input, precision changes, and timings. Keep the
same reduction settings and omit `--sample 1/2700` to run the complete Laurent
acceptance calculation. `--workers N` bounds simultaneous epsilon evaluations.
A fit evaluates the samples of one grid batch at once, so more workers than
the batch has samples stay idle, and fewer leave a second round: a five-loop
fit at 20 digits has 20 samples per batch, where 16 workers on the same 16
CPUs took 4 to 8 percent longer than 20 (D2947 and D2948, three runs each).
`rustflow fit-plan` and `first_fit_batch` give a batch's sample count before
the fit runs ([`cli.md`](cli.md)).
The [complete acceptance report](../reports/validation/2026-10-04-paper-two-loop-acceptance.json)
records the successful 27- and 31-point fits at 60 and 80 working digits, with
outer orders 80 and 96. All four Laurent expansions pass 20-digit stability and
the upstream recorded-precision comparison. Its elapsed time includes a warm
initial cache and additional exact-preparation workers; it is not a cold timing
for the command above.

The `two_loop_acceptance` example accepts `--cancel-file PATH`. Creating that
file requests cooperative cancellation and saves completed native search work.
Remove the file before resuming the same command. `--native-workers N` controls
concurrent native batches per epsilon sample; budget resources for the product
of this value and `--workers N`.
`--checkpoint-seconds N` sets the periodic save interval (60 by default).
Increasing it can help when individual checkpoints are several gigabytes;
cancellation and search completion still force a save. The `paper_subsector`
diagnostic also accepts `--depth N`, `--max-targets N`, and
`--max-exact-frontier N`.

## Allocator settings of multi-worker fits

On Linux with glibc, a fit with more than one sample worker returns freed
memory to the operating system while it runs: one background thread per
process, shared by every fit running at the time, calls `malloc_trim` when the
resident set has grown by 32 MiB since its last trim and at least once a
second. A trim only returns pages that no allocation uses; results never depend
on it.

The first such fit also fixes glibc's mmap threshold at 256 KiB
(`mallopt(M_MMAP_THRESHOLD)`). glibc then serves a request of at least 256 KiB
with a mapping of its own, which is unmapped when freed, unless a free chunk of
the requesting thread's arena can hold it (the request is then carved from that
chunk). Without the fixed threshold glibc raises its threshold, up to 32 MiB,
whenever a mapped block is freed, and large buffers then stay resident in the
arenas after they are freed. The setting is process-wide and stays set for the
rest of the process: a Python interpreter that loads the extension keeps it
after its first multi-worker fit, for all of its own allocations too. To keep
glibc's own behaviour, or to choose another threshold, set
`MALLOC_MMAP_THRESHOLD_` or `glibc.malloc.mmap_threshold` in `GLIBC_TUNABLES`
before the process starts: RustFlow then leaves the threshold alone.

With Symbolica's `faster_alloc` feature (mimalloc as Rust's global allocator),
Rust allocations bypass glibc; the trimmer and the threshold then act only on
allocations made through glibc's `malloc`, such as those of C libraries.

## Memory budget of multi-worker fits

The sample workers of a sampled fit share one memory budget for their heavy
phases: replays of shared reduction graphs of at least 4,096 retained nodes,
Frobenius bases held whole, the retained stream of an infinity basis,
compiles of the auxiliary-mass equation and Taylor transport (with the
storage of its charts' recurrence certificates, up to 512 MiB, which its
charts build instead of the complete residual; a chart builds a certificate
above 64 MiB only within its transport's admission, so transports outside a
fit keep that limit and build the complete residual beyond it). Each such
phase reserves an estimate of its working set before it allocates and
returns it when it ends. A phase whose estimate does not fit next to the
running ones waits, and helps with leaf searches other workers offer
meanwhile. Waiters start in order: those of workers whose work is under way
and keeps memory charged (see below) first, then the others, each in
arrival order; once no admitted phase runs, the first waiter starts
whatever its estimate, so a phase larger than the whole budget runs alone.
A tiny phase (an estimate of at most 8 MiB, such as an equation compile)
that fits next to what is reserved starts at once, past the waiters, while
such phases hold at most a 64th of the budget; it does not count as running,
so the first waiter never waits for it (D0471's 151 kB compiles waited up to
171 s behind endpoint streams that did not fit). Admission only decides when a phase runs: every phase computes the
same values whenever it runs, and a fit's results do not depend on the
budget.

The budget is read when a fit starts. A request sets it with
`FlowOptions::memory_budget` (bytes; the CLI's `options.memory_budget`
also takes a string such as `"512M"` or `"off"`, Python's `memory_budget`
keyword takes bytes); `0` admits every phase at once. Without it the
budget is `RUSTFLOW_MEMORY_BUDGET`: bytes, or a whole number with a `K`,
`M` or `G` suffix (binary units; `KB` and `KiB` mean the same); `0` or `off`
admits every phase at once. Without either, or if the variable is empty,
the budget is half the memory the process may use, at least 2 GiB and at
most 20 GiB: the least of the `memory.max` of its cgroup (v2) and of every
ancestor cgroup, or the cgroup v1 memory limits of its cgroup and every
ancestor, and the machine's `MemTotal`, read once per process. That is 10
GiB under a 20 GiB ceiling, 14 GiB under 28 GiB and 20 GiB from 40 GiB on
(a `MemoryMax` of `24G` in systemd is 24 GiB, 12 GiB of budget; one of 24 *
10^9 bytes is 22.4 GiB, 11.2 GiB of budget); where none of these can be
read, or below a 4 GiB ceiling, it is 2 GiB. The other half is left to
the memory the budget does not count (see below). A budget set this way
is still the default: like 2 GiB before, it never sizes the graph table
or the kept envelope boxes, which only a request or the variable does. The
request wins when both are set; the variable is still checked, and a value
that is set but is not such a size (`1.5G`, `unlimited`) fails the fit when
it starts with an error that names the variable, as an option that is not
a size fails the request. Each fit has its own budget: two fits that run
at once in one process each get the whole of it. The budget never changes
values, so it is left out of the options' debug form, which identifies
archived samples: samples stored under one budget are found under any other.
A fit's record names the budget it used and where it came from
(`EpsilonFitRecord::memory_budget`, `epsilon_fit.memory_budget` in a CLI
result: `request`, `environment` or `default`), and its progress log ends with
a line `memory governor (budget ...)` that counts its admissions, those that
waited and for how long, the tiny admissions that passed waiters, the most
bytes reserved at once and the most bytes charged at once, the admissions
that went past the budget, and the largest estimate of each phase.

The budget bounds the working sets of these phases, and what a flow keeps
of them across waits: the retained stream of an infinity basis stays charged
until its boundary match ends, and a full endpoint basis stays admitted
until it is dropped. The streamed physical endpoint expansion, each of its
passes at a retreated point, and the streams of further match candidates and
of check points are admitted as Frobenius streams, and the prefix and digest
they keep stay charged until the flow drops them; so do the refined
endpoint bases of a divergent power until the projection ends. The estimate
of a Frobenius basis or stream counts the coefficients it keeps (a refined
basis every order and logarithm power the endpoint basis has through the
refined orders), the resonant eliminations of its evaluation, and the
transient storage of its resonant solves, which grows with the leading
vectors of the system's widest eigenspace (about 600 MB of the 880 MB a
142-master endpoint stream at 884 bits allocates). A stream's digest fills
over its orders while that storage is taken by the resonant solves, so a
stream with a digest counts the larger of the two whole and half the
smaller (a 142-master endpoint stream with its digest allocates at most
951 MB; D0471's were estimated at 1.20 GB as a sum and are at 1.01 GB). A worker that is idle, or
blocked on work other workers do, evaluates eigenspaces of another worker's
fixed-width Frobenius basis ahead of it only while the budget has room for
its resonant eliminations and solves and its recording, and leaves them to that
worker otherwise; what it keeps stays charged until that worker has handed
it on. The exact preparations and other state a flow keeps while its
recursive boundary children run, the fit's retained graphs and the search
memos of graph builds stay outside it, and so does memory C libraries
allocate (MPFR limbs are counted in the estimates of the phases that make
them). The process's peak is therefore the memory held at that time plus
about the budget: admissions nested in another, and charges, may go past it
(the progress line reports the most bytes reserved). Once what is charged
reaches the budget by itself, no estimate fits next to it and the governed
phases run one at a time, each starting when no other runs: a budget far
below what a fit's flows keep costs wall time, never values, and shows only
in the waits of the progress line. Work under way goes first so that new
work cannot bring this about: D0471's sixteen 142-master flows, admitted in
arrival order, each took its endpoint stream and then waited for its refined
basis with its prefix and digest charged, until those charges alone filled
the budget (the progress line counts the admissions queued ahead). On the 16-worker D186
and D187 fits the memory outside the governed phases sets the peak, and
budgets from 256 MiB to unlimited give the same peak within the run-to-run
spread; smaller budgets only add waiting.

## External Higgs-plus-jet mathematics

Published Higgs-plus-jet inputs are fetched separately from the library. Before
constructing the published system or form-factor objects in a notebook, use:

```python
from symbolica.community.hep.integration import load_higgs_jet_data
await load_higgs_jet_data(form_factors=True)
```

Native Python and browser/WASM use the same asynchronous API. Downloads use an
immutable Git revision; the library verifies BLAKE3 hashes before accepting any
payload. Validated files are cached by hash. With `form_factors=False`, the large
coefficient document is not downloaded. General reduction and transport do not
need these example inputs.

Rust callers can provide documents with `gg_hg::data::install`, or explicitly set
`RUSTFLOW_HIGGS_JET_DATA_DIR` to a directory containing the matching JSON files.
Mathematical fingerprints retain their existing values; authenticated inputs
protect boundary-cache identities. Integration tests install repository fixtures
through the same authenticated API; production builds do not embed them.
