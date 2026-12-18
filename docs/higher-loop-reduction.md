# Reduction above four loops

What changes in the native reduction when a family has more loops than the
four-loop graphs (D186, D187) the shared graphs and search memos were tuned
on, and which settings lift each limit.

## Scalar-product slots and the arity registry

A family's slot count is its number of lines plus irreducible numerators. A
vacuum family of L loops has L(L+1)/2 slots: 10 at four loops, 15 at five,
21 at six. The native solver is monomorphised per slot count, and RustRed
compiles one dispatch entry per count in its arity registry. The default
registry is 1-16, so five-loop vacuum families (15 slots) run in the default
build and six-loop families (21 slots) do not.

The registry is fixed when RustRed is built; it is not a run-time option. A
family outside it fails with `Error::Unsupported` naming the compiled counts,
the received count and both switches that lift it:

```text
native runtime was compiled for [1, ..., 16] scalar-product slots; received 21.
Rebuild with the cargo feature runtime-arity-selection and
RUSTRED_RUNTIME_ARITIES=1,...,16,21 in the build environment
```

To build a six-loop-capable binary, enable RustFlow's
`runtime-arity-selection` feature (it forwards to RustRed's) and list the
counts as a comma-separated build variable, for example

```text
RUSTRED_RUNTIME_ARITIES=1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,21 \
  cargo build --release --features automatic,runtime-arity-selection
```

RustRed accepts counts up to 32 (`MAX_CAMPAIGN_ARITY`); without the feature
the variable is rejected at build time. `rustred::compiled_runtime_arities()`
reports the registry of a build, and the reduction identity records it, so
caches written by builds with different registries do not mix.
Both backends report it: the native solver and the plain RustRed bridge
(`factorized: false`) return the same message. `tests/native_arity.rs`
reduces a five-loop (15-slot) and a six-loop (21-slot) tadpole product when
the build has those counts and checks the error text when it does not.

Measured on the production driver (`eqcd-rustflow-matched-v4`, release, 16
jobs, a busy 384-CPU host): the default registry gives a 1,161,228,904-byte
binary. With the feature and 1-16 the two recompiled crates (RustRed core
and RustFlow) take 604 s and the binary is the same size; adding 21 takes
665 s and 1,188,232,808 bytes (+27 MB, +2.3 %); 1-21 takes 688 s and
1,287,242,320 bytes (+126 MB, +10.9 %). The default stays 1-16: no six-loop
input exists yet, and a six-loop binary is one build variable away.

## RHS closure limit

A native search fails with a resource limit when its searched and pending
integrals together exceed `max_targets` (the request option
`reduction_targets`; 65,536 in the five-loop production request, 262,144 in
the four-loop recipe). The error names the cap, how many integrals were
searched, how many are pending and in which sectors, for example (D1992)

```text
Laporta RHS closure exceeds max_targets=65536: 62759 integrals searched and
48855 pending (32092 at 7 lines in 34 sectors, 16763 at 6 lines in 12
sectors); raise max_targets (request option reduction_targets) to search a
larger closure
```

Every sample of a fit needs the same family graph, and any sample's failure
fails the evaluation, so the shared graph table remembers a fresh search that
hit the limit: a later request of the same or more targets on another fiber
returns the same error, marked "not searched again", without searching. A
failed extension is not remembered, since it also searched the earlier
graph's closure. Before, each of the 16 sample workers repeated the failing
search in turn; under the fit lock D1992 failed after 208.8 s and 844 CPU
seconds, and now fails after 80.0 s and 651 CPU seconds with one search and
15 answered repeats (D2302: 862 s before in an unlocked run, 347 s now).

## Sector symmetries without cut lines

The automorphism search of `symmetry_rules` maps a family onto itself
through its external momenta, so it finds nothing in a vacuum family, and
before this change every vacuum family ran without sector symmetries: the
equivalent subsectors of a graph were searched one by one, and their masters
were all kept. RustRed's sector census classifies the nonzero subsectors of
the physical top sector by the canonical graph of each sector (including
external-momentum families without cut lines) and keeps, for
every member that is not its class representative, an exactly verified
loop-momentum map onto the representative (unit Jacobian, lines mapped by a
bijection, constants included).

With `symmetry_rules` on, the native solve now runs the census for every
family without cut lines and routes an integral of a non-representative
sector onto its representative through that map. The representative is the
easiest member under the solver's default order, and a route is installed
only when every transported term is easier than the integral it replaces,
so routes never cycle. Each solve prints one line, either

```text
sector census: 41 nonzero sectors in 23 classes in 1290 ms
```

or `sector census unavailable: <reason>` when the census fails or does not
apply (it then routes nothing). Equivalent sectors have equally many lines,
so when no two nonzero sectors (by the solve's own zero census) share a line
count, the census is not built and the solve prints
`sector census skipped: no two nonzero sectors have the same number of
lines`. A census analyzes every subsector again; on D2937's nine one-sector
families it cost 3 to 103 ms each, 0.4 s of a 3.5 s run. Families above 16 physical lines (vacuum
graphs have at most 3L-3 lines: 12 at five loops, 15 at six) report the bound
instead of building the 2^lines representative order. The cache identities
change (`symmetry-v1:sector-routes-v1`), so stage caches and shared graphs
written without routes are not reused.

The routes identify equivalent masters. Measured (leaves of the main graph):
D186 70 to 10, D2302 32 to 18, D2947 4 to 3. They also change the closure:
D1992's pending seven-line integrals fall into 11 sectors instead of 34, and
its main closure ends at 246,328 rules instead of exceeding 290,000; D2302's
grows from 83,632 to 158,097 rules, because a routed six-line integral with
numerators expands into many terms across the nine numerator slots of a
six-line sector at 15 slots. Four-loop coefficients change within their
verified digits (the nonzero ones of D186 agree with the earlier build to 31
and 40 digits, D187's to 34 and 46; both verified to 20).

## Frontier pruning in raw builds

Between line levels a search continues only from the integrals that the
targets' reductions still contain (the support of the frontier); the rest of
the structural frontier is left unsearched. `max_exact_frontier` (512) bounds
the frontiers whose coefficients are expanded exactly. Raw builds (the shared
graphs of sampled runs) decide the support from finite-field images on their
fiber instead, at a cost that follows the rule graph rather than the frontier,
but they used to share the bound: every frontier above 512 integrals was
searched whole. Five-loop graphs pass 512 at almost every level (D2302's
7-to-6-line frontier holds 29,554 integrals, D1992's run to 41,050), so most
of their closures came from unpruned frontiers.

Raw builds now prune every frontier by its support whenever the images
exist; the bound still applies to exact expansion, and `max_exact_frontier:
0` still disables pruning. The reduction identity carries
`raw-frontier-support-v1`. Measured on D2302 (unlocked, 262,144 targets): the
main graph closes at 83,632 rules instead of 101,291 with the same 32
masters. With sector routes enabled, four-loop coefficients are bit-identical
with and without raw frontier pruning; without sector routes, D187's nonzero
parts agree to 62 digits (beyond the 20 verified digits).

## Memory budget, shared graph table and front-end cache

A fit's memory budget (the request's `memory_budget`, else
`RUSTFLOW_MEMORY_BUDGET`, else half the memory the process may use, at least
2 GiB and at most 20 GiB) admits its heavy phases, and when the request or the
environment sets it below 4 GiB it also sizes the fit's table of shared
symbolic graphs (`symbolic_dag::table_limits`): one concurrent raw search per
512 MiB of the budget (at least one, at most four) and a retained-graph budget
equal to the budget, clamped to 256 MiB to 4 GiB. With the default budget,
whatever its size, with `off`/`0`, or with 4 GiB or more, the table keeps
four searches and 4 GiB. Only scheduling and eviction change; every graph
computes the same values.

Each family's front-end cache (`native::FamilyCache`: source system, zero
census, symmetry bank and census, recorded sector row counts) is charged to
the table with the family's search memo, at the estimate it was inserted with,
and is cleared whole (row counts and the latest phase times included) when
that memo is shed for the memo budget, when the table releases its idle
memos, and when the family's graph is evicted. A family searched again after
that rebuilds its front end. Lazy fixed rays (`RUSTFLOW_LAZY_RAYS=1`) stay off
by default: they move D187's fitted ε^-1 and ε^0 in their last digits.

## Bounded closure (`envelope`)

The level loop reduces its targets by searching every integral on the
right-hand side of a rule it found, level by level. On five-loop families that
closure reaches 10^5 integrals although the targets reduce onto a few dozen:
D2302's main graph searched 158,097 rules' worth of integrals (710 s) to reduce
six targets onto 18 masters. `RustRedBackend::envelope` (the request option
`reduction_envelope`, off by default) instead reduces each uncut native call's
targets first over one fixed seed box, and starts the level loop from the
integrals the targets reduce onto.

The seeds are every nonzero subsector of the targets' sectors, with at most
`dots` more dots and `rank` more numerator powers than the targets have. The
box's IBP rows are evaluated modulo a 61-bit prime at a fixed pseudo-random
point of every parameter and eliminated harder integrals first, in the order
of the sector solvers (bubble permutations included). The pivots the targets
reach, and every pivot used in forming them, are then eliminated again
exactly, over rational functions of the parameters, in the same order; each
exact pivot must have the modular lead and evaluate to the modular row. Any
difference, a vanishing exact row, a term without a modular image, a row
leaving the targets' subsectors, or a box with more than `max_equations`
equations (8,000,000) declines the envelope, and the closure runs as before.

The elimination keeps every pivot once, in an arena of 12 bytes per entry
(column and value, no allocation per pivot), and reduces a row in a sparse
accumulator: dense values over all columns with a three-level bitset of the
columns the row touched. Subtracting a pivot then costs the pivot's own length,
not the row's, and the row is written back sorted once. Rows are first
described by (lead, length, seed, source row) only, sorted easiest lead first
and shorter rows first, and instantiated one window of 32,768 rows at a time.
The pivots, their rows and the row each came from are bit-identical to the
elimination one row after the other with the earlier merge-copy reduction
(checked on random systems for windows from one row to all, and on D2302's
327,625-row and D1992's 993,775-row boxes).

Boxes of 50,000 rows or more are eliminated in parallel rounds. Rows come
easiest lead first, and reducing a row only moves its lead to easier
integrals. Each round walks the window's pending rows in order: while every
earlier row is final, up to 32 rows are reduced on the spot and become pivots,
as one row after the other would; after that, a row whose lead has no pivot
becomes that pivot if its lead is below the current lead of every earlier
pending row (none of those can end there); every other row whose lead has a
pivot is then reduced in parallel as far as the table allows. Every pivot a row
meets was formed by an earlier row, so it meets exactly the pivots it meets one
row after the other. The threads are the native pool, or within a fit one
process-wide pool of the fit's size. The stage line gives the pivot pass's
time, its row operations, the share done in parallel rounds, the rounds, the
pivot entries and the bytes the elimination holds.

The formation of a pivot (the pivots its row was reduced by) is not stored.
The exact replay recomputes it for the pivots it needs only, by reducing each
one's row again against the final table up to its own lead: pivots are written
once, so the row meets the same pivots in the same order. The replay then runs
by formation depth, one depth in parallel, follows each row's modular formation
(a different exact path declines the envelope), and frees every exact helper
row after its last use.

The exact pivots become ordinary rules. Their leaves with a nonzero
coefficient are searched by the level loop like any other integral, so a box
that is too small costs time, never correctness, and the final replays still
require every leaf to be a searched integral. An extension of an earlier
graph (the derivatives of its targets) keeps the rules and searched masters it
holds and adds the envelope's rules only for unvisited integrals without one.

A leaf outside the box (a row of a seed reached it), or one in a target's own
sector on a nonzero face of the box, shows that the box is too small; with
`widenings` the box grows by one dot or one rank, as the leaves require, and is
solved again, unless the next box exceeds `max_equations`. With `masters`, the
final box is solved once more with one more dot, and the leaves strictly
inside that box which were leaves of the smaller box too, and which symmetry
does not map, are kept as masters without the level loop's sector search; the
rules come from the larger box. A leaf that a larger search would reduce then
stays in the basis: reduction and flow remain exact, only the basis is larger
than it need be. The check matters because derivatives add dots, and a
reducible leaf kept as a master brings its derivatives into the basis: without
it, D2302's boundary family `amflow_boundary_single_mass_child#6e83bd45e436`
reached a differential-equation basis of 62 masters instead of 45, and the
exact Frobenius normalization of that system did not end in the 28 minutes
left before the run's limit.
Each call prints one line, for example

```text
envelope dots <= 2, rank <= 1: 6 targets, 13105 seeds over 41 sectors, 327625
equations (3450749 entries), 209116 unknowns, 187793 pivots; 9697 rules (136565
terms) from 41891 exact rows; 31 leaves with a nonzero coefficient, 0 outside
the box, 0 on its face in the targets' sectors; elimination 4.8 s (pivots 3.9 s,
90974709 row operations, 95% in parallel), exact rows 22.4 s (252 rounds,
2177891 pivot entries, 58 MB held; 40 exact depths); 31 integrals enter the
level loop, 31.3 s in all
```

(D2302's `masters` check box; the parenthesis counts the elimination's
parallel rounds, the pivot entries and bytes it held, and the formation depths
of the exact replay; later versions add the formation's seconds and the
helper threads the replay started beside its caller's, `formation T s, H
helper threads`)

The exact replay runs on its caller's thread and helper threads of its own,
and so does the conversion of its rules into the frontier cache
(`native insert: ...`). A call reserves its helpers from one process-wide
count of threads working beside the envelopes' callers, which also counts
the envelope pool's threads a call's parallel elimination occupies; the
count stays within one fewer than the call's workers (in a fit, the fit's
workers) and the CPUs the process may use. A call starts as many helpers as
are free, and its threads start more as threads come free while they have
work for them; a helper returns its thread when it ends.

or `envelope declined, the closure reduces the targets: <reason>`, plus
`envelope widened from ...`, `envelope not widened from ...` (which ends with
the outside leaves by (lines, dots, rank), e.g. `; outside by (lines, dots,
rank): (8, 1, 0) x 22, (9, 1, 0) x 18, ...`) and
`envelope: N leaves inside its box kept as masters without a sector search`
where they apply. The reduction identity and native checkpoint stage keys carry
`envelope-v1=<dots>,<rank>,<widenings>,<max_equations>[,masters][,per-sector][,outliers=<targets>,<per_mille>,<equations>]`
(the outlier thresholds below only when they differ from their defaults).

Eliminated boxes are kept between the calls of one process, up to 1 GiB of
them (least recently used out first; a 2,057,880-row box of D2302 holds about
0.3 GB), or half the fit's memory budget when the request or
`RUSTFLOW_MEMORY_BUDGET` sets one below 2 GiB (the default budget never
bounds them, whatever its size); every kept box is dropped when
the fit's table of symbolic graphs sheds memory (idle search memos or graphs).
A later call on the same family (the same source rows and zero sectors, hashed
by streaming the rows' debug form; that form numbers the parameters instead of
naming them, so two families that differ only in their symbols' names share
boxes, which is sound: a box is the modular elimination of the very same rows,
and every call replays its own exact rows) that needs the very same box, over the same
sectors and bounds and with every sector ordered as its own solvers order it,
reuses it as it is (`envelope: reusing the box ...`): that is the elimination
it would do itself, so rules and leaves are unchanged. D2302's boundary family
solves its 1,228,920-row box twice, for two target sets. A box is kept only
once its exact replay succeeded. A box eliminated in other sector orders (with
`bubble_subloops` on where this call has it off, or the reverse) is never
reused or extended: its pivots descend in their own order, which need not be
this call's, and a box being extended in another order declines the envelope
(Review W, B1; test `a_box_kept_with_bubble_orders_is_not_reused_without_them`).

Within a fit, each elimination pass and each formation pass of the exact
replay is admitted by the fit's memory governor (`governor::admit_build`) with
an estimate of its pivot table (12 bytes per entry of the rows), one sparse
accumulator per worker and its column maps; it is asked on the thread that
offers the pass's work and held only while that work runs, so it never waits
inside another governed wait. The exact replay checks for cancellation before
every row and every 64 subtractions of a row.

With `per_sector`, every sector has its own bounds on dots and rank:
* the first box bounds each sector by the most dots and the most rank of the
  targets in it and in its supersectors, plus `dots` and `rank`
  (`tight_budgets`), raised along symmetry routes to the routed sectors'
  representatives, instead of every target's bounds in every sector;
* a few targets of a rank above the others would raise every sector below
  them to their rank (`D0434` part0: one rank-4 target of 711 makes 724,325
  equations, which the others need 264,225 of). Tier by tier from the top
  rank (while it is at least 2), a tier is left out of the box if it and
  the tiers left before are at most `outlier_targets` targets (default 8), or
  `outlier_per_mille` per mille of them (default 20) if that is more, some
  target remains, and the box without it either fits `max_equations` where
  the box with it does not, or has at most half the equations of a box of at
  least `outlier_equations` (default 400,000); `outlier_targets` and
  `outlier_per_mille` both 0 leave no target. The call prints `envelope: N of
  M targets, of rank R and more, e.g. ..., are left out of the box, for an
  extension of it by their rectangles once its rules are made: the box of the
  others has E equations, of all F, of these alone A`.

  Once the box's rules are made, the left targets are reduced over an
  extension of the box's own eliminated state by their rectangles (E7.4,
  `rectangle_seeds`, `reduce_outliers`). In each seeded sector below an
  outlier (as `tight_budgets` bounds it), or representing a routed sector
  below it, the extension seeds the numerators of rank above the sector's
  held rank up to the outlier's, each slot within the outlier's own power
  there and at least one, at the dots the sector holds: on `D0434` part0 the
  target `[1 x 12, 0, -4, 0]` has the rectangle `(1, 4, 1)` on its three
  irreducible numerators, 4 of the 15 numerators of rank 4 in its sector
  (`(0, 4, 0)`, `(1, 3, 0)`, `(0, 3, 1)`, `(1, 2, 1)`). The numerators of its
  rank outside the rectangle may lead the rows that would reduce it: while an
  outlier leads no pivot of the extended box, the rectangles widen by one on
  every slot (and are extended again), up to the outlier's whole rank, the
  box of E6b's Option B below, or `max_equations`. (The level sunrise's
  `[1, 1, 1, -2, -1]` above rank 1 leads no pivot in its rectangle `(2, 1)`
  and does once widened by one: 2,484 equations against 2,760 for its whole
  rank.) The outliers' rules then come from the F_p reconstruction or the
  exact replay of their own structural pivots
  (`reconstruct::exact_or_reconstructed`, which declines an exact replay that
  would not fit in memory), are merged with the box's (a pivot of the box
  keeps the box's rule), and their leaves outside the box's join the call's
  leaves for the level loop, once those outside the box or on its face at
  most at its rank have been settled inside it (below). The extension is undone whatever its outcome
  (`IncrementalEnvelope::mark`, `rollback`), so the box kept for later calls
  holds none of its higher-rank rows; a declined extension (above
  `max_equations`, rows leaving the sectors, no outlier leading a pivot at
  the whole rank, or a declined formation or replay) leaves the outliers to
  the level loop as before: such a target gets no rule and stays pending;
  its sector keeps its parametric search, which the envelope's leftover
  leaves skip on sectors whose batches go to the parallel sector search
  (`parametric_skips`, below), so the level loop reduces it as without an
  envelope (test
  `a_rank_outlier_is_reduced_over_its_rectangle_or_left_to_the_level_loop`).
  The call prints a line per extension, `envelope: the outliers'
  rectangles[ widened by W]: S seeds in K sectors, E equations; R -> R' rows
  over U -> U' unknowns, eliminated in T s`, and `envelope: N of M outliers
  reduced over an extension of the box by their rectangles (S seeds, widened
  by W, E equations, R rows; elimination T s), Q rules by F_p reconstruction
  (...) (F rows, D depths), L leaves, T s in all, O of them not the box's;
  outside by (lines, dots, rank): ...` or `envelope: the outliers' extension
  of the box declined (<why>); N targets of rank R and more go to the level
  loop`.

  The outliers' leaves that are not the box's, at most at its rank, outside
  it or on its face (judged by the bounds the box's own leaves are judged
  by), in seeded sectors, are then settled inside the box, as its own leaves
  are (`settle_outlier_leaves`), before the level loop gets them. Once the
  outliers' extension is undone, the box (its own state: on `D0434` part0
  430,500 rows, not the extension's 657,380) takes own-rank leaf rectangles
  of those leaves (`leaf_rectangles`, E6.4a), seeded beside the bounds it
  holds, for up to three rounds (`SETTLE_ROUNDS`) within `max_equations`,
  each round taken only if fewer leaves then go to the level loop (else
  undone); a round's leaves still outside, not checked, take rectangles of
  their own in the next. A round whose rectangles together would exceed
  `max_equations` takes its leaves cheapest first (E11, `cheapest_first`):
  by the seeds each leaf's rectangle adds alone, ties in the leaves' order,
  the longest such prefix whose rectangles fit together; the other leaves
  stay open (before E11 the round was given up): a later round, taken only
  when this one seeds new leaves, tries them again, and otherwise they go to
  the level loop. Each leaf it takes is judged as before, and a leaf left
  open is checked only if the rectangles taken hold its own. On `D2096` the
  20 rank-3 outliers' rules reached 39 leaves that are not the box's, and
  the 38 at most at its rank needed 898,521 seeds (22.9 M equations)
  together; cheapest first, 26 of them fit in 56,101 seeds, 1,825,600
  equations with the box (Diag E11). In the E11 run (`1327f39f`) the round
  took 24 of the 38 in 78,460 seeds, 2,384,575 equations and 556.6 s; 23 of
  them were reduced, 38 -> 14 leaves went to the level loop, and no second
  round was taken, since the 14 are leaves it left open. The leaves the
  rectangles reduce get their rules from the F_p reconstruction or the exact
  replay of the extended box
  (`reconstruct::exact_or_reconstructed`), merged with the box's (the box's
  rule wins on a shared pivot); a pivot these rules reduce, a leaf of the
  box among them, is then neither a leaf nor a presumed master. With
  `masters`, a leaf not the box's that its rectangle checked one dot beyond
  at its own rank is kept as a master without a sector search, as the box's
  leaf rectangles keep theirs; no leaf is kept unchecked. The rectangles are
  undone before the box is kept. On the level sunrises the outlier
  `[1, 1, 1, -2, -2]` beside `[1, 1, 1, 0, 0]` reaches three such leaves,
  the sunrises' masters there, all checked and kept (test
  `an_outliers_leaves_at_the_box_rank_are_settled_inside_the_box`). On
  `D0434` part0 the outlier reached 21 leaves outside the box's 19, 20 of
  them with a dot on 8 and 9 lines, and the level loop's sector searches
  reduced them onto 109 integrals of 8 lines, 1,007 of 7 and 3,753 to 5,446
  visited, with exact rows over 70 to 129 depths that did not finish in
  2,400 s (E7a). The call prints `envelope: the outliers' N leaves outside
  the box or on its face settled inside it by leaf rectangles at their own
  rank (round 1: S seeds in K sectors, E equations, T s; A -> B leaves for
  the level loop, C checked by their rectangles; ...; R rounds, S seeds, R'
  rows): Q of them reduced, <rules>; C leaves not the box's checked by their
  rectangles, B go to the level loop; T s in all` and a histogram of the
  leaves going on, or `envelope: the outliers' N leaves outside the box or
  on its face are not settled inside it (<why>); they go to the level
  loop`. A round that took its leaves cheapest first starts `round K:
  cheapest first, the rectangles of P of Q leaves (all Q: S seeds, E
  equations, above max_equations = M), ...` (tests
  `cheapest_first_takes_the_longest_prefix_of_the_cheapest_leaves_that_fits`,
  `a_settlement_above_its_bound_takes_the_cheapest_leaves_that_fit`).

  E7.4's size probe on `D0434` part0 (4 workers, the box at dots <= 0,
  rank <= 3): the rectangle reduces the outlier unwidened, 5,089 seeds in 99
  sectors, 418,675 equations, 430,500 -> 657,380 rows over 401,820 ->
  637,276 unknowns, eliminated in 36.8 s; a formation of 460,094 rows over 54
  depths (1.2e9 work), whose exact replay (340,970 structural pivots, 35.9
  GB) would not fit the 28 GB ceiling; F_p at 15.9 s a pass on 4 workers,
  Thiele lengths 53/10, 3 primes and 516 points (622 priced), 1,073 s of
  reconstruction and 1,114 s in all, at an 8.5 GB peak. Its 40 leaves (the
  same 40 as Option B's) hold 21 outside the box's 19: 18 with one dot on 9
  lines, 2 on 8 lines and the 12-line corner, which go to the level loop.
  (Tried and rejected in E5b, preserved at the tag
  `radical2/e5b-outlier-extension`: reducing the left targets over an
  extension of the box's own state by their own bounds, the outlier's whole
  rank in every sector below it (Option B). On `D0434` part0 the extension
  eliminated 718,631 rows in about 295 s, and its one rank-4 target then
  reached 40 leaves through a formation of 698,272 rows over 75 depths, whose
  exact replay, estimated at 106.9 GB, would not fit the 28 GB ceiling, nor
  its F_p reconstruction (Thiele lengths at least [23, 10], at least 1,839 s)
  the limit. It declined 10 min after the box's rules at a 21.2 GB peak, and
  the level loop then ran the reference's searches and cascade 10 min later.
  Revived in E6b beside the numerator fits, preserved at the tag
  `radical2/e6b-outlier-extension`: the extension then took the target's F_p
  reconstruction, whose formation of 706,437 rows over 75 depths (6.4e9
  work) measured 49.6 s a pass against 25.9 s priced, so the run timed out in
  it, 34 min after the box's rules.)

  Not done (E7.4): a depth budget on the level loop's exact replays. A
  parallel sector search (`reduce_sector`) replays the formation of its
  reached cases exactly, and that replay grows about 1.16x per formation
  depth (D0434's level loop: 45 depths 10 s, 55 depths 39 s, 65 depths
  182 s; a search of about 80 depths that never returned). A budget of about
  45 depths could only decline such a search to RustRed's own search, which
  eliminates as exactly and as deep, or route it to an F_p reconstruction
  onto the envelope's leaves, which the sector search does not have; the
  rectangles take D0434's outlier out of the level loop instead, which is
  what handed it those searches (311 tail integrals on 11 lines);
* a box is widened only in the sectors of the leaves outside it or on a
  nonzero face of it, in any sector, and in their subsectors, each as far as
  its leaves need (the leaf one dot or one rank inside). A sector's rows reach
  its subsectors with its own dots and rank: with the subsectors left behind,
  D2302's widened check box (344,850 equations, dots <= 3 in 26 sectors) ran
  out of a 3,600 s limit in its exact replay, while the global box of
  1,094,500 equations with dots <= 3 everywhere replays its 38,931 exact rows
  in 1.9 s. With the subsectors, the widened check box has 668,950 equations
  (pivots 10.2 s, 54,093 exact rows in 62.7 s);
* the `masters` check is bounded by the leaves themselves. A derivative adds
  a dot and keeps the rank, so a leaf with fewer dots than its sector's bound
  already has its check (one dot above it, at its rank) inside the box. Only
  a leaf on its sector's dots face, strictly inside the rank bound and not in
  a routed sector, adds seeds: its sector and those of its subsectors below
  its dots + 1 get the rectangle `dots + 1` by its own rank (the largest such
  rank in a sector), and a routed sector's rectangle goes to its
  representative and its subsectors as its bounds do. Only the seeds of these
  rectangles outside the box are eliminated, on top of the box's pivots; the
  check prints `envelope: checking its N leaves one dot above each, at its own
  rank (E equations, M new in S sectors) before keeping any as masters`.
  A check that leaves more leaves outside its box than the box before it
  left outside its own is not taken (`D2603` part0: 72 leaves outside before
  the check and 104 after, most of them with two dots, which the level loop
  would search with their derivatives in every later round): its extension
  is rolled back (`IncrementalEnvelope::rollback`: its pivots, rows, seeds,
  route rows and the columns it introduced go, and the capacity they grew is
  released), the leaves before it are the call's leaves, and those of them
  that the check's reduction leaves too (the dot check's, and a taken rank-1
  check's: when the dot check adds no seed to the box, only the rank-1
  check tells its leaves from those before it), inside its box and off its
  faces, are kept as masters; the others go to the level loop, which
  searches them without the leaves kept beside them, so it may leave one
  that the undone check's rows reduce as a residual; the box kept for later calls is the box before the
  check (`envelope: masters check not taken: ...; the check is undone, and K
  of the L leaves before it are kept as masters`);
  Rows of supersectors' seeds can reach a leaf too, so this check is a
  weaker, conservative filter, not equivalent to the global check: a leaf
  that the global check box would reduce through a supersector's rows may be
  kept as a master. That only enlarges the basis; reductions and flows stay
  exact;
* a widening or check is counted as it will be eliminated: its bounds are
  raised along the routes before its seed rows are counted, and one whose
  seed rows exceed `max_equations`, or whose extension declines (rows
  reaching outside the sectors, routes past `max_routes`), is not taken: its
  extension is rolled back and the box before it stands. Only the first box
  declines the envelope;
* a `per_sector` box with rank outliers (above) widens only if the widened
  box and the outliers' extension of it fit `max_equations` together (E11,
  Fix 1). The outliers' rectangles take the dots each sector holds
  (`rectangle_seeds`), so a widening grows them as well: on `D2096` (Wave
  8) 31 one-dot leaves outside its first box of 126,450 equations widened
  401 sectors from dots 0 to 2, a box of 2,891,625 equations that took
  968 s to eliminate, and its 20 rank-3 outliers' rectangles grew from
  6,283 seeds to 157,160, an extension of 6,826,775 equations, which
  declined; the outliers then went to a level loop that did not converge
  in the hour. Counted together (2,891,625 + 3,929,000 > 3 M), the widening
  is refused, the leaf rectangles below take 416,925 equations, and the
  envelope reduced all 20 outliers in 605 s at 8 workers with a peak of 4.43
  GB (Diag E11). In the E11 run (`1327f39f`, 16 workers) the widening was
  refused twice (6,820,625, then 4,179,825 equations in all), the leaf
  rectangles took 416,925 equations in 40.0 s, and all 20 outliers were
  reduced over 580,150 equations in 194.5 s. The line then reads `envelope
  not widened from dots <= D, rank <= R: the next box has E equations and
  the rank outliers' rectangles at its bounds X more, T in all, above
  max_equations = M; ...`,
  and a taken widening's line ends `; the rank outliers' rectangles at its
  bounds X more, T in all` (test
  `a_widening_that_would_crowd_out_the_outliers_extension_is_refused`). A
  box without outliers widens as before;
* a `per_sector` box whose widening is above `max_equations` (or refused
  for its rank outliers, above) takes leaf rectangles beside it instead
  (E6.4a, `leaf_rectangles`), its bounds kept.
  Each leaf outside the box or on its face gets a rectangle in its sector
  and their subsectors that reaches one dot (rank) beyond the leaf on an
  axis where it lies outside or on a face, as the widening does, and on the
  other axis the leaf's own value, instead of the sector's whole bound:
  `(dots + 1, rank)` for a leaf outside the dots bound; leaves of a sector
  share the most of each axis, and a routed sector's rectangle goes to its
  representative and the representative's subsectors. The widening grows
  every sector below a leaf to the leaf's dots at the sector's whole rank:
  `D2603` part0's 72 outside leaves, each with one dot and rank 0 or 1 in
  sectors of rank bound 3, need 9,238,175 equations that way. E5b's
  rectangles (`radical2/e5b-leaf-rectangles`) also went one rank above the
  leaf: 79,618 new seeds and 2,244,175 equations, whose 2,434,498 rows took
  1,417 s to eliminate, and the box's targets then formed 729,044 rows over
  49 depths, too large for the exact replay (32.4 GB) and for the F_p
  reconstruction's limit. At the leaf's own rank they take 15,030 new seeds
  and 629,475 equations (456,857 rows in 137 s) and settle the same leaves,
  72 -> 5 for the level loop, with a formation of 332,755 rows over 45
  depths (Diag E6). Only the rectangles' seeds outside the box that the
  state does not hold already are eliminated, on top of the box's pivots.
  Every leaf is still judged by the box's bounds. A leaf outside the box or
  on its face that was a leaf before the rectangles, still is one after
  them, and lies inside its sector's rectangle and off its faces has the
  check a leaf inside the box gets from the `masters`
  check (one dot above it at its own rank, in its sector and their
  subsectors): with `masters` it is kept as a master without a sector
  search; every other leaf outside the box or on its face, and every leaf
  the rectangles bring, goes to the level loop. (On the sunrises the leaves
  outside a box below their dots are the family's dotted masters, which no
  rectangle reduces: checked, they are kept as masters.) The rectangles are
  taken only if fewer leaves then go to the level loop than before, and are
  otherwise rolled back. A leaf on its rectangle's rank face (a leaf of rank
  `r > 0` at its own rank) is not off its faces, so it is not checked and
  goes to the level loop: a rank above it could reduce it. The call prints
  `envelope widened by leaf rectangles from dots <= D, rank <= R, its bounds
  kept: at the leaves' own rank: S seeds in K sectors, E equations; B -> A
  leaves outside the box, F -> G on its face, C of them checked by their
  rectangles; O -> P go to the level loop (T s)` or `envelope: leaf rectangles not taken from dots
  <= D, rank <= R: ...; the box stands`, and its summary adds `; widened by
  leaf rectangles (S seeds, O -> P leaves outside the box or on its face for
  the level loop, C checked by their rectangles)`. Taken rectangles count as
  one of `widenings`, and a round whose leaves outside the box or on its face
  are all checked widens no further (tests
  `leaf_rectangles_reach_one_dot_beyond_each_leaf_at_its_own_rank`,
  `leaf_rectangles_widen_a_box_the_equation_bound_holds_or_are_undone`);
* every later box eliminates only its new seeds' rows on top of the pivots of
  the box before (and no seed the state holds beside its bounds already, a
  taken check's or leaf rectangles' of this call or of the call that kept
  the box: their rows would only reduce to zero; test
  `a_kept_state_is_extended_by_the_seeds_it_lacks_only`), and a later call starts from the largest kept box it may
  extend (`envelope: extending a box kept from an earlier call ...`), e.g. the
  derivative round of a family: one over a subset of its sectors that holds,
  in each, bounds within the call's, or the call's rank bound with at most two
  more dots (`kept::RAISED_DOTS`), and only if the call's box with the kept
  box's bounds stays within `max_equations`. The call then holds those bounds
  as its own (`; up to D more dots than this call's bounds in S sectors`). A
  box of a higher rank bound is never taken: it would raise the call's rank
  bound, and with it its seeds at every dot. Bounds do not creep from call to
  call. The box kept after a call holds the larger of its own bounds and the
  kept box's, and its widenings'. The `masters` check's seeds stay outside
  the held bounds; when the check raised them, taking larger boxes grew
  D2302's boundary family's boxes by a dot with every call, from 1,228,920 to
  7,467,460 equations (217 s each). A box kept after a call holds at most the
  call's own dots plus `RAISED_DOTS` plus what its widenings add (taken two
  dots up, then widened), and a later call takes it only within two dots of
  its own bounds, so the bounds do not grow from call to call. A larger box
  only enlarges the box a call reduces over: its reductions are exact, its
  leaves those of that box.
  A kept box of at least twice the equations of the call's own box
  (`kept::OVERSIZED`) is declined when it has at least the pivots of a box
  whose targets the F_p reconstruction may take (`MIN_STRUCTURAL`, none with
  the reconstruction `off`): every reconstruction pass forms the targets over
  the box the call gets, so a larger box costs it on every pass to save the
  one elimination of the call's own (`envelope: declined a box kept from an
  earlier call ...`). D0434's boundary family took round 0's 1,249,275-row
  box in its derivative round, whose own box has 458,120 equations: 671 s of
  F_p over 236 M formation work a pass, against 235 s over 60 M on its own
  box, which takes 16 s to eliminate.

In any echelon form with distinct leads, the leads are the leading columns of
the row space in the fixed column order, which are unique. So the leaves and
the fully back-substituted target reductions are those of one elimination of
the final box; only intermediate pivot rows, and so the rules, can differ. New
integrals take their place in the solvers' order and the columns are
renumbered, which keeps every pivot sorted. A kept leaf that a larger box would
reduce stays a master, exactly as with the global check: the reductions and the
flow stay exact. Which kept box a call extends depends on what earlier calls of
the process left in the cache, so with `per_sector` the intermediate rules of
one call can differ between runs (with cache state). Since a call may take a
box with up to `RAISED_DOTS` more dots than its own, which only some runs
still hold (concurrent fit parts evict boxes in their own order), its box,
and with it its leaves and masters, can differ between runs too (Review E3
M4: two D1688 runs of one build made 357 and 351 envelope calls). Within a
fit the ε samples still share one set of masters per family: every
coordinate replays the family's one shared graph, built once by one search
(`reduction::symbolic_dag`). Only a degenerate fiber, a graph past its
extensions, a probe-overridden search or a graph the table evicted and built
again (its line says `(rebuilt: ...)`) gives a coordinate a search of its
own. That is sound: a flow's differential system comes from one reduction,
and the fit combines the coordinates only through the targets' values.

### Target rules by F_p reconstruction

On the largest boxes, the exact replay of the structural pivots can cost more
than the box's elimination. D0247's `part0` forms 95,935 structural pivots
(6.6 M exact terms, 141 to 213 s and 6.6 GB, then about 16 s to insert them).
D0434's `part0` would need an estimated 113.9 GB for them. The symbolic graph
then replays every one of those rules at each ε sample. Yet a final box needs
only its targets' rules, each onto its leaves (1,015 rules on D0247). These
rational functions in the one or two parameters (ε, or ε and the auxiliary
mass η) have low degrees.
`envelope::reconstruct` therefore rebuilds those rules from samples rather
than replaying every pivot exactly. It works as follows:

* The modular formation is compiled once. The replay then runs at eight
  points per pass in Montgomery arithmetic modulo 62-bit primes, the largest
  primes below 2^62 in descending order. It forms each pivot after the pivots
  its formation uses, one formation depth at a time. The rows of a depth run
  in parallel on the caller's thread and helper threads of the fit's shared
  bound (`with_helpers`, which the exact replays and the insertion of their
  rules share, so that concurrent envelope calls do not oversubscribe the
  fit's workers), never in a pool of its own. A call uses at most the workers
  the reconstruction admitted, each with one dense lane accumulator. Each
  target is then expanded onto the leaves its pivot reaches through pivot
  tails. A pass starts its helpers once (`reconstruct::Steps`): as many as
  are free when it starts and more as threads come free while a heavy step
  has work left, never more than the admitted workers less one. Its
  formation depths and its expansion are steps of that one gang. The
  calling thread opens a step once every row of the step before is formed,
  and the helpers wait between steps, spinning for 50 µs and then asleep
  on a condition variable. A depth below 20,000 formation work runs on the
  calling thread alone while the helpers wait (200,000 while each heavy
  depth started threads of its own). A helper that finds no seat
  in the pass's last step with seats stays until that step is done, so a
  top-up never replaces it by one that finds no seat either. The helpers
  end with the pass, so they are never parked across the serial work
  between passes
  (Thiele pushes, CRT, the verification's bookkeeping). Before, each heavy
  depth started and joined threads of its own; Diag E6 put the 9.5 ms a
  depth of the boxes with 30 to 66 depths of little work (D0247's
  `efdc98c98956`, D0471's `f92f844431bd`) on that. But D0471's three
  `f92f844431bd` boxes formed in 0.26, 0.22 and 0.31 s a pass on the gang
  (16 workers, beside the fit's other reconstructions), against 0.25 to
  0.26, 0.22 to 0.33 and 0.21 to 0.39 s before it (E4, E5a): their depths'
  heaviest rows bound those passes, not thread start-up.
  Cancellation, an error at a lane and a helper's panic stop the steps
  between chunks of rows; the panic resumes on the calling thread. The cheap declines come first: the
  parameter count, a box without target pivots and the memory bound are
  checked before the program builds its exact route rows.
* A discovery pass at eight random points finds the leaves each target reaches
  with a nonzero value, including those zero at the box's modular point (for
  the probe's targets first, see below). On
  D0247's `part0` that is 1,015 of the 526,025 target-leaf pairs its pivots
  reach structurally. A target that reaches any other leaf with a nonzero
  value at a later point, the verification's included, declines.
* Every target-leaf coefficient of that support is reconstructed. One
  parameter uses one Thiele fraction. Two parameters
  use a Thiele fraction in the inner parameter at every outer value, made
  monic, then a fraction in the outer parameter for each coefficient, with
  their common denominator and content removed. The outer parameter is the
  one with the longer probed Thiele fraction; a single parameter is always
  the outer one. An outer value whose inner fraction has fewer terms than
  the generic one (a vanishing leading coefficient) is left out of the outer
  fits. A point where a pivot's lead vanishes is skipped. A prime that
  divides a route row's denominator, or at which most points fail, is
  skipped too. A prime's grid grows by two inner values or an eighth of its
  outer values (at least two) until every coefficient has an image, up to
  40,000 points and 168 values in either parameter; beyond that the
  reconstruction declines.
* Numerator fits (E6.2) take most coefficients on far fewer points. A
  function times its denominator is a polynomial, which Newton
  interpolation fits from its degree plus one values per parameter; Thiele
  takes about twice as many for a polynomial, and the denominator's degree
  more for a fraction. A fit runs on the corner of the grid of the
  numerator's degree plus two values per parameter: each row (a value of
  the first parameter) by Newton in the second at shared nodes, then each
  of its coefficients by Newton in the first, every row and coefficient
  checked at a point beyond its nodes. Its image is the fitted numerator
  over the denominator, in the same normal form as Thiele's.
  * A later prime fits each coefficient whose denominator lifted with at
    least 20 bits to spare (`Lift::known`; Wang's bound leaves a residue
    that looks random a margin near zero) to that denominator modulo the
    prime, of the numerator degrees of its lift.
  * The first prime, with two parameters, takes the probe's lines: Thiele
    on the grid's first two lines in each parameter, at the other's first
    two values, gives each function's denominator on four lines. The monic
    gcd of a parameter's two line denominators is the part of the function's
    denominator in that parameter alone; a factor in both parameters takes
    other values on the two lines and drops out. When every line's
    denominator is its parameter's part, the denominator is their product
    (`Plan::Separated`), and the values times it are fitted on the corner of
    the lines' numerator degrees plus two. A factor that the fitted
    numerator shares with a part along its parameter (one line's numerator
    cancelling it by accident) is divided out.
  * Anything else is left to Thiele on the full grid, as before: a
    denominator that is not separable, a line mostly on a pole (most of its
    points fail), a wrong lifted denominator or a numerator of higher
    degree (a check fails), and one parameter on the first prime. The grid's
    points that the fits did not sample then expand only those
    coefficients' targets (and form only the pivots their expansions
    need). A denominator that is not separable is not cleared on the first
    prime; that coefficient takes the Thiele grid there and its lifted
    denominator on the later primes.

  The lifts, their confirmation by another prime, the verification at
  fresh primes and the modular check below are unchanged, so a fit that
  gives a wrong image declines like any other wrong image. A prime's entry
  in the final stage line gives its points and how its images were
  reconstructed (`N known, M separated, T by Thiele of which F after a
  fit`), and the line totals them.
* The images are combined by CRT and lifted by Wang's rational
  reconstruction. A lift is taken once another prime agrees with it, and each
  later prime samples only the targets of the coefficients still open,
  forming only the pivots their expansions need. An
  image with fewer terms, from an unlucky prime, is set aside; one with more
  terms restarts the lift.
* A small tail of open coefficients, at most 5% of them, skips the
  confirming prime when each lift has at least 24 bits to spare: the
  modulus' bits less one exceed every term's numerator and denominator bits
  together by 24. Residues that look random leave a margin near zero under
  Wang's bound. The verification below then confirms these lifts. On D0247's
  `part0` the tail is 4 of 1,015 coefficients after two primes; confirming
  them by a third prime formed every row for their targets, about a third of
  the reconstruction.
* Every coefficient is then checked against the replay at eight fresh points
  modulo each of two fresh primes below 2^61. At least six of each prime's
  eight points must replay. A vanishing denominator or any disagreement
  declines. One exception: when every disagreeing coefficient is a lift that
  the verification alone was to confirm, those lifts are reopened, another
  sampling prime confirms or corrects them, and the verification runs again.
* The lifts are then checked independently of the compiled replay they were
  sampled from. At the box's modular point (modulo 2^61 - 1) each must equal
  the modular elimination's own expansion of its target onto that leaf,
  bit for bit. That expansion may not reach a leaf outside the support. A
  mismatch declines.
* The rules must descend strictly in the solvers' order. Their guards, and
  so the reconstruction's `nonzero_conditions`, are the irreducible
  nonconstant factors of the reduced target-to-leaf coefficients'
  denominators. Each such denominator divides a product of the denominators
  of the structural pivots' coefficients that compose it, so these factors
  are a subset of the exact replay's guards: never others, often fewer.

The resulting rules map the targets directly onto their leaves; the leaves,
interior and kept boxes are unchanged. The pivots between targets and leaves
get no rules of their own, so a later call that needs one of them reduces it in
its own box.

`RUSTFLOW_ENVELOPE_RECONSTRUCT` selects the path. Every envelope call checks
it when it starts, whether or not a box reaches the replay. A value other than
the three below is an invalid-input error.

* `auto` (the default) tries the reconstruction only on a box with at least
  5,000 structural pivots or 5 M formation work, the work weighed by the
  depth factor `g(D)` below (so a deep box of little work is tried). Every input of its limit
  and of its point counts is structural: the formation work, the
  structural pivots and terms, the modular state's bytes counted by length
  (not by the allocator's capacities), the targets' expansion work at the
  discovery points, the support, the probed Thiele lengths, the fit's
  workers and the memory ceiling it is configured with. No reading of the
  process's current memory enters it, so repeated runs keep the same
  guards. Two readings do: the price of a pass is the probe's measured
  rate once it has timed two passes of at least 0.02 s a full pass and
  0.05 s together (below), and the threads free in the envelopes' shared
  helper bound and by the CPU the fit's other work uses when it starts
  decide whether the fit is saturated (below), so such a box can decide
  differently from run to run when its estimate is near its limit. Two safety nets act at run time and are not
  deterministic either: a taken reconstruction declines once it has
  run `3F + 60 s` by the wall clock, and its workers and samples are
  admitted against the process's resident memory (fewer workers, or a
  decline at the memory bound). Either decline falls back to the exact
  replay. With `c = 0.7 x workers` busy cores, formation work `W` over `D`
  depths, `E` structural terms, `L` leaves and `S` target-leaf functions:
  * the exact replay: `X = 16e-6 s x g(D) x W / c + 2.5e-6 s x E`. Each
    depth of the formation composes exact rational functions of the depths
    below it, whose degrees, and with them a row's arithmetic, grow with the
    depth: `g(D) = 1` up to 45 depths and `(D / 45)^4.85` above, up to 105
    depths (`exact_depth_factor`: 6.0 at 65, 52.9 at 102, 60.9 at the cap).
    E7a measured envelope boxes of up to 45 depths replayed in 5 to 12 s as
    priced (D2603's 73-target child of 25 depths in 0.7 times its price),
    and D2603's 297-target child box of 102 depths in 1,265.5 s on 15
    helpers, 53 times its price of 24 s; the level loop's exact rows of
    D0434 and D2603 grew alike a row (0.3 to 0.6 s a thousand rows at 40 to
    55 depths, 0.7 to 1.9 s at 60 to 65, about 6 s at 70 to 95, 7 to 29 s
    at 120 to 125). That child box (16.3 M formation work, 331,797
    structural terms, 108 leaves) is now priced at about 1,230 s against
    24 s, and its limit of about 1,800 s takes an F_p reconstruction it
    declined at 774 s against 597 s; boxes of at most 45 depths are priced
    as before. The stage line gives the factor beside the estimate;
  * the downstream replays it saves: the symbolic graph replays each
    structural rule onto at most the box's leaves at each of 16 ε samples,
    the reconstructed rules only their target-leaf terms,
    `R = 16 x 1e-6 s x max(E x L - S, 0)`. The measured cost per term and
    leaf ranges from 4e-8 s (D0247's `part0`, η degrees at most 2) through
    2.6e-7 s (D0471's `f92f844431bd`) to 3e-6 to 1.5e-5 s (D0247's
    `efdc98c98956`, 52 to 645 s a replay): it follows the exact rules' η
    degrees, which only the exact replay knows. The 600 s cap below bounds
    what a box with cheap replays can lose;
  * one pass of eight points:
    `p = (4.4e-8 s x W + 1.2e-7 s x X_t) / c' + 9.5e-3 s x D`, where `X_t`
    is the targets' expansion work at the discovery points (the probe's,
    scaled to all targets) and the last term is a depth's heaviest rows and
    imbalance (fitted to D0247's `part0`, D0471's `f92f844431bd` boxes and
    D2603's `part0` on 16 workers when each heavy depth started threads of
    its own; on the pass's gang D0471's boxes, priced 0.31, 0.48 and
    0.68 s, took 0.27, 0.29 and 0.49 s a pass, so the term stays).
    The model's price is off by a factor of two either way on larger
    boxes (E6b: D2603's `part0`, priced 12.66 s, measured 2.68 s of
    formation and 1.09 s of expansion over 256 of its 1,135 targets, 7.5 s
    for all of them; D0434's rank outlier, priced 25.9 s, measured 50.2 s).
    So once the probe has timed at least two passes, their average full
    pass is at least 0.02 s and they took at least 0.05 s together, `p` is
    the measured pass instead (E7.3 lowered the floor from 0.5 s a pass:
    D2603's 2-, 2- and 34-target children, measured at 0.05 to 0.09 s a
    pass, were priced at 0.25 to 0.31 s by the model and declined at
    estimates of 98 to 158 s against limits of 91 to 132 s): the probe's
    passes form every pivot and expand only its targets, so `p = f + e x
    T / u` for the measured formation `f` and expansion `e` a pass over the
    probe's `u` of `T` targets (`p_T = f + s e T / u`). The probe's early
    decline uses the same price. Below the floors, or before the second
    pass, the model prices the passes: such a reconstruction is cheap
    either way. The tests' clock never prices a pass, only timings a test
    injects, so that their estimates stay deterministic on any host.
    `c' = 0.7 x w'` for the
    structural workers `w'`: the most of the fit's workers whose lane
    accumulators fit beside the reconstruction's fixed buffers within 90%
    of the memory ceiling; on a saturated fit (below) at most the threads
    free. The workers admitted against the resident memory at run time,
    and the helpers free in the fit's shared bound, can be fewer; the
    passes then run up to `w'` over those workers longer than priced, an
    overrun the `3F + 60 s` budget bounds;
  * the reconstruction: `F = ceil(N / 8) x p + ceil(N_T / 8) x p_T` over
    `P` primes (E7.3): with `D` the probed degrees (each probed Thiele
    length less three, summed over the parameters), `P = 2 + floor((D -
    1) / 45)`, at most 8. A lift takes about twice the bits of the
    coefficients, which grow by about a bit a degree, and a 62-bit prime
    lifts about 45 degrees. The first prime samples the probe's lines (two
    of each parameter's probed Thiele length) and the separable
    numerators' corner, of their largest degrees plus two per parameter;
    with one parameter, or no separable denominator among the probe's
    functions, its Thiele grid of `(outer + 2)(inner + 1)` points instead
    (`inner + 1` is 1 for one parameter). A later prime fits the numerators
    to the lifted denominators on the corner of the probed numerators'
    largest degrees plus two once the denominators lift with 20 bits to
    spare: up to `D = 40` that is the second prime, beyond it the last, and
    each prime before it samples the first prime's points again. Beyond 40
    degrees a denominator that the lift does not give yet is lifted factor
    by factor from one prime (E9a, Fix C, `reconstruct::factor_lift`): its
    factorization modulo the prime (Symbolica's finite-field factorization),
    each factor normalized as the image is (its leading term by the inner
    parameter's degree, then the outer one's, one) and its coefficients
    lifted by Wang's reconstruction with 20 bits to spare, and their
    product, which must give the prime's denominator again. A reduction's
    denominators are products of a few factors of small coefficients raised
    to powers, while their expansion has about a bit a degree (D0434's
    105-master boundary box: 101 degrees, beyond one prime's lift), so the
    next prime fits the numerators on the corner alone. A factor whose
    coefficients one prime does not lift (beyond about `2^30`) waits with
    its residues, and the next prime combines them with its own factor of
    the same terms and power (one alone) by the Chinese remainder theorem.
    A factor that is irreducible over the rationals but splits modulo the
    prime gives factors of its power that do not lift alone; the product of
    those that make it up does (products of two to all of at most eight
    such factors of one power, fewest first). A denominator gets three
    primes' tries, and a wrong lift only costs a fit, whose checks then
    fail. With `G = 1` up to 40 degrees and
    `G = 1 + (P - 2)(1 - f)` beyond, where `f` is the share of denominators
    the process lifted factor by factor after their first prime once it
    tried 64 (none before), `N = G x first + (P - G) x corner + 16` (the
    verification's 16 points). The reconstruction's time budget (three times
    its estimate) bounds a share that does not carry over to a box: with
    none of its denominators lifted, a box of four primes samples about twice
    the points priced. When a share `s` of the
    probe's targets has a function whose denominator is not separable,
    those targets also take the Thiele grid on the first `G` primes, `N_T
    = G (outer + 2)(inner + 1)` points of passes that expand only a share
    `s` of the targets (`p_T`, the pass above with `s X_t`). With the
    numerator fits off (tests), `N = P (outer + 2)(inner + 1) + 16`. On
    int6's 15 reconstructed boxes of D0247, D0471 and D2603 the two-prime
    count had priced 0.44 to 1.2 times the points they took: 0.44 on
    D2603's 297-target child (3,085 against 7,045 at 103 degrees and four
    primes) and 0.59 on D0247's `efdc98c98956` (2,640 against 4,463 at 85
    degrees and three primes). This count prices 1.0 to 1.6 times them
    (8,183 and 4,816 points there);
  * the limit: the exact route's modelled total `X + R`, up to a sanity
    bound of 7,200 s, and at least `X + min(R, 600 s)` (E9a, Fix J), so a
    box whose exact replay alone takes longer than the bound still counts
    600 s of downstream savings. Before E9a the limit was `X + min(R, 600
    s)`: D0434's 105-master boundary box (an exact replay of 436 s, 13,053 s
    of downstream replays) had a limit of 1,036 s against an estimate of
    3,906 s, so it took a route its own model priced at 13,489 s, which its
    watch stopped. When the exact replay's estimated peak (the modular state
    and 800 bytes per structural term) exceeds 85% of the memory ceiling,
    the limit is `X + R` within 1,800 s and 7,200 s instead. When the fit is
    saturated (E7.3: fewer than half its workers' threads free, the
    caller's and the free helpers of the envelopes' shared bound; E11: and
    fewer than half free by the CPU the fit's other work uses, below), the
    limit is the latency of a sample waiting on the box instead, `X_a + R / 16`,
    with `X_a` the exact replay on the `a` threads free (`c = 0.7 x a`, at
    least one core; E9a, Fix A: `a` at most the threads the fit's other work
    leaves by the CPU it uses, below): the
    fit's other samples then hold its threads, the exact replay and the
    reconstruction both run on the threads free on the waiting sample's
    path, and each sample replays the exact rules on its own worker, in
    parallel with the others. D2603's 297-target child (int6) had a limit of
    597 s (an exact replay of 24 s and 573 s of downstream replays) and an
    estimate of 324 s, and took 768 s of F_p on about one thread while the
    exact replay took 24 s; its latency limit on one thread is about 280 s.
    Unsaturated, the total limit stays: the exact rules' per-sample
    replays, whose cost only the exact replay knows (up to 15 times `R`'s
    rate on D0247's `efdc98c98956`), would sit on every sample's path.
  * the exact replay's runtime budget (E8a, `reconstruct::Watch`): once a
    box is priced (not a small one), its exact replay is admitted by the
    governor for its priced bytes and stops when it runs longer than
    `3 X_a + 60 s` (`X_a` on the threads free when it was priced), when its
    exact values (counted as it forms, drops and keeps rows) hold more than
    twice their priced bytes and 1 GiB (at least the priced bytes, at most
    what 85% of the memory ceiling leaves beside the process), or, from 60 s
    on, when the share of its formation work done projects its time, or the
    share of its structural terms kept projects its bytes, beyond those. The
    price is structural and cannot see the exact functions' sizes: D0434's
    boundary child (E7: 1 target onto 105 leaves, 37 depths, 5.98 M
    structural terms) was priced at 255 s and 5.2 GB and still ran after
    580 s while the process grew from 8.3 to 20.3 GB, whereas D2603's
    2-target children of 25 depths, with like Thiele lengths and degrees,
    replayed in a third of their price. A stopped replay frees its values;
    the reconstruction is then tried again where its estimate (or the
    probe's bound on it) had declined it and is at most the exact route's
    total with the replay's seconds at least those its watch saw (at least
    1,800 s, at most 7,200 s; E9a, Fix J: before, the 1,800 s cap alone,
    which declined D0434's box at 3,906 s), and otherwise the box declines,
    as one whose exact replay would not fit does. The watch starts once the
    governor admitted the replay (Review E8 M1), and a cancelled replay
    returns its cancellation, never a reconstruction (Review E8 L1). The
    watch reports the replay's progress every 60 s, and a finished replay
    reports its seconds and peak bytes against its price;
  * the CPU the fit's other work uses (E9a, Fix A): the envelopes' helper
    count sees only their own reservations, and told D0434's box "16
    threads free" while the fit's sample workers kept about 11.5 cores
    busy. The threads the process may run on less the cores every other
    thread of it ran on over 25 ms (`/proc/self/task/*/schedstat`, a
    reading up to 1 s old reused) bound the threads of `X_a` (the exact
    replay's latency, its watch's budget and a saturated fit's limit).
    A fit whose helper count has half its threads free or more is not
    saturated however busy its CPU: busy samples park behind a shared box
    within minutes, and the reconstruction then has their threads. Since
    E11, neither is a fit whose helper slots are mostly held while its CPU
    leaves half its workers free or more: a slot stays held while the call
    that took it waits, and D0434's 1,163-target boundary call (E10) saw
    "1 of 16 threads free" while the process ran on 4 to 12 cores behind
    parked samples, so its saturated limit of 104 s declined an F_p
    estimate of 208 s, and the exact rules' first sample replay then took
    1,197 s. Such a fit's passes are priced on the structural workers and
    its limit is the total one; the exact replay's latency (its watch's
    budget) stays on the helpers free, from which its own helpers come.
    Unmeasured (not Linux), the helper count alone decides;
  * a rank-1 copy or rank-first box declined on its price (E9a, Fix F: an
    estimate over its limit, a Thiele cap, an exact replay that would not
    fit or ran over its budget) leaves no dot check box of at least its
    leaves and depth-weighed formation work to try: that box would decline
    alike, so the envelope declines and the closure reduces the targets.
    D0434's 106-leaf dot check box (393 M of work over 53 depths) spent
    294 s on a probe and an exact replay before it declined like the 105-leaf
    rank-first box.

  It takes the reconstruction when `F` is at most the limit. The probe
  follows the grid's first two lines in each parameter, at the other's
  first two values (one line for one parameter), which give the Thiele
  lengths, the numerators' degrees on the lines, and for two parameters
  which denominators are separable. The probe covers at most 256 targets, evenly
  spread (D2603's box has 1,135, and their expansion dominates its passes):
  the discovery pass finds only their leaves (forming only the pivots they
  need), and each probe pass expands only them. The probe passes still form
  every pivot: a depth's wall time follows its heaviest rows, which the
  probe's targets need too, so forming only theirs saved nothing on D2603.
  The probe declines as soon as the estimate from its lengths so far exceeds
  the limit. Its passes run in batches of one, two, four and then eight
  passes at once (E7.6, below), so its lines overshoot their convergence by
  at most about the passes they took; a line takes its points in order
  until it converges and ignores the rest, so the probed lengths do not
  depend on the batches. Its Thiele lines (up to 16,384, each push O(length) modular
  inversions) are pushed on the admitted workers in chunks of 128
  (`reconstruct::push_lines`), each line taking the pass's points in order,
  so the probed lengths are a sequential loop's. Once the probe takes the
  reconstruction, a second discovery pass finds the other targets' leaves,
  the other targets are sampled at the probe's points (forming only the
  pivots their expansions need), and the first prime starts from those
  points with every target's values, its lines already sampled. Before
  E6.2 the first prime sampled every target again at the probe's points. A taken reconstruction declines once it has run `3F + 60 s`,
  checked before every batch of passes.

  The passes of a batch run at once (E7.6, `reconstruct::Sampler::passes`):
  as many as the admitted workers over the threads one pass keeps busy (its
  formation's work over its depths' work per thread), at most 16, each on at
  most `workers / batch` threads, so that they stay within the admitted workers together
  and on the envelopes' shared helper bound. A pass whose rows sit on many
  light depths keeps one or two threads busy (D2603's children of 0.05 to
  0.09 s a pass on 16 workers), so the batch fills the others. Once the
  passes that ran alone have run 0.05 s together, the threads one pass keeps
  busy are at most the cores they measured, their threads' CPU seconds
  (`CLOCK_THREAD_CPUTIME_ID`) over their wall seconds (E9a, Fix B): D0434's
  105-master box was priced to fill the 16 workers by its structure, so its
  passes ran one at a time while one kept about 2.9 cores busy beside the
  fit's samples (six at once now) and 6 to 7.5 at the top level. Each pass but
  the first needs spare buffers of the pass's pivot values and target
  values, `64 x (cols + slots)` bytes; the spares take at most a quarter of
  the memory left beside the reconstruction's base and samples, admitted
  through the governor and kept to its end, so a box of large passes (D0434's
  rank outlier) runs them one at a time. Every pass computes exactly its
  points' values, so a batch's values are bit for bit those of one pass at
  a time; the batch's wall time is split over its passes in proportion to
  their own, so the measured price is the passes' throughput. Within a
  pass, a helper is not replaced while every seat of its step is taken
  (Review E6 L1: a helper that ended in a step's last seats was replaced
  by one that found no seat and waited). A coefficient whose separated fit
  fell back to Thiele on a prime takes Thiele (or its lifted denominator)
  on the later primes, instead of sampling its lines again first (Review
  E6 M1).
* `force` tries it on every box with one or two parameters, without a limit
  or a time budget.
* `off` never tries it.

A declined reconstruction prints `envelope: target rules by F_p
reconstruction declined: <reason>; the exact replay forms the structural
pivots`, and the exact replay runs as before. The reasons include degrees
beyond the caps, more than 8 primes, a failed verification or check against
the modular elimination, a rule that does not descend, the memory bound, the
time budget, and a modular structure that is not generic. When the exact
replay would not fit, a decline never falls back to it. The line then ends
`; the exact replay would not fit (<estimate>), so the box declines`, and the
box declines as when its exact replay declines: the closure reduces its
targets, or a rank-1 copy's dot check stands.

The reconstruction is admitted through the fit's memory governor. Its pass
buffers and one dense lane accumulator per worker are admitted up front, the
samples as the grid grows. It holds at most one prime's grid. The workers are
capped so that this stays within 90% of the least of the fit's explicit
memory budget and the memory the process may use (the governor's ceiling:
the cgroup limits, v2 or v1, of its cgroup and every ancestor, and the
machine's memory). It checks
for cancellation in every chunk of rows, route rows, samples, reconstructed
functions and factored denominators. A taken reconstruction prints:

```text
envelope: reconstructing target rules over F_p: T targets, the probe's u of them onto L leaves (S target-leaf functions nonzero at 8 points, t s) in 2 parameters (eps, eta); formation R rows over D depths, W work, a pass X_t expansion entries besides, estimated p s; the exact replay would form Q structural pivots (E terms), estimated X s and R s of downstream replays, M GB of a C GB ceiling; K workers, A threads free
envelope: F_p reconstruction probe: Thiele lengths a/b in eps/eta after n passes over u of T targets (t s; measured formation f s and expansion e s a pass, priced at p s a full pass from the measured passes, the expansion scaled to all T targets); numerators of degrees c/d, separable denominators with numerators of degrees c'/d' (P% of the probed targets with one not separable); about N points over P primes, estimated F s against a limit of Y s, <why>: taken
envelope: F_p reconstruction support: T targets onto L leaves, S target-leaf functions nonzero at 8 points (t s for the other T - u targets; sampled at the probe's n points in t s)
envelope: T target rules (... terms; Z of S functions zero) by F_p reconstruction in t s: degrees ..., coefficients <= B bits; k primes (AxB (n points: K known, M separated, T by Thiele of which F after a fit), ...; functions by primes {...}, A confirmed by the verification alone, O reopened by it; K primes skipped; images: K numerators fitted to a lifted denominator, M to separable ones, T by Thiele, F of them after a fit), N points in n passes (...), reconstruction t s; V values verified at 2 x 8 fresh points modulo fresh primes (t s); M values equal to the modular elimination's (t s); G guard factors; assembly t s
```

The envelope's summary line then reads `T rules (... terms) by F_p
reconstruction over R rows (k primes, N points)`.

### Symmetry-routed boxes

With `per_sector` and symmetry rules both on, the box seeds IBP rows only in
the sectors that are their census class's representatives (or have no
verified route to one). The fit's per-family symmetry bank (`symmetry::Bank`,
the sharded `SectorSymmetryCensus` the solve already built) names, for every
sector of the targets' downward closure, its representative. A sector is
routed when its representative differs from it, is nonzero, and the census
transports the sector's corner integral (its lines once, no numerators)
exactly onto integrals that lie strictly below it in that sector's solver
order. The box's sectors are then the targets' subsectors plus every routed
sector's representative and all its nonzero subsectors, closed again (a
representative's subsectors may be routed themselves).

A routed sector seeds no rows. Every integral `k` of a routed sector that a
row reaches, and every target in one, gets one route row `k - T(k)` instead,
where `k = T(k)` is the census's exact transport: every term of `T(k)` must
lie strictly below `k` in the order of `k`'s sector, inside the box's nonzero
sectors, with a coefficient whose denominator is a constant (the route rows
are evaluated at the box's modular point like any row). The new terms are
routed in turn, which ends because the order is well founded. `max_equations`
bounds a box's seed rows; its route rows come on top, at most `max_equations`
more (`max_routes`): more decline the first box, and a widening or check
whose routes outgrow them is not taken. An integral without such a
route keeps no row: it is a leaf the level loop searches (with its own
symmetry rules), and it is never kept as a master by the `masters` check, nor
counted as a leaf outside or on the face of the box. A route row's lead is `k`
itself (its hardest term), so the elimination sees an ordinary row; the exact
replay rebuilds it from the census's exact coefficients and checks it against
the modular pivot like every other row.

Bounds follow the routes. A route carries a routed integral's dots and rank
(at most) into its representative's sector and into the subsectors that
pinched lines leave, so before every box the representative and its
subsectors are raised to the routed sector's bounds, to a fixed point; a
widening of a routed sector so widens its representative too.

A routed box is kept under a key that adds the bank's identity (the family
fingerprint, the census's members and representatives, and the map count)
and the routed sectors with their representatives, so routed and unrouted
boxes, or boxes routed by different banks, never meet. Like every box, the
leaves and the fully back-substituted target reductions are those of one
elimination of the final box: the route rows are exact identities of the
family, so the row space only gains relations the closure finds through its
symmetry rules too. The stage line adds `; symmetry-routed: X of Y sectors
seeded, Z routed, R route rows, U routed integrals without a route (L
leaves)`, and the solve emits `envelope: symmetry routing: R of S sectors
routed to their census representatives (B sectors before routing)`. With
symmetry rules off, or without `per_sector`, the routing is not offered; with
`envelope: None` the envelope itself is not run (the level loop's parallel
sector search still activates for single-sector searches reaching
`envelope::SECTOR_ROWS` = 16,384 rows, which D186 and D187 stay below).

Every elimination of at least 100,000 new rows first prints `envelope: R new
route rows built in X s, N rows over U unknowns set up in Y s; eliminating`,
and the stage line splits the elimination into `route rows`, `row setup` and
`pivots` seconds, and the exact replay's `formation` seconds. These times
are the box's own: a `per_sector` `masters` check's rank-1 elimination
(below) reports its rows, unknowns, pivots and its own `route rows`, `row
setup` and `pivots` seconds in its `rank-1 check` note, and is not counted in
the box's elimination, `formation` or exact rows. Three environment switches
serve diagnosis only:
`RUSTFLOW_ENVELOPE_ROUTING=off` turns the routing off (the unrouted
`per_sector` box of the same request, for ablations),
`RUSTFLOW_ENVELOPE_TRACE` (any value) adds a stage line per call listing the
integrals that enter the level loop, those kept as masters starred, and
`RUSTFLOW_ENVELOPE_RANK1` chooses how the `per_sector` `masters` check
eliminates its rank-1 seeds (the `(dots, rank = 1)` seeds of scalar leaves in
pure-scalar boxes): `rank-first` (the default, also when unset or empty) in a
state where every integral with a numerator is harder than every scalar
integral, so that every rule it emits is scalar; `standard` on a copy of the
box in the solvers' order (D5b); `fallback` the copy first and the rank-first
elimination when the copy is not taken. Any other value is an error. A value
other than the default is part of the fit's stage-cache keys, so A/B runs do
not share stages. A taken rank-first state is kept beside its box, in the
box's kept entry (`kept::store`), rolled back to before its check's dot
seeds: it holds the rows of its call's box and rank-1 seeds, and where the
box's end (`kept::RankFirst::boxed`). A later call that takes the box takes
it too. Its rank-first elimination extends the state whole if every seed the
state holds is one the call eliminates before its dot seeds anyway (its
box's or its rank-1 seeds), and otherwise first rolls it back to its box
(`; extending a rank-first state kept from an earlier call (R rows, P
pivots[, rolled back to its box's B rows: ...])` in the `rank-1 check`
note). So the state before the dot seeds holds exactly the call's box and
rank-1 rows, as a new one would, and which leaves are leaves before the
check does not depend on earlier calls; and a kept state never holds more
than one call's rows (it grew by every call's rank-1 and dot seeds until it
no longer fit, Review E3 M2 and L2). Its memory estimate is the kept
state's bytes plus the box's bytes per row for the rows it lacks, if that is
more than the new state's estimate. It is never found or taken apart, so it
never serves as a box in the solvers' order (its rank-1 rows would then leak
into the scalar rules). The entry counts both states' bytes against
`kept::cap`; when both do not fit, the box is kept alone, and past the cap
the rank-first states leave the store, least recently used first, before any
box does (Review E3 M1: a rank-first state of a million rows pushed other fit
parts' boxes out). A call that takes a box but does not extend its
rank-first state keeps it beside the box again. Keeping it in the box's
entry leaves the 16 entries to boxes: concurrent fit parts would otherwise
keep half as many. A call chooses the box it takes outside the store's lock
(`admit`, Review E3 L4), and never one that would raise a rank bound of the
call, in release builds too (Review E3 L3).

The leaf-bounded `masters` check matters most for routed boxes (per_sector +
`masters`, 600 s, 16 workers):

* D1725's boundary family `amflow_boundary_single_mass_child#9b2cf942739d`
  takes a 77-target routed extension. B6's check raised every sector below a
  leaf by one dot at its whole rank bound. That box reduced leaves onto new
  leaves of its own dot layer, which it had not checked and so could not keep.
  Ten of the 61 integrals entering the level loop were such leaves, for
  example `[1,2,1,2,1,0,...]` and `[0,5,1,1,1,1,...]`. The level loop's
  search of them grew the family's graph to 28,000 to 31,000 rules, with
  round-3 bases of 50 and 68 masters and 87 to 149 s per later replay.
  Seeding the routed sectors in the check box, or capping the old check at
  the leaves' rank, still gave 28,341 rules. With the bounded check, all
  integrals entering the level loop are kept masters, the extension has 577
  rules (0.7 s), the graph's replays have 1,150 to 1,173 nodes and take 1.2 to
  2.1 s, and the basis converges to the 62 masters of the global and unrouted
  boxes. Why the unrouted box with the old check escaped the new layer's
  leaves was not isolated.
* D1359's routed main box (1,250,900 equations, 74 of 124 sectors routed) is
  checked with 4,750 new equations in 12 sectors instead of B6's 801,000 rows.
  The box completes: 45.9 s of elimination (pivots 40.1 s, 95 % in parallel),
  then 491.6 s of exact rows (281,577 rows over 20 depths; the whole run
  averages 3.5 busy cores), and a 110,701-rule main graph at 598 s of the
  600 s run. The exact replay is now its bottleneck.

Measured (16 workers, unlocked unless stated):

* The elimination itself, on boxes dumped from production runs (16 threads):
  D2302's 327,625-row check box 46.7 s before the pivot arena and sparse
  accumulator, 4.5 s after; D1992's 993,775-row main box 225 s to 11.6 s;
  D2302's 2,057,880-row box 479 s to 18.4 s, its pivot table 86 MB. Pivots and
  pivot rows are bit-identical to the merge-copy elimination one row after the
  other (150.7 s and 553.9 s for the first two boxes).
* In whole five-loop runs at a machine load of 400 to 590 (D1992 900 s, D2302
  with `masters` 3,600 s, both timed out with either build): D1992's main box
  232.2 s to 20.2 s (exact rows 12.7 s to 4.4 s), 2,094 to 3,212 sector
  reductions in the same 900 s, peak 4.02 to 3.72 GB. D2302 spends 1,722 s
  in envelope eliminations before (its 2,057,880-row box twice, 753 s and
  762 s, side by side) and 147 s after (296 of 397 calls reuse a kept box),
  peak 7.27 to 7.07 GB, 27,963 to 23,048 CPU s; its wall time is bound by the
  level loop of boundary family `#46f0cc8ba394` (19,216 rules from 19,260
  searched integrals, 2,472 s and 2,616 s), which the envelope does not change.
* D2302 with `masters` and `per_sector` (3,600 s, same load): boxes of at most
  690,480 equations instead of 1,228,920 and 2,057,880 (the check box 226,150
  instead of 327,625), 50 s of eliminations and 28 s of exact rows in 391
  calls, 146 of them extending a kept box; the boundary family's graph takes
  2,307 s (19,216 rules, 847,019 terms against 846,456), the last line comes
  at 2,428 s instead of 2,715 s (before) and 2,779 s (global); peak 8.32 GB
  against 7.27 GB and 7.07 GB, 29,671 CPU s.
* D2302's main graph closes at 5,497 rules (73,987 terms) and the same 18
  masters instead of 158,097 rules, in 224 to 239 s instead of 710 s. With
  `masters`, its one-dot check box has 327,625 equations and the build takes
  259 s (157 s without the check).
* Exactness against the pin with symmetry rules off: D2947's prepared flows
  (basis, target combinations and matrices at two rational points) are
  identical; on D2948 the envelope finds one more relation in a boundary
  family (27 masters for 28), and the coefficients agree to 106 digits
  (20 verified). With symmetry rules on, D186's coefficients agree with the
  symmetry-on base without the envelope to 44.6 digits (the 31.7-digit shift
  against the earlier pin comes from the census routes).
* Four-loop graphs are not for the envelope: D186's part0 box (dots <= 1,
  rank <= 3 over 194 sectors) has 806,880 equations and takes 1,382 s to
  eliminate on one core, the whole run 1,763 s against 137 s. With the option
  off (the default), D186's and D187's coefficients are bit-identical to the
  build without it, at the same wall time, CPU time and peak memory (D186
  68.2 s, 297 CPU s, 0.63 GB against 68.1 s, 290 CPU s, 0.65 GB).

## Parallel sector searches

Each level of the closure searches its uncovered integrals sector by sector
with RustRed's `solve_numeric_cases`: around each case it visits every seed
within signed-L1 distance `max_depth` (numeric indices keep their side of
zero), instantiates the sector solver's rows at each seed, and eliminates them
modulo a prime one row after the other, stopping when every case is the lead
of a pivot. A case it does not reach is a residual. On five-loop boundary
sectors one such search instantiates 42,000 to 62,000 rows on one core for
1 to 5 minutes, and most of them reach no case at all (D1725, D1688, D1898
and D1631 spent 320 to 530 s per run in them, 60 to 88 % of their level-loop
time).

A search whose seeds times source rows reach `envelope::SECTOR_ROWS` (16,384)
runs as `envelope::reduce_sector` instead, one at a time on every worker
after the wave's smaller searches (which keep RustRed's search). It takes the
same seeds (`envelope::sector_seeds`: the union of the cases' balls; seeds
only in the sector, so its subsectors' integrals stay unknowns), instantiates
every source row at them outside the zero sectors, drops the rows whose lead
is easier than the easiest case (RustRed's cutoff), and eliminates the rest
with the envelope's parallel elimination (pivot arena, sparse accumulator,
parallel rounds from 4,096 rows) modulo `2^61 - 1` at a fixed point, every
column in the sector solver's order (bubble permutations included).

* A case is reached when it leads a pivot. Leads of an echelon form are the
  leading columns of its row space in the fixed column order, so they only
  grow with the rows. The row space of every seed holds that of every seed
  RustRed visits (its preconditioned basis rows are combinations of the
  source rows at the same seed), so a case this search does not reach with
  the seeds of a ball is not reached by RustRed's search of that ball either.
  With no case reached the search has taken every seed (below), and the
  outcome is RustRed's exactly: every case a residual, in RustRed's order, no
  exact work, and the session memo admits it as it would RustRed's batch.
* The search steps by depth in one elimination: radius 0, 1, ...,
  `max_depth` around the cases not reached yet, each case's new seeds in the
  order of the cases, in steps of at least 16,384 rows and at least as many
  rows as it eliminated before (and at the end of each radius). It stops as
  soon as every case leads a pivot: a pivot is an exact relation of the rows
  it was formed from, whatever rows come later. Each step drops the rows
  whose lead is easier than every case not yet reached; such a row, and every
  combination with it, stays easier than those cases, so it changes no lead
  at them, and leads once formed stay. A case still unreached at
  `max_depth` has had every seed of its own ball of radius `max_depth`
  taken, so RustRed's search of that case alone leaves it a residual too,
  and the search stops there: it does not take the rest of the union, the
  other cases' balls (Review E3 follow-up). RustRed's search shares one
  system across its cases, so a case that only another case's seeds reach
  is a residual here, where RustRed's search and the one-step search reach
  it: an extra master unless a later search gives it a rule (a larger basis
  of exact relations). The summary then adds `, k of the n unreached cases'
  balls overlap the ball of a case not taken whole (the union might reach
  them)` for the unreached cases whose balls share seeds with such a ball
  (Review E4 L6). That count compares every pair of cases' balls, so it is
  taken only for searches of at most 64 cases (Review E5 L4); a larger
  search says `, the overlaps of the k unreached cases' balls not counted
  (more than 64 cases)` instead. On `D2603` (run `D2603-e3`) the 8 searches that took
  the union after a case was left unreached spent 1,245.8 s eliminating,
  809.9 s of it in one 25-case search of 285,400 rows, and reached no
  further case. When no case is reached, every case's whole ball is taken,
  which is every seed. The screen (`envelope::SECTOR_ROWS`) still counts the
  whole union, so which searches go to `reduce_sector` is unchanged.
* A pivot row is reduced only at its lead, so its tail may hold integrals
  that lead pivots of their own, and which ones depends on the rows taken
  (a stepped search takes fewer). The search therefore also emits the rules
  of every pivot of the cases' sector in the reached cases' tails,
  recursively, so that the leaves of each case are columns without a pivot,
  as with RustRed's back-substituted rules. Otherwise the level loop would
  search such an integral around itself, where its own ball may not reach
  it, and keep it as a spurious master. Subsector pivots stay leaves: they
  are searched in their own sector's order, which may differ from this one.
  A tail pivot at an integral the level loop already has a rule for (as of
  the wave the search runs in) is not followed (`has_rule`, Review E3 M3):
  the level loop substitutes its own rule, and another one would replace it,
  clear its frontier cache and replay that pivot's whole formation exactly
  (a 117-depth, 106.8 s replay on `D2603`). The summary then adds `, N tail
  pivots left to the level loop's rules`, and the batch, which depends on
  those rules, is not offered to the session's batch memo.
* The pivots of reached cases and of their tails, and the pivots their
  formation used, are eliminated again exactly over rational functions of
  the parameters along their modular formation, depth by depth in parallel
  (the envelope's replay); each must match its modular image. A rule is its
  pivot's exact monic row, which descends in the sector's order; the cases'
  rules come first, in the order of the cases. These rules are exact
  identities of the family, but they may reach a case RustRed's search leaves
  as a residual (more rows), and their right-hand sides need not be RustRed's.
* Tried and rejected (E4, removed in E5b; tag `radical2/e4-sector-fp`):
  reconstructing the cases' rules over F_p instead of this exact replay,
  through the envelope's reconstruction below. On D2603 (16 workers,
  widenings 2) its sector searches took 1,478 s against the exact replay's
  1,289 s over the same 169 searches, even calibrated (runs `D2603-e4c5` and
  `D2603-e4ref`; the first version 1,246 s against 306 s over 137 shared
  searches); on D0434 three of eight attempts were taken and five declined
  after 28 to 99 s each. The searches worth speeding up are deep, narrow
  chains, and their rules reach Thiele lengths in ε of at least 147 on the
  140-depth formation, against the cap of 160 (`MAX_THIELE`). The levers
  there are fewer such searches (a larger envelope box) or shallower
  formations.
* Anything else declines: a row that leaves the sector's nonzero subsectors,
  an exact row that leaves its modular formation, or a disagreement with the
  modular image. RustRed's own search then runs, and the stage line says why
  (`parallel sector search declined, RustRed searches the N cases: …`). Cut
  families and sectors with two-sided axes always keep RustRed's search.

Every such search reports `parallel sector search: C cases, S seeds, R rows
(s seeds and r rows taken in k steps, every case reached at radius d of D, E
eliminated, U unknowns, P pivots, O row operations, X% in parallel), H cases
reached; elimination T s[, exact rows T s (n rows, d depths)]`, where S and R
count the whole union; a search that left cases unreached says `s seeds and
r rows taken in k steps, u cases unreached with their own balls of radius D
taken` instead. Its
`SectorReduced` event carries the union's seeds and rows (the extent RustRed's
search could visit, which also sizes a fallback's memory estimate), the exact
rows and the times, and the phase line counts `parallel_sectors=`. `RUSTFLOW_PARALLEL_SECTOR_ROWS`
sets the threshold (`0` or `off`: never).

When a bounded envelope reduced the targets, the level loop sees only its
leftover leaves, and a sector whose job batches (cut as the job loop cuts
them) would go to the parallel sector search skips RustRed's parametric
search, whose sequential ray and generic-domain searches burn minutes per
call on five-loop boundary sectors (`parametric_skips`). Without an
envelope, or when it declined, nothing skips. A sector holding a target the
envelope left as a rank outlier never skips: no box reduced that target.

The four-loop graphs never reach the threshold (D186's and D187's largest
searches have 12,656 and 15,456 rows), so their level loops are RustRed's.

Measured on D1725 (per_sector + `masters`, 600 s, 16 workers): its 48,000-,
52,200- and 24,800-row boundary searches reach no case and take 2.98 to 8.59 s,
3.18 s and 0.75 s (95 to 98 % of the row operations in parallel rounds), where
RustRed's searches of the same seeds took 115 to 245 s. Summed over threads,
the level loop's `sectors_ms` drops from 245 s to 20 s.
