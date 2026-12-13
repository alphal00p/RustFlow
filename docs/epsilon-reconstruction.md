# High-precision numerical Laurent reconstruction

## Grid designs and the pole depth `n`

An automatic fit evaluates the integral at exact nonzero regulator values and
fits its Laurent coefficients from `epsilon^b` to `epsilon^last`. The lower
end `b` is proven, not chosen: `-2` per loop of the family, deepened by the
epsilon valuation of any projection weight (a weight `1/(d - 3)` in
`d = 3 - 2 epsilon` deepens it by one). Every power from `b` on is reported,
and no power below it exists. How the coefficients are fitted is the option
`epsilon_fit` (`FlowOptions::epsilon_fit`, the `options.epsilon_fit` of a CLI
card, the `epsilon_fit` keyword of the Python `EvaluationOptions`):

- `"narrow:n"` (`n` from 1 to 64; `"narrow"` is `"narrow:2"`, the default)
  fits the window `epsilon^-n..epsilon^last` first, raised to `b` if `-n` lies
  below it and widened to at least two powers.
- `"wide"` fits every power from `b` (the design before the narrow window,
  described in the next section).

`n` is a guess of the deepest pole that the fit checks; it is never assumed.
A narrow pair evaluates two grids in one batch. Each grid has
`N = max(8, 2w + 2, ceil((P + 6)/2))` balanced nodes, rounded up to an even
number, where `w` is the window's width and `P = last - b + 1` the number of
powers from the bound (8 per grid at four loops, 10 at five and six loops,
12 at seven). The first grid's radius is the largest `{1, 2, 5} 10^-k` whose
modelled truncation stays `10^-(d+6)` relative for `d` requested digits, with
the nearest regulator singularity assumed at `|epsilon| = 1/10`; the second
grid has disjoint nodes on `8/45` of that radius and more digits. The pair is
accepted only if

1. both grids agree on every window coefficient,
2. a union fit of both grids over every power from `b` agrees with the second
   grid on the window, and
3. every power below the window that the union fit sees is an absolute zero,
   too small to move a reported coefficient by a quarter of its tolerance, and
   no single such power could pass the two-grid comparison unseen,

each at two digits beyond the requested ones. The reported coefficients are
the second grid's; the powers below the window are exact zeros whose
comparison error is the bound condition 3 proved.

**`n` too small.** A pole below the window leaks into the window coefficients
differently on the two radii, and the union fit, which fits every power from
`b`, sees it: the pair is rejected and the next pair fits the window from the
deepest pole the union fit found relevant (or, if that pair would cost more
than half of the wide design's first two attempts, the same window on a ten
times smaller radius with more digits when the two grids disagreed on the
window; a rejection whose deepest relevant power is the proven bound itself,
with agreeing window grids and omitted estimates at or below the zero
tolerance, takes a union retry first, see "Above four loops"). A second
rejected pair hands the fit to the wide design. The value is never wrong; the cost is the second batch of
grids, sized for the wider window (for example 12 + 12 nodes for
`epsilon^-4..epsilon^0`). The samples of the first pair are not refitted with
the wider window: extracting one more pole power from samples at radius `r`
amplifies their noise by about `1/r`, more than the digits they were
evaluated at allow. At five loops (20 digits) the pair for
`epsilon^-3..epsilon^0` has the same 10 + 10 nodes and radii as the default
pair but needs 106 and 109 working digits instead of 101 and 103; at four
loops the grids of `narrow:1` also lie on a 20 times larger radius than
`epsilon^-2..epsilon^0` allows (modelled truncation `10^-18.7` against
`10^-26`). A refit could pass only with a weaker guarantee than a fresh pair.
On D121 (four loops, a nonzero `epsilon^-2` coefficient, 20 digits, 16
workers) `narrow:1` evaluates a rejected `epsilon^-1..epsilon^0` pair (8 + 8
nodes, radius 1/10000) and an accepted `epsilon^-2..epsilon^0` pair (8 + 8
nodes, radius 1/200000, 129 and 131 digits): 32 samples instead of 16, about
1.7 s instead of 1.3 s and 8.5 instead of 5.2 CPU seconds, with coefficients
that agree with the default fit to `10^-89` (the wide design also evaluates
32 samples, in 1.9 s and 11 CPU seconds).

**`n` too large.** The window covers powers that vanish. They are fitted like
the others and come out zero within their comparison errors (fitted values,
not exact zeros), and the pair is accepted at once. The cost is the larger
grids and digits of the wider window: two more nodes per grid for each power
beyond `2w + 2 > N`, and about `log10(1/r)` more working digits per power
for the noise of the deeper coefficients. A depth below the bound (`n > -b`)
fits every power from `b` on narrow grids.

Every automatic fit reports what it did in `LaurentExpansion::epsilon_fit`
(the CLI's `epsilon_fit` object, Python's `LaurentExpansion.epsilon_fit`
dict): the `requested` design, the proven `pole_bound`, the
`requested_window` of a narrow design, `accepted_by` (`narrow` or `wide`) and
every grid batch in order with its window, nodes, radii, digits and
outcome (`accepted`, `rejected` with the relevant power and the
disagreement in digits, `unconfirmed` for a wide attempt without an agreeing
predecessor, `failed` with the error, or `skipped`); a union retry (see
"Above four loops") also writes `"union_retry": true`. A receipt therefore
shows whether `n` was confirmed (one accepted pair on the requested window)
or corrected (a wider accepted window, or the wide design). `fit_window` is
the accepted window; it is absent after the wide design.

## Above four loops

Nothing in either design is tied to four loops: the bound, the node counts,
the radii and the acceptance follow from `b`, `last` and the requested digits,
and `first_fit_batch` (CLI `rustflow fit-plan`) gives the first batch of any
request before it runs. Two constants model the integrand instead: the
nearest regulator singularity, assumed at `1/10` by the narrow design
(`SINGULARITY_DIGITS`) and at `10^-0.8` by the compact wide grids
(`COMPACT_SINGULARITY_DIGITS`). For vacuum integrals in `d = 3 - 2 epsilon`
the nearest singularity comes from Gamma functions of `l d/2` for the loop
subsets `l`: odd `l` puts it at `epsilon = 1/(2l)`, so the nearest lies at
`1/6` for four loops, `1/10` for five and six, `1/14` for seven and eight.
Measured at five loops on D2947 (40 samples, `epsilon^-2..epsilon^6`), the
ratios `|c_k / c_(k+1)|` converge to 0.1003; D2948 gives 0.17 to 0.22 and
D2937 alternates between 0.55 and 0.08 to 0.19. The narrow assumption is
therefore exact at five loops and conservative at four, and the compact
grids' `10^-0.8` (0.158) is optimistic at five loops; at 20 digits it rounds
to the same 1/5000 first radius that `1/10` gives, and the wide five-loop
fits measured (D2875, D2937, D2947, D2948) were accepted at their second
20-node attempt. Neither constant depends on the loop count for a first pair
(only the union retry below takes the loop count's singularity): the radius
sets only how quickly a pair is accepted, while the acceptance
compares two radii and the union fit, so a singularity closer than assumed
leads to a rejected pair and a retry
(`a_regulator_singularity_near_the_origin_is_never_accepted_wrongly`).

From six loops (`b = -12`) a first narrow pair whose omitted powers vanish
is rejected anyway: the union fit's truncation of its deepest omitted powers
on the first radius, times their leak into the window on the second, exceeds
a quarter tolerance (by about 1.4 digits at six loops and 20 digits), and the
leak grows like `(45/8)^|k|` with the omitted power `k`. The rejection names
the proven bound as its relevant power. A pair widened to the bound costs more
than half the wide design at most requests (at six loops it is affordable at
15 digits, not at 10 or from 20), so the fit used to go to the wide design,
on legacy grids (thirteen powers exceed the compact grids'
twelve, `COMPACT_MAX_WIDTH`): 32 + 36 nodes at six loops and 20 digits, 88
samples with the rejected pair. Eight spare union nodes instead of six would
accept six loops on one 12 + 12 pair, but they would also turn the four-loop
pair from 8 + 8 into 10 + 10 nodes, and seven loops (`1/14`) falls back even
with twelve, so first pairs keep `max(8, 2w + 2, ceil((P + 6)/2))` nodes.

Such a pair is now retried once on the same window with more nodes, a *union
retry* (`NarrowPair::union_retry`), when the deepest relevant power flagged by
the union fit is the proven bound itself, the two grids agreed on the window,
and every omitted power the union fit estimated lies at or below the zero
tolerance, so that its truncation, not a pole, explains the estimates. A
widened pair that is affordable still comes first; the retry takes the place of
the smaller radius and of the wide design. Its node count is the fewest, at
least two more per grid, for which a model of the union check passes with two
digits to spare after adding how far the rejected pair's measured excess
exceeded the model. The model takes the union fit's truncation from
`|c_p| <= |c_j| R^(j-p)` through the exact aliases of all its nodes; an omitted
power so estimated, times the second grid's leak `G_B(k -> j)`, is compared
with a quarter of `c_j`'s tolerance, and the union fit's own window
coefficients with the tolerance. Its radius is sized like a first pair's, for
the nearest Gamma-function regulator singularity of the loop count and
dimension (`epsilon::singularity_digits`; rational weight poles in a projection
are not modelled and at worst cost a rejected retry): an `l`-loop subgraph has
Gamma poles at `epsilon = (l D0 - 2m)/(2l)`, the nearest at `1/(2l)` for odd
`l D0` and `1/l` for even `l D0`; the nearest over `l <= L` is taken, never
farther than `1/10`. In `d = 3 - 2 epsilon` that is `1/10` up to six loops and
`1/14` at seven and eight; in `d = 4 - 2 epsilon` `1/10` up to ten loops. The
acceptance is unchanged: a retry is accepted only as any pair is, and a
rejected retry hands the fit to the wide design. A pole at the bound above
the zero tolerance is measured by the union fit and is never retried.

First pairs use neither the model nor the loop count's singularity, so every
first batch (`first_fit_batch`, `rustflow fit-plan`) and every fit accepted
at its first pair is what it was before the retry. On the synthetic
integrand `(3 - i)/epsilon^2 + (-2 + 5i)/(1 - epsilon/R)^3` in
`d = 3 - 2 epsilon` (test options, interpolation margin 32) the samples of
the default design are, before and with the retry:

| loops, `R` | 10 digits | 15 | 20 | 25 | 30 | 40 |
|---|---|---|---|---|---|---|
| 4, 1/6 | 16, 16 | 16, 16 | 16, 16 | 16, 16 | 16, 16 | 16, 16 |
| 5, 1/10 | 20, 20 | 20, 20 | 20, 20 | 20, 20 | 20, 20 | 20, 20 |
| 6, 1/10 | 88 wide, 44 | 76, 76 | 88 wide, 44 | 88 wide, 44 | 88 wide, 44 | 88 wide, 44 |
| 7, 1/14 | 88, 88 | 92 wide, 56 | 92 wide, 52 | 92 wide, 52 | 92 wide, 52 | 92 wide, 52 |
| 8, 1/14 | 120 wide, 64 | 120 wide, 64 | 120 wide, 60 | 120 wide, 60 | 120 wide, 56 | 120 wide, 56 |

Every power is correct to the requested digits in every case. The retries
take 12 + 12 nodes at six loops, 14 + 14 or 16 + 16 at seven and 16 + 16 to
20 + 20 at eight, and cost 13 to 21 percent of the fits they replace
(modelled as nodes times digits squared). Six loops at 15 digits and seven at
10 accept a widened pair as before (28 + 28 and 32 + 32 nodes). No six- to
eight-loop graph was run. The tests
`deeper_pole_bounds_keep_their_values_and_retry_the_union_from_six_loops`
(four to eight loops), `a_genuine_pole_at_the_bound_is_never_retried_away`
and `the_planned_first_batch_is_the_one_the_fit_evaluates` (the first batches
of three to eight loops) pin this behaviour.

Sizing the first pair's union nodes from the same model was tried before the
retry and dropped. On the integrand above it accepts six loops at 10, 15, 20
and 40 digits on one 12 + 12 pair, but its error is larger than the gap it
would have to resolve. It is about two digits optimistic for a triple
singularity at `R` (the `(k+1)(k+2)/2` growth and a vanishing `c_-1`), so six
loops at 25 and 30 digits pass it on 10 + 10 nodes and are still rejected,
and seven and eight loops at 20 digits are rejected on the pairs it sizes
(14 + 14 at `R = 1/14`, 16 + 16). At the same time it fails pairs that are
sized and used today: five-loop `narrow:1` pairs to `epsilon^0` by 0.3 to 0.4
digits at about a third of the digit requests (19, 23 and 26 digits among
them; not 20), and five-loop pairs to `epsilon^2` by up to 1.9 digits, while
four-loop `narrow:1` passes by only 0.32. No threshold keeps every four- and
five-loop pair and still accepts seven and eight loops at once. The retry
avoids both problems: it runs only after a rejection that the first pair's
model never sees, and the rejected pair's measured excess corrects the
model's optimism.

## Profiles of the wide design

`epsilon::EpsilonFitProfile::new(digits, guard_digits, leading, last, refinement)`
proposes exact balanced nonzero regulator samples, their radius, and the required
working decimal precision. `epsilon::symmetric_epsilon_samples(count, &radius)`
also accepts a caller-selected arbitrary positive `Rational` radius.

For a requested coefficient width `w`, the first profile uses
`N = max(32, 2*w)` nodes and `r = 10^-s`, where
`s = max(3, ceil((digits + 64)/(N-w)))`. Refinement `a` uses `N+4*a` nodes,
radius `r/10^a`, and at least
`digits + (w-1)*(s+a) + 64 + 32*a` working digits. Larger caller guards and
arithmetic precision hints are retained. The automatic solver also increases
transport order and compares complete, independently evaluated fits before
assigning verified digits. Each refinement uses strictly more working digits
than the attempt it checks: a profile that already rises governs, and
otherwise (after a precision hint overtook the profile) the previous attempt's
digits are raised by 32.

The proposal accounts for dividing the requested regular coefficients by powers
of the regulator radius. It is not an error bound: singularities in epsilon,
large higher coefficients, cancellation in reductions and boundary matching,
and inaccurate samples can require further refinement. `fit_epsilon` alone
never assigns verified digits. Its existing coefficientwise refinement uses
relative comparisons for resolved nonzero coefficients and an absolute criterion
near zero; callers needing significant digits for extremely small coefficients
must inspect their individual errors.

`fit_epsilon` removes the declared Laurent pole, forms exact normalized
coordinates `t = epsilon/r`, and calls Symbolica's native Newton interpolation.
No dense Vandermonde matrix is allocated. Exact coordinates that collide after
conversion to the selected precision produce a precision-retry error.
Symbolica's complex float field tracks precision during interpolation; working
precision alone does not authenticate the input samples or output accuracy.

For repeated high-precision AMF evaluations, use symbolic-epsilon preparation
(`sampled_reduction: false`) when feasible, to share exact reductions across
profiles. Numerical sample and boundary caches must retain their precision and
profile identities. A supplied reference is comparison data, never a numerical
seed for the result being checked.

## Symbolica reuse audit

The implementation reuses the existing algebra owner after three checks:

1. Symbolica's public polynomial API documents `Polynomial.interpolate` as
   Newton interpolation (`src/api/python/polynomial.rs`).
2. `MultivariatePolynomial<F, E>::newton_interpolation` is implemented for a
   generic field in `src/poly/gcd.rs`; Numerica's `FloatField<Complex<Float>>`
   implements the required field and floating-point traits.
3. A standalone executable probe against the installed Symbolica library
   reconstructed `2 + 3*t + 5*t^2` using that complex field. The retained RustFlow
   unit tests additionally exercise sparse Laurent coefficients, rounded node
   collisions, arbitrary rational radii, and a nonpolynomial complex Laurent
   series at 20,000 digits on independent 32- and 36-node profiles.

No interpolation, polynomial, arbitrary-precision or integer-relation algorithm
was introduced by this change.

## Long numerical series

Ordinary rational and direct-epsilon Taylor transport, numerical Frobenius
expansions, and native fixed-series adapters admit orders up to 200,000. Each
allocation is checked against a conservative 32 GiB workspace estimate using
working precision, component/channel count, polynomial degree, and retained
segments. Frobenius admission includes cached block factorizations and basis
transformations. Exact prepared logarithmic widths sharpen that estimate when
the generic exponents have no integer resonance; resonant and strict endpoint
evaluation retain a dimension-based logarithm bound.

The consumed infinity basis is released before Taylor continuation. Algebraic
chart owners retain the 10,000-order limit until their additional root and
kernel storage has an explicit high-order estimate. These checks are admission
estimates, not process memory caps; campaign jobs still require the external
CPU/RSS supervisor and independent numerical refinements.

Repeated real-Gamma evaluations in recursive boundaries reuse the existing
per-thread LRU at all working precisions. Each thread retains at most 64 entries
and an estimated 8 MiB of arguments/results. Keys include working bits and the
rounded argument, so independent precision profiles cannot reuse lower-precision
values. This memoization changes neither the Symbolica Gamma evaluator nor the
accuracy evidence required for a completed master.
