# RustFlow command-line interface

Build with `cargo build --release --bin rustflow`. The executable accepts one
JSON steering file and writes JSON results to standard output. All paths in the
steering file are relative to that file. Unknown fields and incompatible schema
versions are rejected. Progress, when enabled with `options.progress`, goes to
standard error.

```bash
cargo run --release --bin rustflow -- graph examples/cli/massless-bubble.json
cargo run --release --bin rustflow -- transport examples/cli/physical-transport.json
cargo run --release --bin rustflow -- transport examples/cli/algebraic-transport.json
```

## Native HEPKit graph input

The graph example references a native HEPKit model JSON and an unmodified native
DOT graph. HEPKit reads, validates and routes the graph through Linnet. Idenso and
Spenso contract its numerator; HEPKit completes the denominator basis and rewrites
the scalar numerator. RustFlow evaluates the resulting weighted integrals,
applying all numerator weights before Laurent fitting.

`scalar_products` supplies exact native kinematic assumptions as `{left, right,
value}` entries. Momentum arguments are native labels such as
`gammalooprs::P(1)`. `substitutions` supplies exact scalar parameter values; model
floating-point defaults are never used as integral inputs. Expressions are strings
and can contain exact rational-complex coefficients. Use `"1/3"` rather than a
JSON floating-point number.

Unqualified scalar symbols use the native DOT namespace `feynkit_graph` by
default; `namespace` overrides this. Native model parameters use the explicit
`UFO::` namespace. The default regulator is `eps` in the selected namespace.
`tensor_dimension` names the symbolic tensor dimension (default `D` in the
selected namespace). Use that symbol in native numerator slots, for example
`spenso::mink(D,mu)`. After contraction the CLI substitutes
`D = options.dimension - 2 eps`, with default `options.dimension = 4`.
Surviving tensor slots with another Lorentz dimension are rejected. A trace
explicitly written in four dimensions may already be the scalar `4` after
native parsing and remains that scalar; RustFlow cannot recover a symbolic
dimension from an already contracted expression.

`edge_powers` maps native internal edge IDs to signed powers. It is separate from
DOT graph metadata. `last_epsilon_power` defaults to zero. The result includes
the Laurent coefficients, independent comparison changes, verified digits,
working bits, and sample counts. This evaluates the graph's supplied scalar
numerator; it does not build a full scattering amplitude from Feynman rules.

## Progressive physical transport

The transport example supplies `derivatives`, mapping each kinematic variable to
its exact differential matrix, an ordered `basis`, its `normalization`, and a
`branch_domain` identifying the common physical sheet of its inputs. Matrices
must be regular in epsilon, or admit the optional exact diagonal epsilon
shearing described below. Without a root registry they have rational dependence
on epsilon and kinematics. Optional registered square roots use the algebraic
native API described below. This command follows regular straight paths and
rejects singularities on the selected path.

`leading_epsilon_power` and `last_epsilon_power` define the common coefficient
range. Coefficient arrays are epsilon-order-major, then basis-component-major.
Each initial `seed` supplies exact coordinates, decimal-string complex values,
absolute error estimates, independently justified `verified_digits`, storage
`working_digits`, and provenance. Working digits alone do not establish accuracy.
The supplied uncertainty is propagated and combined with independent transport
checks.

`cache_directory` contains the binary `RustFlowCache` snapshot. An existing
nonempty bank is loaded before seeds are inserted. Each entry in `destinations`
is evaluated against the progressively enlarged bank. Independently checked
intermediate physical points and the requested destination are retained, and
the snapshot is saved after every successful destination. A failed later request
therefore preserves earlier progress. Repeating an exact compatible destination
uses zero transport steps. On subsequent runs `seeds` may be omitted.

The default search compares arbitrary-precision Euclidean distances, resolving
rational distance ties exactly. Optional exact positive `distance_scales` change
the relative importance of coordinates. The branch-domain assertion must be
valid for the supplied seeds and requested straight paths; more specialized
admissibility and cost policies are available through the native library API.
Cache format, source and dependency fingerprints prevent incompatible reuse.

Both commands accept `options` for requested digits, guard digits, series order,
worker count, step/refinement limits, AMF/FT recursion, `+i0`/`-i0`, basis
refinement, initial-reduction skipping and symbolic caching. The default values
match `FlowOptions`. Persistent numerical snapshots and symbolic reduction caches
serve different purposes and use separate paths.

For uncut graphs using automatic recursive AMF boundaries, set
`options.recursive_cache_directory` to a shared directory to reuse completed
child integral vectors across jobs. The Python `EvaluationOptions` constructor
accepts the same optional keyword. Each entry is tied to its exact family,
ordered targets, regulator value, working precision, solver settings, build
and backend. Entries are checksummed and published atomically in the
`boundary-values-v1` subdirectory. Concurrent misses may compute the same
vector. A custom terminal provider bypasses this cache. These values are
finite-regulator checkpoints; the Laurent fit still requires independent
refinement to establish its verified digits. The `transport` command's
`cache_directory` holds verified physical boundary seeds with separate
accuracy and continuation requirements.

`options.arithmetic_guard_digits` (also a Python `EvaluationOptions`
keyword) defaults to zero. A positive value adds decimal digits of working
precision for prepared AMF transport and its recursive boundaries. Local
transport, recursive boundary matching, and physical endpoint projection use
the nominal accuracy targets. `guard_digits` participates in ordinary fit
precision selection. Without an explicit value, an ordinary AMF solve still
transports with automatic scratch precision, its transport check digits plus
60, and with Taylor order `max(series_order, min(3 * check digits, 240))` when
that workspace is admitted (Padé and local-coordinate transports keep the
requested order); boundary constants keep the evaluation precision. An
evaluation that reports insufficient precision, including an endpoint
divergence whose terms cancelled through at least 20 digits but still miss the
tolerance, is repeated at most twice with more arithmetic digits. Tolerances
and targets are unchanged, and every other failure is returned.

`options.interpolation_margin_digits` (also a Python `EvaluationOptions`
keyword) defaults to 64 and accepts values of at least 32. It sets the
additional working precision for automatic Laurent interpolation. Refinements
add half this margin per attempt, with an independent minimum precision
increase of 32 decimal digits between grids. The sample radii, node counts,
pole bounds and coefficient agreement requirements stay the same.

`options.epsilon_fit` (also a Python `EvaluationOptions` keyword) chooses the
grid design of automatic Laurent fits: `"narrow:n"` (pole depth `n` from 1 to
64; `"narrow"` is the default `"narrow:2"`) fits `epsilon^-n..epsilon^last`
on two small grids and widens the window when a union fit over every power
from the proven bound finds a deeper pole; `"wide"` fits every power from the
bound on the grids below. Any other value is refused before work starts. A
graph result writes `fit_window` (the accepted narrow window) and
`epsilon_fit`: the `requested` design, the proven `pole_bound`, the
`requested_window`, `accepted_by` and every grid batch (`attempts`, each with
its window or attempt, `nodes`, `radii`, `digits` and `outcome`; a pair that
repeats a rejected window on more nodes for its union fit also writes
`"union_retry": true`). See
[`epsilon-reconstruction.md`](epsilon-reconstruction.md).

`rustflow fit-plan INPUT.json` prints the first grid batch a graph fit would
evaluate, without evaluating it: the input names `loops`, optionally
`weight_pole_depth` (the deepest epsilon pole of the projection weights, 0 by
default) and `last_epsilon_power`, and the graph's `options`. The output
gives the `pole_bound` (`-2` per loop minus that depth), the batch as
`first_batch` (an entry of `epsilon_fit.attempts` without its outcome) and
its `samples`: the samples the fit evaluates at once, so the `workers` it can
keep busy. At 20 digits the default design evaluates 16 samples at four loops
and 20 at five; `narrow:4` evaluates 24 at five loops. A fit whose first
batch is refused evaluates more batches, which can be larger:

```json
{"schema_version": 1, "loops": 5, "options": {"digits": 20}}
```

`options.memory_budget` (also a Python `EvaluationOptions` keyword, in bytes)
sets the memory budget the sample workers of a sampled fit share for their
heavy phases: bytes, or a string such as `"512M"`, `"2G"` or `"off"` (the
grammar of `RUSTFLOW_MEMORY_BUDGET`; `0` and `"off"` admit every phase at
once). It wins over the environment variable, which must still be a size if
it is set. Without either the budget is half the memory the process may use,
at least 2 GiB and at most 20 GiB. It decides only when a phase runs, never a
value, and it is not part of the identity of archived samples.
The record writes the budget used as `epsilon_fit.memory_budget`
(`{"bytes": ..., "source": "request" | "environment" | "default"}`); see
[`usage.md`](usage.md#memory-budget-of-multi-worker-fits).

The wide design's grids:
Automatic Laurent fits of at most 40 digits and 12 powers `w` use compact
grids: `max(2w - 2, 16)` balanced nodes for the first two attempts, at a radius
of the form `{1,2,5} 10^-k` sized for the requested digits (1/20000 for 20
digits and nine powers) and then `8/45` of it, so no node repeats; later
attempts add four nodes and shrink the radius tenfold, contracted further
whenever a node would repeat an earlier one. The working precision follows
`(w - 1) ceil(log10(1/r))` plus the margin. Larger requests keep the bounded
`max(2w, 32)`-node grids at radii `10^-d`. A fit is accepted only when two
independent grids agree, as before.

`options.mass_mode` accepts `"automatic"` (the default), `"all"`, `"mass"`,
`"propagator"`, `"branch"`, or `"loop"`. To select particular physical
propagators, set `"deformed_propagator_slots": [2]`. Slots are zero-based
positions in the evaluated family's physical denominator list, never native
HEPKit `EdgeId` values and never irreducible scalar-product slots. The cut graph
converter preserves `GraphIntegral::propagator_edges()` order: if this list is
`[EdgeId(1), EdgeId(2), EdgeId(3), EdgeId(4)]`, slot `2` denotes `EdgeId(3)`.
Ordinary partial-fraction conversion produces family-local denominator lists;
explicit slots apply separately to each converted family. Use a named mode when
a graph decomposes into different denominator inventories.

For example, a mixed cut request can contain:

```json
"options": {"digits": 20, "deformed_propagator_slots": [2]}
```

The list must be nonempty. A supplied `mass_mode` must be `"explicit"` when
slots are present; combinations such as `"all"` plus a slot list are errors.
`"explicit"` without a list is also an error. Native family preparation checks
slot bounds; cut preparation additionally rejects cut lines. A terminal or zero
cut result still validates an explicit selection. Ordinary named placement modes
retain their existing scope, and mixed cut flow currently accepts `"automatic"`,
`"all"`, or explicit subsets of uncut physical lines.

The optional Python bindings live in this crate and are registered in the shared
host under `symbolica.community.hep.integration`; this executable uses the same
native Rust libraries.

Transport requests may include `nonzero_conditions`, a list of exact expressions
carried from IBP reduction or a kinematic chart. These restrictions participate
in cache identity and are checked at stored points and along candidate paths,
including restrictions that cancel out of the final differential equations.
Epsilon remains formal: `epsilon*s` excludes `s=0`, while a pure epsilon factor
does not exclude a physical point. Use the request's actual epsilon symbol.

## Registered square roots

An optional `roots` map registers exact radicands by symbol, for example
`"roots": {"r": "s"}` for `r²=s`. Derivative matrices use the declared symbol,
such as `"derivatives": {"s": [["eps/r"]]}`; do not put an unregistered `sqrt`
function into a matrix. Each algebraic seed supplies an explicit `root_germ`,
and each destination uses the following structured form:

```json
{
  "coordinates": {"s": "4"},
  "root_germ": {"r": "principal"}
}
```

The allowed sheet names are `principal` and `opposite`. Every registered root
must occur exactly once, using the same namespace rules as the matrices. The
principal root of a negative real radicand is positive imaginary; the opposite
sheet reverses the sign. These are local discrete sheet choices, not approximate
root magnitudes or new accuracy evidence. Missing, foreign or multiply named
root symbols are errors. A rational request without roots cannot supply a germ.
Existing plain coordinate-map destinations remain unchanged for rational input.

The example transports `Y'=epsilon*Y/sqrt(s)` with `Y(1)=1` to `s=4`, then `9`,
then `9` again. It checks progressive boundary reuse, and the repeated point is
an exact cache hit. Remove `seeds` to restart from its binary bank. The first
three coefficients at `s=9` are `[1,4,8]`. To request the opposite sheet, supply
an independently justified seed on that sheet; a principal-sheet cache entry
cannot answer an opposite-sheet request, even at identical coordinates.
Algebraic result entries include `root_germ` and `starting_root_germ`; rational
output keeps its existing format.

This steers the existing `RustFlow<AlgebraicKinematicSystem>` and `RustFlowCache`.
The CLI adds no numerical solver or second bank. Its regular cache scope is
exact rational-complex coordinates and affine paths with certified nonzero,
finite radicands and compatible endpoint germs. Root-sum denominators use the native registered-root normalization
and conservative formal norm domain. The global `options.prescription` does not
choose germs implicitly. `branch_domain` must still describe the intended
integral/logarithmic branch; local root signs alone do not establish it.
Threshold crossings require the explicit prescribed continuation declaration
below (or the equivalent native transport API); they are never inferred from a
germ or a branch-domain string. See [the algebraic cache documentation](algebraic-cache.md)
for uncertainty estimates, synchronous native-call limits and schema-5 binary
compatibility. The steering JSON schema remains version 1.

## Canonical logarithmic input

`canonical` is an alternative to `derivatives`. Exactly one must be present:

```json
"canonical": {
  "variables": ["s"],
  "letters": ["s+r+1"],
  "matrices": [[["1"]]]
},
"roots": {"r": "s"}
```

This represents `dY = epsilon sum_a M_a dlog(L_a) Y`. Variables and letters
are ordered; each exact constant matrix has the same square size as the basis.
The CLI constructs `CanonicalAlgebraicSystem` and passes it to the existing
native `RustFlow` cache orchestrator. Letters remain separate until the selected
physical path is substituted. Original letter/radicand holes and additional
`nonzero_conditions` still constrain the admissible source and path.

Run `rustflow transport examples/cli/canonical-transport.json` for progressive
transport of `((s+sqrt(s)+1)/3)^epsilon` from `s=1` through `4` and `9`, followed
by an exact repeat. Omitting `seeds` restarts its binary bank. Root registries
and germs follow the same rules as dense algebraic input. A canonical system
without roots uses plain coordinate-map destinations and supplies no germ.

Canonical output adds `representation: "canonical"` and `identity`, the native
content key of that exact canonical connection and its basis/domain metadata.
Canonical and dense identities remain distinct even for equivalent equations;
entries are never silently transferred between them. Existing dense rational
and algebraic input/output is unchanged. The steering schema remains 1 and the
same schema-5 binary bank can retain both representations.

## Accuracy-aware source retry

`options.max_boundary_attempts` controls how many compatible cached sources may
be tried when propagated uncertainty or numerical refinement fails the requested
accuracy. Its default is 8 and it must be positive. Sources retain the existing
cost-policy order. Only accuracy failures trigger another source; cancellation,
invalid inputs, unsupported domains and other numerical errors propagate.

A successful result that needed more than one source includes `boundary_attempts`.
Each entry records the exact restart coordinates, decimal-string MPFR cost,
source verified digits and `accepted` or `accuracy_rejected` outcome. Rejected
outcomes include their accuracy reason, and registered roots include their germ.
Ordinary single-source results, including exact hits, keep their existing JSON
fields. Failed attempts do not alter the bank; completed earlier destinations
remain saved. See [Accuracy-aware cached boundary selection](accuracy-fallback.md)
for the native diagnostics and failure semantics.

## Prescribed threshold continuation

`continuation` opts the existing transport command into the native prescribed
contour planner. It is available with rational derivatives, dense registered-root
systems and canonical logarithmic input. Without this field, the existing strict
straight-path behavior and output shape are unchanged.

```json
"continuation": {
  "kind": "prescribed_affine",
  "domain": "lower physical s half-plane; no additional winding",
  "prescriptions": [{"polynomial": "s", "side": "-i0"}],
  "unprescribed_side": "-i0",
  "homotopy_admission": "all_planner_routes_in_declared_domain"
}
```

Every field in this declaration is required. The prescription sides are exactly
`+i0` or `-i0`. Polynomials use the request namespace and physical variables only;
root symbols, epsilon, unknown variables and nonpolynomial expressions are
rejected. The native planner determines each local bypass from the restricted
polynomial and checks the exact source domains along the resulting complex
route. No second solver or cache is introduced.

`homotopy_admission` is an explicit caller assertion that **every candidate-to-
destination route generated by this policy belongs to the declared integral
homotopy domain**. It does not certify that assertion. Local root sheets do not
determine logarithmic/integral monodromy, and the CLI cannot infer global sheet
membership from endpoint coordinates. If a problem needs a more selective
route predicate, use the native `HomotopyAdmission` callback. Arbitrary loops and
additional windings are outside this affine planner interface.

Run `rustflow transport examples/cli/prescribed-transport.json`. The example
continues `Y'=epsilon*Y/sqrt(s)`, `Y(1)=1`, below `s=0` to `s=-1`, then `-4`, then
repeats `-4`. Seeds and destinations still require explicit registered-root
germs. The first three coefficients at `s=-1` are `[1, -2-2i, 4i]`; the endpoint
root is opposite to the principal square root. The next destination reuses a
verified physical cached point and the repeat is an exact hit. Removing `seeds`
restarts from the same binary bank.

Routed output additionally reports the native `identity` and canonicalized
`continuation` descriptor. The exact ordered polynomials, prescription sides,
default side and domain are part of that typed identity; changing the route
policy does not silently reuse an ordinary or differently prescribed boundary.
Canonical input also retains its existing representation field. The steering
schema remains 1 and binary banks use schema 5. Only independently checked
physical endpoints are retained; contour detours are not silently treated as
physical source points. A rejected germ or route cannot mutate that destination
in the bank, while previously completed destinations remain saved.

## Diagonal epsilon shearing

For a dense `derivatives` input, including registered square roots, `"epsilon_shearing": true` asks the existing
native adapter to find integer weights with
`I_i = epsilon^weight_i J_i` such that every physical derivative matrix for J is
regular in epsilon. Weights have maximum zero. This is one restricted gauge
class: a negative constraint cycle is a typed failure, not a claim that every
nondiagonal transformation is impossible. Explicit shearing is rejected for
canonical inputs, which are already epsilon regular. Omitting the flag keeps existing behavior.

The top-level `basis`, `leading_epsilon_power`, `last_epsilon_power`, seed values
and output coefficients continue to refer to the **original I basis**. The leading
power must be a justified global pole bound along the declared domain, not merely
the first nonzero coefficient at the source. Epsilon-singular derivatives can
generate a pole in a component that vanishes at the source.

A seed may specify `last_epsilon_power` separately; it defaults to the requested
output last order. Its arrays cover every original power from the top-level
leading bound through this explicit seed last order. To recover original outputs
through H, the transformed bank needs coefficients through
`H - min(weight)`. Supply the corresponding extra original source orders. Missing
high coefficients are rejected, including when the bank already contains a
compatible endpoint; they are never guessed to be zero. Extra supplied rectangular
source orders are retained for later compatible queries. The optional seed range
also works without shearing.

Run `rustflow transport examples/cli/epsilon-shearing-transport.json`. This example
has `I1'=I2/epsilon`, `I2'=epsilon*I1` and exact initial values
`I(0)=[0,1+epsilon]`. It declares the global bound -1 and requests original output
through zero, while supplying source coefficients through +1. The cache basis is
`J=[epsilon*I1,I2]`, with weights `[-1,0]`. The returned pole and finite coefficients
of I1 both equal sinh(s), and I2's finite coefficient equals cosh(s).

The binary bank stores the explicitly rescaled identity and ordinary native
transport results; outputs are restored to the original requested range before
a destination is saved. JSON `epsilon_shearing` metadata records both identities,
weights, original output range and requested cache range. The top-level `identity`
field names the original basis of the returned coefficients; the nested
`epsilon_shearing.cached_identity` names the binary bank basis. Original
denominator restrictions, normalization, branch domain, prescribed-contour
metadata and source uncertainty remain attached.
Original-basis entries cannot become rescaled entries by relabeling; conversion
checks identity, range and evidence. Source accuracy caps are unchanged.

A restart uses the same flag, original equations/basis/domain and requested range;
`seeds` can be omitted when the rescaled bank already covers it. The optional
`continuation` declaration applies unchanged. No new contour or numerical solver
is used by this CLI option.


Registered-square-root `derivatives` can also set `epsilon_shearing: true`.
Source and destination `root_germ` declarations remain mandatory. Source
coefficients and returned values still describe the original basis; the nested
`epsilon_shearing.cached_identity` names the transformed bank, while the top-level
`identity` names returned original values. Root sheets are not redefined by the
epsilon gauge. Raw denominator/norm restrictions and prescribed continuation
metadata remain enforced on transport and exact cache hits. `canonical` input
continues to reject explicit shearing rather than silently ignoring the option.

## Taylor step proposals

`options.step_size_strategy` accepts `"predicted"` (the default), `"halving"` or
`"bracketed"`. All use the same Taylor-tail, midpoint/endpoint defect, domain and
branch checks. Predicted transport starts each identity-coordinate Taylor chart
at the largest step whose retained Taylor tail meets 2^-16 of the tolerance,
within half the distance to the nearest singular point, and halves a rejected
proposal as halving transport does. Singular points are the roots of the exactly
cancelled denominators of the connection; roots of declared nonzero domains
(guard roots) still shape the contour but do not shorten a chart.
Mapped-coordinate and Padé charts keep the halving proposals.
Bracketed transport can test up to two larger steps after a first successful
halving, reusing that Taylor chart. It is opt-in while broader performance
coverage is gathered; its measured improvement on one five-point leg is not a
general speed guarantee.

`options.max_steps` limits all acceptance-predicate evaluations, including
successful candidates later superseded by a larger successful step. Transport
output includes `predicate_evaluations`, `steps` (committed segments),
`rejected_steps`, and `superseded_successes`. An exact cache hit has zero transport
counts. Cache identity and accuracy requirements are unchanged; either strategy
can use a mathematically compatible, sufficiently accurate cached boundary.

`options.local_coordinate` accepts `"identity"` (the default) or
`"balanced_mobius"`. The latter uses regular boundary-centered Möbius charts
through the same acceptance checks and cache. See [local coordinates](local-coordinates.md)
for the supported maps and remaining predivision work.

Transport results also include `conditioning_digits`, the minimum checked
arithmetic-conditioning tolerance along the retained path and compared profiles.
It is `null` for exact cache hits, whose existing accuracy evidence is retained.
This diagnostic is separate from working precision and from a global error proof.

`options.residual_arithmetic` accepts `"ball"` (default) or
`"adaptive_integer"`. The latter tries bounded native integer source-defect
products for rational and epsilon Taylor charts, with conservative same-chart
ball fallback. Registered-root charts and Padé candidate arithmetic are unchanged.
See [arithmetic, limits and validation](adaptive-integer-residuals.md).

## Native positive-energy cut graphs

The `graph` operation accepts an optional `cut` selection. The diagram must
already contain native HEPKit cut partitions (for example stable DOT emitted by
`FeynmanDiagram.to_dot()`); no separate Boolean-edge cut parser is used.

```json
"cut": {
  "index": 0,
  "future_channel": ["1"],
  "loop_prescriptions": ["insensitive"],
  "epsilon_samples": ["1/13", "1/17"]
}
```

Channel coefficients and epsilon samples are exact rational strings. Channel
coefficients follow the native independent external basis, and prescriptions
follow its loop basis. Prescriptions accept `+i0`, `-i0`, and `insensitive`;
current automatic physical support is specified in [cuts.md](cuts.md).
Existing `edge_powers` can raise a cut; numerator cancellation of a required cut
returns zero only after domain admission. The shared native dispatcher applies
all numerator weights before sample fitting and retains cut IBP conditions.

With `epsilon_samples`, the result has operation `cut_graph_samples`, native
precision real/imaginary decimal strings, working bits, and
`verified_digits: null`. Omit `epsilon_samples` to obtain operation `cut_graph`
with independently refined Laurent coefficients through `last_epsilon_power`.
Both outputs include retained preparation `nonzero_conditions`. The cut APIs
use existing native model/graph/tensor owners and do not create numerical cache
entries or infer a cut from the imaginary part of the whole diagram.
