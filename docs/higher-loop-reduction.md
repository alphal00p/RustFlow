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
