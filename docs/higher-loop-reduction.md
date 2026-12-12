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
