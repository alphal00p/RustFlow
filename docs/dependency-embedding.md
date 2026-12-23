# Embedding the Python bindings

The optional `python` feature exports native PyO3 classes for registration by a
shared host extension. `python_stubgen` additionally enables stub metadata. This
crate does not build a second Python extension. PyO3 0.28 and the Symbolica
`python_export` API are shared with the community host.

For a fresh consumer checkout, follow the [published-input setup
recipe](clean-community-build.md). The checked-in manifests and locks fetch the
native owners directly from public Git sources. They require no local patch
application or sibling checkout. The community manifest and lock select its
RustFlow runtime revision.

The standalone root and community host each own their Cargo patch tables;
Cargo ignores a dependency's patch table. Both source HEPKit, Linnet, Spenso
and Idenso from the canonical `https://github.com/alphal00p/gammaloop`
repository. The standalone manifest declares every GammaLoop crate and RustRed
with `branch = "main"`; `Cargo.lock` holds the exact commits, GammaLoop
`8e703406f3780138247c878e6bb855696e88be79` and RustRed
`df9060ce364d007157c702a9edd95bd67cd2ab00`. An embedding workspace must
declare the same `branch`: Cargo treats `branch = "main"` and a `rev` as different
sources of the same crates, even where both name one commit, and would build the
crates declared by `rev`, and those they need from that repository, twice with
incompatible types. The workspace's own lock decides the commits. To use the ones
RustFlow was tested with, give them to `cargo update --precise`:

```sh
cargo update feynkit-graph --precise 8e703406f3780138247c878e6bb855696e88be79
cargo update rustred --precise df9060ce364d007157c702a9edd95bd67cd2ab00
cargo update symbolica --precise 04c35556ce91528d27195e1875d59b22007d0974
```

Each command moves all packages of its repository. RustFlow, RustRed and Symbolica must
move together: the community branch made `Ring::nth` generic in `efde0861`, and RustRed
follows from `5d36be2f` on. An older RustFlow or RustRed does not compile with a newer
Symbolica, nor the other way round.

A workspace without a lock takes the heads of the branches, and so does a plain
`cargo update`. The heads move often: during 23 December 2026 GammaLoop went from `eabee2a7`
to `f59b3681` and Symbolica from `04c35556` to `bea92f65`. RustFlow's tests were run with the
commits in `Cargo.lock` only. To hold Symbolica at the tested commit, the three Symbolica
lines of the patch table below may say `rev = "04c35556ce91528d27195e1875d59b22007d0974"` in place of
`branch = "community"`. RustFlow, GammaLoop and RustRed ask for these crates by version, so
only the patch table of the workspace root selects their source, and there is no second copy.

The former fork-based package overrides have been
removed. Historical validation reports
retain their original owner revisions.

The current lock selects Symbolica 3.0.2, Numerica 3.1.0 and Graphica 3.0.1
from commit `04c35556ce91528d27195e1875d59b22007d0974` of the official `community`
branch, which GammaLoop's own manifest also names. RustRed's rules exclude the
index values at which a weight of their derivation has a pole, even where the
rule itself is regular. RustRed's core Cargo package is
`rustred`; its experimental `reconstruction` feature remains disabled. Native
and Pyodide consumers select one shared arithmetic backend. `python` enables
the native automatic evaluator; `python_wasm` enables its serial portable
counterpart. The core `automatic` feature is independent of `native` and can
be paired with `wasm`. See [WASM support](wasm.md).

The host additionally pins Vakint separately at
`6203c6cbba6ae5e90329ba5081fad55319e678db`; it remains native-only. Run the
root-scaling regression when changing the numerical dependency graph:

```sh
cargo test --locked --test symbolica_root_scaling
```

## Shared upstream Symbolica revision

Physical nonplanar boundary preparation exposed an exact-zero-policy bug in
Symbolica's checked division and inversion. The [minimal reproducer and
validation](symbolica-exact-division-mre.md) explain the failure. The correction
was first published in community commit `c3408e4ba1d3bdd4ea55678fad50e27009be13d4`.
That commit is no longer on any branch of the rewritten community history; the
same patch is `07fc5edf`, an ancestor of the current `community` branch.
The branch retains that fix and the earlier polynomial
root-convergence correction (`473f49a6`), and adds the generic C++
complex-constant export fix (`8fddba9e`). Upstream has rewritten this branch
before; `Cargo.lock` keeps the tested commit until `cargo update` selects a new
branch head. An embedding workspace copies this whole table:

```toml
[patch.crates-io]
symbolica = { git = "https://github.com/symbolica-dev/symbolica", branch = "community" }
numerica = { git = "https://github.com/symbolica-dev/symbolica", branch = "community" }
graphica = { git = "https://github.com/symbolica-dev/symbolica", branch = "community" }
symbolica-typst-plugin = { git = "https://github.com/symbolica-dev/symbolica-typst-plugin", rev = "57b7455b37c30f4f87353c0073e49f5225e937ab" }
```

The fourth line is required even without Python. GammaLoop's Spenso and
Spynso3 declare `symbolica-typst-plugin` as a crates.io dependency, which is not
published there, and Cargo resolves optional dependencies when it writes a
lock. GammaLoop's own patch table supplies it only inside GammaLoop's workspace.

The former shared revision `4b15efef` is on no branch or tag of
symbolica-dev/symbolica. It stays reachable through the annotated tag
`rustflow-4b15efef` and the branch `loop_me_pyamplicol` of the fork
`https://github.com/ValentinHirschi/symbolica`, in the same GitHub repository
network, and as an ancestor of `refs/pull/163/head` (`3e2317a6`) of
symbolica-dev/symbolica, the head of the closed pull request #163.

Each checked-in lock selects one immutable commit. Once dependencies are
fetched, `cargo metadata --locked --offline --format-version 1` checks the graph
without rebuilding. Exactly one instance of each of these three packages must
resolve from that upstream revision. The two-line local patch and isolated
`1fbdb0a` checkout are retained only as diagnostic history; neither is an active
dependency override. Normal builds use the public manifest patch tables and
checked-in locks. Remove stale development overrides from a publication build;
otherwise Cargo may select a different source than the declared public pins.

A dependency/source change creates a new numerical cache identity. Earlier
snapshots retain their original provenance and are not silently reused with
the updated graph.

Large exact coefficients exposed a separate problem in Symbolica's convenience
coefficient collector. The [standalone reproducer](../tools/mre/symbolica-coefficient-list/README.md)
shows a nonzero coefficient of order `10^309` being discarded by its statistical
zero test. RustFlow therefore selects Symbolica's exact expression field and
native polynomial grouping explicitly. This uses the same official dependency;
no local Symbolica patch is needed for the workaround.

Before this conversion, the library bounds total polynomial degree at 100,000
using Symbolica's expression traversal. This also prevents the native converter's
unsigned-to-signed exponent cast from silently wrapping very large powers.
Function arguments and opaque power coefficients retain their literal meaning.
Native conversion can expand polynomial coefficients in unrequested variables;
the degree bound is not a general bound on the number of multivariate terms.

## Public native owners

The required HEPKit extensions have been consolidated into the canonical
`main` branch. It provides the graph, parameter and tensor operations
documented in [hepkit-integration.md](hepkit-integration.md). RustFlow reuses
those implementations. Historical fork pins and upstream review links in older
validation reports describe those tested artifacts, not the active source.

Native borrowing uses `PyIntegralFamily::as_family`,
`PyKinematics::as_kinematics`, `PyModel::as_model`, and the checked
`PyFeynmanDiagram::as_shared_diagram`. The latter returns a borrowed
`Arc<FeynmanDiagram>` so the evaluator can clone the shared owner before
releasing the GIL. It preserves complete-selection checks and leaves upstream
`as_diagram() -> PyResult<&FeynmanDiagram>` unchanged. No native model, diagram
or kinematics is serialized and reparsed at this boundary.

`Model::expand_parameters` performs exact transitive substitution using
Linnet's dependency ordering and rejects cyclic definitions. External and
value-only parameters remain symbolic. Both sides of each substitution are
literal Symbolica patterns, including names ending in underscores. Numeric
model defaults are not inputs to exact loop-integral evaluation.

The host's [Vakint revision `6203c6cbba6ae5e90329ba5081fad55319e678db`](https://github.com/ValentinHirschi/gammaloop/commit/6203c6cbba6ae5e90329ba5081fad55319e678db)
is based on `8d6c8f7b14f2438126819328e20a10e6caf9e0b7` and aligns its RustRed
references with the host. Its FeynKit dependencies resolve to the shared owner
through the host's patch table. Replacing Vakint with the crate from the HEPKit
owner revision would discard that distinct implementation.

For a custom embedding workspace, carry this crate's crates.io patch table
into the owning workspace and declare every companion crate from GammaLoop with
`branch = "main"` (and RustRed likewise if the host declares it directly). Verify
the resolved graph and lock
contain one source and revision per owner. The community host's package checks validate native and
browser dependency ownership, including disabled RustRed reconstruction.

`.cargo/config.example.toml` is optional and intended only for standalone
RustFlow development against a local native-owner checkout. It contains no
Vakint override and is not part of the public build recipe. Do not copy it over
the community host's source-fingerprint configuration. Local source overrides
require a deliberate lock update and a new cache identity; keep machine-local
paths out of published manifests and locks.

The six historical `scripts/patches/hepkit-*.patch` files retain the earlier
`9d086ce`/`fc9ee6aa5` reconstruction history. Current public builds fetch the
ported owner revision directly. Component validation and complete native
notebook acceptance remain separately recorded results.

## Source-sensitive cache identity

A Cargo build script knows its own manifest but cannot reliably discover the
workspace of the executable embedding it. Therefore the **host** must set
`RUSTFLOW_WORKSPACE_MANIFEST` to its owning manifest, for example in the host's
`.cargo/config.toml`:

```toml
[env]
RUSTFLOW_WORKSPACE_MANIFEST = { value = "Cargo.toml", relative = true }
```

Cargo resolves this path relative to the directory containing `.cargo`. For
standalone builds the current crate manifest is used automatically. Hosts must
activate the binding feature in their dependency declaration. If the outer Cargo
invocation changes host features, forward those flags explicitly; for example,
a native stub build using `--no-default-features --features python_stubgen` sets
`RUSTFLOW_WORKSPACE_FEATURES=python_stubgen` and
`RUSTFLOW_WORKSPACE_NO_DEFAULT_FEATURES=1`. The build verifies the resolved
RustFlow feature set against its actual Cargo feature environment and rejects a
mismatch. This prevents a stub build from fingerprinting the default host graph. The build script
runs offline, locked Cargo metadata against this manifest and rejects a graph
that does not contain the actual current crate. Dependencies must already be
fetched, as with any offline build. Source overrides must be declared in Cargo
configuration or the manifest, not exclusively in transient `--config` command
arguments, so the nested metadata invocation sees the same graph.

A host has to set `RUSTFLOW_WORKSPACE_MANIFEST`, otherwise the digests describe the lock of
RustFlow and not the lock of the host. The two can differ, because RustFlow's manifest names
branches: hosts with different RustRed commits then have the same cache identity and can share
stored reductions. `cargo install` needs `--locked` for the same reason, because it ignores the
lock otherwise.

The fingerprint incorporates the owning workspace manifest and lock, Cargo
configuration (including `$CARGO_HOME/config.toml`), resolved package identities and features, and actual Git/path dependency
contents, including workspace manifests and model data. Registry package
checksums come from the owning lock. The existing `RUSTRED_RUNTIME_ARITIES` build setting is also recorded without
changing RustRed's solver registry. Build directories and Git administration
are excluded. Directory change tracking catches added source files as well as
changes to existing files. Package contents are hashed with relative labels;
embedded `fixtures/gg-hg` data is included in the owned code identity, and
source edits invalidate caches even when the package version and Git HEAD are
unchanged. No fallback to guessed sibling checkouts exists.

The build also records `dependency-metadata.json` in its Cargo `OUT_DIR` for
inspection. A dependency update changes the cache identity; existing snapshots
remain subject to the normal incompatibility checks rather than being silently
reinterpreted under a different algebra kernel.
