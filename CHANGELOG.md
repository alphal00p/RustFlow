# Changelog

## Unreleased

### Added
- `collocation::transport_with_shifts`: changes of the start values in twelve sets go through a transport beside the values
  (`LaneTransport::shifts`, at no cost beyond the estimate of the errors), and `SystemSource::all_shifts` gives those of all
  functions. A sum of integrals then knows how its errors cancel, which moduli of errors do not show.
- `collocation::transport_with_shifts_at`: the shifts also at given places of the way (`LaneTransport::shifts_at`), so that one
  transport makes start values with their shifts for several others.
- Guards for programs that run a flow in steps (`guards`): a state file bound to all settings, the content of the inputs
  and the digest of the program (`RunIdentity`, `StateFile`), start values in their own equations (`check_start`), turns
  around a singular end point with a log that has every tail, refused ones too (`Turns`, `TurnLog`), and a regular part
  that one more turn has to confirm (`Turns::regular_part`). `linear_source::StartReport::refuse_contradiction` refuses
  start values that their relations contradict. See `docs/run-guards.md`.
- Canonical kernel (`algebraic::CanonicalKernel`, `RustFlow::transport_from`, `RustFlow::evaluate_single_pass`): single-pass
  transport of canonical d-log systems along real segments without exact path algebra, in Symbolica's `DoubleFloat` or MPFR,
  with shared-reference calls for concurrent use; the checked `evaluate_to` is unchanged. See `docs/canonical-kernel.md`.
  - Exact: whether a singular polynomial vanishes on the closed segment (closed forms up to degree two, quadratic zeros
    from the exact discriminant, Descartes' rule and Sturm's theorem beyond); linear zeros, real or complex; lower
    bounds of the distances of the zeros from the chart centers (the zeros of a polynomial with a zero next to the
    segment with inclusion radii from their Weierstrass corrections and the bounds of their rounding, computed again at
    up to 2048 bits where those are not small next to their distance from the segment; distances below the binary64
    resolution from the exact center, rounded down); the chart centers; the restrictions of root-free radicands and
    letter parts to the segment, Taylor-shifted to each chart center before rounding; letter parts `P + Q m` whose terms
    cancel, from the exact restrictions of `P`, `Q` and the norm `P^2 - Q^2 m^2`; every radicand with its constant
    content; the root sheets at both ends of the segment, from the exact radicand values there. Each chart is expanded
    in its own step.
  - Error estimate per step from a bound of the truncation over the whole step by moduli: the products that the
    recurrence leaves out, and the tails of the letters' series beyond the order, which letters that are polynomials
    along the segment bound through their exact remainder `L' - L S` and their zeros, with the largest coefficient of
    the whole restriction tested against the double-double domain and tiny quotients scaled in MPFR, and beyond the
    degree 1024 through their zeros alone (even powers of roots with polynomial radicands reduced to such polynomials
    and restricted exactly; radicands polynomial along the segment where the restricted denominator divides the
    numerator exactly; groups whose polynomial factor vanishes along the segment left out where the degrees of the
    moving variables make a part long). Letters with roots that vary there: an estimate from all their terms, expanded
    past a bound of their order of vanishing from their norm (`2^rank D` from the degrees of the restricted factors),
    and a shorter step where the last terms still fall more slowly than one half (for a lacunary series from its
    previous burst), or rise within the last six; on a step whose powers leave the binary64 range the terms are formed
    with wide exponents. The differential defect at the end and the middle of the step and the solution's Taylor tail as
    further checks; and the rounding (letter parts by the cancellation of the terms of their value and of their
    derivative coefficients, each term with its count of rounded factors). A chart whose first step is rejected while a
    polynomial letter has a higher degree than the order is expanded to that degree. Propagated by a weighted Dyson
    bound and componentwise through the sparse connection, the rounding and the tails of its entries included; the
    smaller bound is reported. The binary64 accounts never vanish below its range (rounding units by exponent
    arithmetic, letter estimates, constants' moduli and products of moduli below the normal range with a wide exponent,
    positive floors, floors of supplied evidence rounded upward beyond 307 digits), a whole-step bound or integral
    beyond that range shortens the step, and a weighted bound that overflows loses the minimum.
  - Double-double arithmetic only inside one domain: each component of every imported or formed number zero or of a modulus
    in `[2^-400, 2^400]`, and components of coefficients of the solution also below it when their error bound lies in it;
    MPFR otherwise, from the start or after the double-double run. A double-double run whose rounding exceeds its budget is
    first repeated with a relaxed budget while the requested digits stay reachable, and not escalated when the inherited
    boundary error alone already misses them.
  - `transport_from` checks the source's dimensions, stored precision, claimed accuracy and point domain on the kernel path
    and on exact-coordinate hits, and caller conditions along the whole segment; non-finite values and accounts, and steps
    or distances below the binary64 range, are `Error::Numerical`. `KernelRequest::new`, `with_complete_errors`,
    `KernelDiagnostics::{budget_digits, budget_relaxations}`; `KernelDiagnostics`, `KernelSolution`, `KernelTransport` and
    `KernelRequest` are `#[non_exhaustive]`; a root germ that does not name exactly the registered roots is reported as such.
- Algebraic kernel (`algebraic::AlgebraicKernel`, `RustFlow::{kernel, transport_from, evaluate_single_pass}` for
  `AlgebraicKinematicSystem` and `KinematicSystem`): single-pass transport of general algebraic systems, `A_0 != 0`
  included, along real segments and paths of several segments (`transport_path`). Every entry is brought to an exact normal
  form once per system; a segment costs integer restrictions, exact decisions about singular points and exact Taylor shifts.
  Double-double arithmetic, fixed-size multiprecision numbers (188 to 508 bits) with a fixed-point recurrence, MPFR beyond.
  Error estimates per coefficient: truncation over the whole step, with the remainders of the entries' series bounded through
  every product, quotient and square root; rounding of the entries and of the recurrence; and propagation by signed propagators
  of the strongly connected blocks of `A_0` and of the whole connection, whose own errors are included.
  The canonical kernel and the checked `evaluate_to` are unchanged. See `docs/algebraic-kernel.md` and
  `examples/algebraic_kernel_benchmark.rs`. Its test data in `fixtures/qcd-hj` are licensed under 0BSD, see
  `fixtures/qcd-hj/LICENSE.md`.
- Collocation transport (`collocation`, `docs/collocation.md`): linear systems between regular points by one polynomial on the
  whole way, from some tens of samples of the matrix. False poles of the matrix may lie on the way; true singular surfaces are
  given as walls and tested exactly. Several values of one parameter side by side; suppliers from exact rational and
  algebraic systems, functions and stored samples (`ConnectionSource`); error estimates, no bounds, from last coefficients,
  defects and start values. A zero of a denominator that the points do not resolve is refused with its place, however small
  the change next to it is, since the change can grow behind it. The exception is a false pole by itself in a cell, if samples
  of the matrix next to it show (numerically, this is no proof) that all solutions are regular there and none is as small as
  the second power of the distance. If one is as small as the distance, the errors of the cell get the factor 2, which is
  chosen and not derived. `close_poles` in the
  report says whether the zeros were known and tested. No target counts as met if they were not found, or if the source does not
  state them: functions, stored samples without them, an unreduced linear system. For such a source the option
  `nothing_nearer` states that no singular point, a false pole of the matrix included, is nearer to the way than a distance,
  and the target rests on it.
  Every cell tests the equations at 16 further points (`check_points`). They can miss the largest defect, fewer of them
  more often.
  The errors of the start values of up to 64 functions are carried one by one, and for more with
  `StartErrors::SumOfModuli`. The default only estimates them for more, and can be too small if they have a common
  cause: 1.64 times was seen for 200 functions, and no limit is known. `start_errors` in the report says which was used.
  The stated error belongs to the written value, provided the points resolve the true solution: `error_growth` says
  whether the growth of the equations between the points was tested, which needs a source with known denominators or
  `nothing_nearer`, and `require_tested_growth` refuses otherwise. No target counts as met without this test. If errors
  fall and grow by more than binary64 numbers show, in a cell or below the rounding of others (`BeyondBinary64`), the
  stated errors can be wrong by any factor and must not be used. All of
  them are estimates that were tested on examples, no bounds and no certificate, also with `Tested` and
  `target_met`: in systems whose functions fall and rise next to pairs of zeros the stated errors were up to 2e7 times
  too large. `docs/collocation.md` names the systems, and the tests `known_to_be_wrong_…` hold them.
  The end of a cell counts only if it is ten times its own rounding. This new condition divides cells in some systems
  whose errors fall far (15 to 32 cells in one test system); values there changed by less than their stated errors.
  `value_test` says whether the values agree with those of a `repeat` with at least 60
  % as many new points, an option that is off by default. This is no proof that they are right. No target counts as met
  if a value changes in the repeat or the repeat fails.
  The other engines are unchanged and do not use it.
- Complex paths in the algebraic kernel (`docs/complex-paths.md`): `AlgebraicKernel::transport_path` takes points with
  Gaussian rational coordinates. A complex segment is restricted exactly (Gaussian integer polynomials in the segment
  parameter); a factor that is complex there enters the charts as `|q^d F|^2` with the conjugates of its powers in the
  numerators, which become complex; every root is followed by its value and its sheet is reported; whether a singular
  polynomial vanishes on the segment is decided exactly. Real segments are restricted and transported as before, to the
  last bit. `AlgebraicKernel::{plan_path, transport_prescribed}` with `PathPrescription`, `SideRule` and
  `ImaginaryDirection`: paths across the real loci of the singular polynomials on the side of a `+i0` prescription
  (directions such as `m^2 - i0`, `s + i0`, or declared polynomials), with exact crossings and sides, bridges whose
  triangles are certified free of other singular points by the argument principle (Cauchy indices from Sturm sequences),
  and the sheets at the destination decided exactly; paths that bring roots to non-physical sheets are refused. Complex
  parameters as Gaussian coefficients or as variables moved into the complex plane.
- `AlgebraicKinematicSystem::prepare_connection` and `PreparedAlgebraicConnection::prepare_segment`: one exact preparation of an
  algebraic system for any number of straight segments, instead of a pullback and a preparation for each. Exact pole factors
  whose roots do not converge at the working precision are solved with more bits. See `docs/algebraic-preparation.md`.
- `PreparedAlgebraicConnection::{to_bytes, from_bytes, signature, FORMAT_VERSION, SOURCE_DIGEST}`, `AlgebraicKinematicSystem::connection_signature` and
  `algebraic::ConnectionSignature`: a prepared connection as bytes, read back in another process (or in WebAssembly) in place
  of `prepare_connection`, with the same transports to the last bit. Versioned and hashed; the reader refuses another format,
  RustFlow source, caller key or signature (symbols by name, variables in any order, dimension, orders), and data behind a valid
  hash where they would make the restrictions or the kernel panic or work without bound, with `Error::Cache`, never a panic; it
  allocates no stated length before the bytes are there and defines no symbol. Integers are stored independently of the platform
  and of Symbolica's integer backend. See `docs/algebraic-preparation.md`.
- Typed boundary evidence: `transport_cache::EvidenceKind` (`Recomputed`, `Supplied`, `KernelEstimate`) with
  `BoundaryAccuracy::{evidence, is_kernel_estimate, kernel_hops}`. Kernel estimates are complete per coefficient and are
  inherited by the next kernel transport without the uniform `10^-verified_digits` floor, so chains of kernel transports do not
  fail on it; their advertised digits still fall by up to two per hop down to the requested digits. The kind is kept by
  exact-coordinate hits and reindexing, never read from the provenance, and defaults to `Supplied` when deserialized without
  it. A kernel boundary's provenance records its hop count and its origin instead of nesting every hop. The binary boundary
  cache format is version 9.
- Higgs+jet physical helpers (`docs/gg-hg-physical-helpers.md`): `PluginFamilyKind::physical_root_sheets` and
  `HiggsJetIntegralSystem::physical_root_germ` (the `+i0` root-sheet rule of the form-factor projector, which now uses them);
  `HiggsJetChamber`, `PluginFamilyKind::chamber` and `HiggsJetIntegralSystem::chamber` (signs of `s`, `t`, `u` and of every
  linear radicand, including `s - b` and `4 - b + s` for the nonplanar family; a necessary, not sufficient, test for straight paths,
  meant for callers' own banks; `HiggsJetIntegralSystem::evaluate` now admits only sources of the destination's chamber, with
  unchanged results and cost, since its exact straight-path admission runs first and already rejects sources across those
  surfaces); `PLANAR_MATHEMATICAL_FINGERPRINT`, `NONPLANAR_MATHEMATICAL_FINGERPRINT` and
  `PluginFamilyKind::mathematical_fingerprint`; `PluginFamilyKind::registered_roots`, `HiggsJetIntegralSystem::roots` and a public
  `gg_hg::data::get`; a public `BoundaryIdentity::validate_point`; `HiggsJetFormFactors::from_systems` (no second load of both
  systems) and `evaluate` with the three nonplanar boundaries that carry weight (`uses_first_nonplanar_crossing`).
- `SystemSource::all_values_at(&solution, x, digits)`: the dependent functions inside a way, also where a relation divides by
  zero and the function is regular: there they are interpolated from places on both sides. If these do not give one value, the
  error starts with `linear_source::NOT_ONE_VALUE`. The search for zeros of singular surfaces on a way no longer tries
  points that need the longest numbers a second time by themselves.
- Singular surfaces of an unreduced linear system (`SystemSource::{singular_surfaces, with_surfaces}`,
  `linear_source::SingularSurfaces`): the surfaces on which some solution is singular, found once and exactly for all lines
  and values of the parameter and stored in a file. A transport then tests what lies close to the way (`close_poles` is
  `Tested`) without `nothing_nearer`, and false poles, where all solutions are regular, cost nothing. See
  `docs/linear-system-source.md`. `SystemSource::on_the_way` says in words what they mean for one way: clear, crossed and regular
  there by a second way, stopped, or not tested.
- `collocation::cross`: over a true threshold on a straight real way, with samples at real points alone. The solution is taken as
  a regular part and a regular part times a known power of the distance; the caller states the exponent and the side. A wrong
  exponent, a logarithm and a wrong place are refused, **a wrong side is not noticed**. `collocation::meetings` lists the walls on
  a way. See `docs/collocation.md`, "Across a threshold".
- Differential equations from an unreduced linear system (`linear_source::{LinearSystem, SystemSource}`): a source of `A(x)`
  for transport by collocation that replays one elimination of sparse equations, recorded modulo a 62-bit prime, in
  fixed-point numbers of limbs of 52 bits for eight values of the parameter at once (AVX-512 IFMA or AVX2 if the
  processor has them, the same bits without them); beyond 12 limbs in MPFR. Exact control of the record on every line, modulo two primes;
  the loss of every entry measured at every sample, an estimate and no bound; files with a digest, `reduce_words` for linear combinations at one point, also for those that reduce only
  as a whole. Functions that the equations express by others are taken out of the matrix; their relations test the start
  values (`start`) and give them at the end (`all_values`). See `docs/linear-system-source.md`.
  A sample is one replay in place of two: it carries its own loss, and a checksum in every row stands for
  the comparison. Blocks with real equations are solved eight lanes at once. Five transports took 2.1 to 2.7 times fewer
  instructions. Rows of up to 16,383 entries stay in the vectors, several points with four, two or one lanes share one, and
  a source may offer the bits that cost it little (`suited_bits`).
  The kernels, also those of complex points and of `collocation::cross`, are chosen when the program runs: AVX-512 IFMA,
  AVX2 with FMA, or ordinary Rust on every other processor, all with the same bits. Three whole transports took 2.5 to 3.3
  times as long with AVX2 as with AVX-512 and 11 to 13 times as long in ordinary Rust. `collocation::instructions` names
  the running one, `RUSTFLOW_VECTORS` forces a slower one.
  - Lines through complex points: the record serves them as it is, and a replay with real and imaginary parts in the same
    limbs gives the samples. A way around a threshold is a transport for each straight part. Words and relations
    still need real points.
- Stage timing (`stage_timing::collect`): opt-in exclusive wall-clock accounting of the stages of a transport on the calling
  thread, with one record per precision/order profile.
- `examples/gg_hg_transport_benchmark.rs` and `scripts/gg_hg_transport_table.py`: times and accuracy of the checked call, one
  fixed integration and the canonical kernel on the supplied Higgs+jet boundary records. See `docs/gg-hg-transport-benchmark.md`.
  Monte Carlo scenarios: near-singular destinations (`--distances collinear1:K,collinear2:K,soft:K`), random binary64
  destinations transported from their nearest bank entry (`--bank`, `--bank-check`), and `evaluate_single_pass` on a bank
  (`--modes single-pass`); measurements on neighbouring old-grid records in
  `reports/performance/2026-11-28-gg-hg-kernel-monte-carlo` and, after the review fixes, in
  `reports/performance/2026-11-28-gg-hg-kernel-review`.
- Dispersive mode (`src/dispersive`, `examples/dispersive.rs`): values at fixed `D` from the discontinuity of one line's
  auxiliary-mass equation (exact e-block from a RustRed DE; mod-p structure and MPFR Frobenius families at zero and infinity; soft
  boundary from lower-loop samples with a full-rank and consistency gate; optional native four-loop prism-lane stage; matching at `S`
  and dispersion integral). Every stage checkpoints and resumes (any thread count; exit code 75 on SIGTERM); two-precision per-entry
  digits; per-stage cost records; `--progress` from the checkpoint files. See `docs/dispersive.md`.
- Fixed-precision patch kernel (`src/patch_kernel`, `examples/patch_transport.rs`): planned Taylor-patch transport of exact rational
  systems with exact shifts, bit-identical row-parallel recurrence, exact checkpoints with fingerprints, overwrite guard and lock,
  fail-fast on non-finite values or divergent patches; `TransportConfig::dispersive` and `::generic`; `RationalSystem` from entries,
  atoms, `DifferentialSystem` or `CompiledSystem::patch_kernel_system`.
- Validation at a five-loop vacuum node (class 16359, eps = 1/150000, 569 masters): 59.2-63.8 digits agreement with the reference
  tool's sample on the five target masters, 0.57x its CPU time; thread-count and kill/resume identity controls.

### Changed
- Dependencies: the manifest names branches instead of revisions: `main` of GammaLoop (HEPKit, Linnet, Spenso, Idenso) and of
  RustRed, and `community` of Symbolica (Symbolica, Numerica, Graphica). `Cargo.lock` holds the commits `8e703406`, `df9060ce`
  and `04c35556`. Symbolica made `Ring::nth` generic in `efde0861`; RustRed follows from `5d36be2f` on, and RustFlow with this
  lock (`fixed_series::FixedComplexRing`). RustFlow, RustRed and Symbolica must therefore move in one step, also in an
  embedding workspace. Such a workspace must declare GammaLoop and RustRed with the same branches: with a `rev`, even of the
  same commit, Cargo builds a second copy of those crates with incompatible types. For Symbolica the crates.io patch table of
  that workspace decides, and it may name the branch or a `rev`. See `docs/dependency-embedding.md`.
  - The Higgs-jet amplitude uses HEPKit's staged generation (`Process::amplitude`, `Request::build`,
    `BuiltDiagramSet::into_amplitude`), which replaced `GenerationOptions`. It still names its graphs `D<n>`, but HEPKit now
    numbers graphs in canonical order and computes `DiagramId` from the structure alone, so names and ids stored with
    earlier versions denote other graphs or none. HEPKit also computes model fingerprints differently and refuses serialized
    (annotated) DOT from earlier versions.
  - HEPKit corrected the vertices of two ghosts and a vector boson in its Standard Model (`UUV1`, QCD and electroweak): the
    momentum is now that of the other ghost. Graphs with ghost lines have other numerators than before.
  - HEPKit graph names are optional. `GraphIntegral` labels the families of a graph without a name by its `DiagramId`. A
    compact DOT graph whose file gives no name has the empty name, as before.
  - The new sources give persistent caches a new identity. Stored reductions, systems and samples are computed again. A boundary
    cache or a transport checkpoint of an earlier build is refused with an error and needs a new directory.
- The keys of stored reductions (`cache::CachedBackend`) and `IntegralFamily::integral_key` no longer depend on whether standard
  output is a terminal. They used Symbolica's `Display`, which writes colours and superscripts there, so a run in a terminal
  did not find the reductions that a batch job had stored, and stored them again. Values were not affected. The keys now use
  the canonical text, which also names the namespace of every symbol. For a family with symbols
  `integral_key` therefore returns another key than before, also without a terminal; keys that a program stored do not match.
- Parametric reduction rules (`parametric_rules`) are also refused at index values where a weight of their derivation has a
  pole, even if the rule itself is regular there (RustRed's `hidden_poles`). Such targets go to another
  rule or to the concrete solver.
- Dependencies, earlier in this cycle: the HEPKit, Linnet, Spenso and Idenso crates moved to GammaLoop `main` commit
  `cd79757a`; the deleted `feynkit` branch was merged into `main`; Spenso's `shadowing` feature is now `symbolica`, Linnet no
  longer has `nodestore-vec`, and `python_stubgen` enables `feynkit-py/python-stubs`.
- Higgs-jet amplitude (`gg_hg::amplitude::HiggsJetAmplitude::new`): HEPKit on `main` refuses covariant polarization sums on more
  than one colored massless vector leg. The two incoming gluons now use each other's momentum as axial reference and the
  outgoing gluon keeps the covariant sum, and the massless gluon momenta are squared to zero before contraction. The
  canonical kernel expressions are byte-identical to those built with the old HEPKit; building them takes longer.
- Native graphs: GammaLoop `main` admits selection-only cross-section diagrams (spectator cuts, no physical cut).
  `GraphIntegral::new`, and with it `from_dot` and the Python evaluators, refuses them with `Error::Unsupported` instead of
  converting their cut lines as ordinary propagators.
