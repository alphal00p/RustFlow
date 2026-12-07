# Changelog

## Unreleased

### Changed
- Native reductions release the sector solvers and parametric banks of every line-count level above the one each round
  searches; rules only reach the searched level and lower ones, so completed levels are dead weight. The symmetry bank,
  bubble patterns, zero census and session tables stay, and checkpoints never stored this state; a round that re-enters
  a released level rebuilds both deterministically with identical rules. D186's 70-master root reduction at
  eps = 1/160000: VmHWM 1.18 GB -> 0.81 GB, RSS after the reduction 1.16 GB -> 0.79 GB, wall time unchanged within host
  noise (four paired runs, -1% to +5%); eight concurrent D186 roots: cgroup peak 9.29 GB -> 6.33 GB, wall 478 s -> 409 s
  at equal CPU time. Basis, guards, differential matrix and targets are bit-identical. The session memo's 256 MiB budget
  is conservative (it charges the shared polynomial context per polynomial; 268 MB charged, 126 MB held) and stays as is.
- Recursive AMF boundaries share their exact region algebra across epsilon coordinates, refinement attempts, recovery
  providers and recursive children: region inventories with their transformed families, leading eta powers and series
  exponents, factored region expansions (Jacobian determinant, boundary products with scaleless products removed, and
  the recursive requests they imply) and scaleless decisions. Entries are keyed by every family field, the deformation
  mask, the master, the region and the half order, held in one 64 MiB least-recently-used cache per provider, computed
  outside its lock and published under a brief one (no worker waits for another's computation). Region orders, numerical
  Jacobians and coefficients, recursive values and the match itself are still evaluated per sample and precision. Leading
  powers no longer run a series expansion. Values are bit-identical; D186 at eps = 1/160000 (guard 0): boundary/region
  time 74 s -> 37 s and D187 71 s -> 36 s on a cold cache in the same host state. A second coordinate (eps = 1/900000)
  reuses the cache: boundary/region 76 s -> 29 s (D186) and 76 s -> 31 s (D187), evaluation 285 s -> 250 s and
  490 s -> 446 s. The complete cache holds 22 MB (D186) and 14 MB (D187); whole-run peak RSS 243 MB -> 286 MB and
  301 MB -> 337 MB.
- Automatic Laurent fits of at most 40 digits and 12 powers use compact, pairwise disjoint grids: `max(2w - 2, 16)` nodes
  on the first two attempts (radius 1/20000, then 1/112500, for 20 digits and nine powers), four more nodes and a tenfold
  smaller radius afterwards, with the working precision derived from `ceil(log10(1/r))`. Every refinement is checked
  against all earlier nodes and contracted when one would repeat. Larger requests keep the 32/36-node profile. D21 and
  D216 cold fits verify 20 digits with 16+16 samples (37 and 34 digits against the archived 36+32-sample fits) in 55 s
  (67 s with automatic transport precision) and 4.2 s instead of 113 s and 7.9 s.
- Ordinary AMF solves without an explicit `arithmetic_guard_digits` transport with automatic scratch precision (transport
  check digits + 60) and Taylor order `max(series_order, min(2 * check digits, 240))`, and repeat an evaluation that reports
  insufficient precision at most twice with more arithmetic digits; an endpoint divergence that cancelled through at least
  20 digits but misses its tolerance now reports insufficient precision instead of a numerical failure. No tolerance
  changes. D186/D187 at eps = 1/160000 with guard 0 (where 1060b28c needs guard 160): archive values exact, transport
  110 s and 234 s (1060b28c at guard 160: 353 s and 729 s), peak RSS 231 MB and 291 MB.
- Ordinary AMF solutions end the contour at the nearest nonzero pole of the auxiliary-mass matrix (capped at one) divided
  by the Taylor-truncation ratio, instead of one eighth of the nearest root of any declared nonzero domain. Guard roots
  still shape the path and push the endpoint away when they come within a quarter radius. The endpoint Frobenius match
  is checked in place: the row residual of the constant solve, and the projected physical limit with and without the
  series tail, must agree to the transport check digits; otherwise the solution continues inward (at most four times)
  and never accepts a truncated match. Spectral arms and supplied connections keep the guarded rule. D186/D187 at
  eps = 1/160000 (guard 160, order 80): identical values to 57/66 digits, transport 353 s -> 225 s and 729 s -> 436 s.

### Added
- In-session native reduction reuse: one `ReductionSession` shares exact `solve_numeric_cases` outcomes (identical batches and
  proved rule-free subsets), four-line generic domains and fixed rays in RustRed coordinates under one per-session byte budget
  (256 MiB, 8 MiB per artifact), converted per hit with the caller's typed parameter map. Outputs are unchanged; replayed batches
  report `SectorReduced` with zero seeds and rows. `ReductionSession::reduce` now keys flattened rules by typed family equality.
  See `docs/native-reduction-graphs.md`.
- Dispersive mode (`src/dispersive`, `examples/dispersive.rs`): values at fixed `D` from the discontinuity of one line's
  auxiliary-mass equation (exact e-block from a RustRed DE; mod-p structure and MPFR Frobenius families at zero and infinity; soft
  boundary from lower-loop samples with a full-rank and consistency gate; optional native four-loop prism-lane stage; matching at `S`
  and dispersion integral). Every stage checkpoints and resumes (any thread count; exit code 75 on SIGTERM); two-precision per-entry
  digits; per-stage cost records; `--progress` from the checkpoint files. See `docs/dispersive.md`.
- Fixed-precision patch kernel (`src/patch_kernel`, `examples/patch_transport.rs`): planned Taylor-patch transport of exact rational
  systems with exact shifts, bit-identical row-parallel recurrence, exact checkpoints with fingerprints, overwrite guard and lock,
  fail-fast on non-finite values or divergent patches; `TransportConfig::dispersive` and `::generic`; `RationalSystem` from entries,
  atoms, `DifferentialSystem` or `CompiledSystem::patch_kernel_system`.
- Native coefficient sums reject impossible exact base cancellations with a word-sized remainder modulo 2^64 before
  dividing (odd-leading univariate bases; every other case uses the exact division). Outputs are unchanged.
- Native coefficient sums on the certified prime-base path take the common scalar from the unlifted numerators and reduce
  the final scalar by `gcd(content, gcd(denominators))`, skipping it for unit content; representations are bit-identical.
- Adaptive exact substitution prices forward edge visits that carry a non-constant start weight as six products in the
  reach refinement, returning the measured D186/D187 weighted plans to backward while unweighted plans and the weighted
  D187 20-root witnesses keep their choice. The refinement now runs on retained nodes only, after the row bitsets are
  released, and charges every word operation (including pricing and weight classification) to the planner's budget, keeping
  the unpriced decision when pricing does not fit; the adaptive complete-cache identity is now `backward-live-v3`.
- Validation at a five-loop vacuum node (class 16359, eps = 1/150000, 569 masters): 59.2-63.8 digits agreement with the reference
  tool's sample on the five target masters, 0.57x its CPU time; thread-count and kill/resume identity controls.
