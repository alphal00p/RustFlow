# Changelog

## Unreleased

### Added
- Canonical kernel (`algebraic::CanonicalKernel`, `RustFlow::transport_from`, `RustFlow::evaluate_single_pass`): single-pass
  transport of canonical d-log systems along real segments without exact path algebra, in Symbolica's `DoubleFloat` or MPFR;
  exact chart centers and exact decisions whether a singular polynomial vanishes on the segment (closed forms up to degree two,
  Descartes' rule and Sturm's theorem beyond); error estimate from the differential defect, the Taylor tail and rounding, with
  a weighted Dyson bound (from suprema of the connection on quarters of every chart) and a componentwise propagation of local
  and inherited errors; shared-reference calls for concurrent use. The checked `evaluate_to` is unchanged. See
  `docs/canonical-kernel.md`.
- Canonical kernel robustness: root-free radicands and letter parts are restricted exactly to the segment and Taylor-shifted
  exactly to each chart center before rounding (no cancellation of `b - s - t` near collinear or soft points); letter parts
  `P + Q m` whose terms cancel are evaluated from exact restrictions of `P`, `Q` and the norm `P^2 - Q^2 m^2`; each chart is
  expanded in its own step, so no error account overflows near a singular surface, and non-finite accounts are `Error::Numerical`;
  a double-double run whose rounding exceeds the local budget is repeated with a relaxed budget while the requested digits stay
  reachable, before MPFR, and a relaxed run that misses them is not escalated when the inherited boundary error alone already
  misses them; `KernelDiagnostics::{budget_digits, budget_relaxations}`; `KernelDiagnostics`, `KernelSolution`,
  `KernelTransport` and `KernelRequest` are `#[non_exhaustive]` (`KernelRequest::new`, `with_complete_errors`); a root germ that
  does not name exactly the registered roots is reported as such.
- Canonical kernel fixes of the second review follow-up: a radicand keeps its constant content. A denominator constant in the
  variables used to be dropped, so `r^2 = x + 1/4` was continued as `sqrt(4x + 1)` and `transport_from` and
  `evaluate_single_pass` returned wrong values with small error estimates for radicands with a non-integer constant
  denominator (rational, negative or Gaussian); it now divides the numerator's coefficients exactly. Radicands with integer
  coefficients, among them every Higgs+jet radicand, were not affected. Regression tests against `evaluate_to` and exact
  logarithms, and a randomized test over rational and Gaussian rational radicands. An exact-coordinate hit of `transport_from`,
  which runs no kernel, validates the returned boundary's stored precision and claimed accuracy per coefficient: a NaN
  coefficient, errors beyond the claimed digits or coefficients below the declared precision are rejected there too. It also
  runs the exact domain test of the point (`BoundaryIdentity::validate_point`) unconditionally, so a source on a letter zero,
  on a zero of a root letter's norm or on a branch point is refused, as on the kernel path.
- Canonical kernel fixes of the third review follow-up: the kernel path of `transport_from` validates the stored precision and
  claimed accuracy of every coefficient it reads, as the exact-coordinate hit does (a coefficient below the declared precision
  or errors beyond the claimed digits used to be transported and exported with the source's digits); the accuracy comparison
  is decided in binary64 away from its threshold and in multiprecision near it, with the same decisions as before. A step or a
  distance to the nearest singular point below the binary64 normal range is `Error::Numerical` (a first step that rounded to
  zero used to panic), and steps between that range and `2^-1000` are rounded exactly (they used to become NaN). The zeros of
  a real quadratic singular polynomial come from its exact discriminant (complex zeros within about `1e-39` of the segment
  used to cancel to a double real zero on it). The documentation of `KernelTransport::transport_errors` states how they differ
  from the complete errors. Tests for radicands with polynomial denominators and for a complex radicand whose root changes
  sheet along the segment.
- Canonical kernel fixes of the fourth review follow-up: no error account vanishes below the binary64 range. The rounding unit
  `2^(1 - bits)` was zero from 1024 bits on (`powi`) and is below binary64 above 1075 bits, so every rounding estimate was zero
  there and the exact norm of a root letter was never used; rounding estimates are now formed by exponent arithmetic, and the
  letter estimates keep a wide exponent through the constants and coefficients that multiply them. The floor
  `10^-verified_digits` of supplied evidence was zero from 309 digits on (and the negation of the digits overflowed beyond
  `i32::MAX`), positive errors below binary64 converted to zero, and quotients by large weights underflowed, so the weighted
  bound won the minimum with an erased error: these accounts are now raised to `f64::MIN_POSITIVE` (absolute floors from the
  weight by decimal steps), and a weighted bound that overflows loses the minimum to the componentwise bound instead of failing.
  All of these returned `Ok` with reported errors of zero. Inside the binary64 normal range the accounts are computed as before
  (Higgs+jet records identical bit for bit); advertised digits of a coefficient of modulus at most one with a nonzero error are
  at most about 305. A letter value below `2^-969` restarts a double-double call in MPFR. Regression tests for the review's
  reproducers and a tabulated test from double-double to 2,300 bits and coefficients from `10^-300` to `10^300`.
- Canonical kernel fixes of the fifth review follow-up: double-double arithmetic is used only for numbers it holds with their
  106 bits (moduli above `2^-969`). A constant below that range was held with a subnormal low part, or as zero below `2^-1075`,
  unseen by the error estimate and by the defect check, and a large boundary coefficient turned it into an `Ok` with errors far
  below the true ones (`10^-324 dlog(x + 1/1000)` with `Y_0 = 10^308` at 16 + 4 digits: reported `5.4e-29`, true `6.9e-16`):
  kernels with a constant outside `[2^-969, f64::MAX]` now start in MPFR. The audit of the other values found the same loss in
  imported letter and radicand restrictions (a segment of length `10^-300`), in coordinates of letters with roots, in a letter's
  logarithmic derivative (`x + 10^299`) and in a constant times it (`10^-200 dlog(x + 10^100)`): a double-double run that meets
  one is repeated in MPFR. A letter value that cancels to exactly zero is resolved with more precision instead of being refused
  as a singular point. Beyond 307 digits the absolute floor of supplied evidence is rounded upward (it fell up to `6.5e-16`
  relative below the exact floor), and up to 307 digits the relative floor is within one unit of `10^-digits` (unchanged up
  to 64 digits). Higgs+jet records are identical bit for bit. Regression tests for every case, and the tabulated test
  extended to constants from `10^-330` to `10^300`.
- Canonical kernel fixes of the sixth review follow-up: one conservative double-double domain instead of tests of single kinds
  of numbers against `2^-969`. Every number a double-double run imports, or forms where the estimates rely on it, is zero or
  has a modulus in `[2^-400, 2^400]`, or the call runs in MPFR (from the start for the numbers of the system and the request,
  after the double-double run for those formed at a chart). Before, powers of a coordinate below `2^-969` times a large letter
  coefficient (`10^290 x^2 + r`), divisions by a letter value above `2^969` and a boundary coefficient imported as zero
  returned `Ok` with errors far below the true ones. A coefficient of the solution below the domain stays in double-double
  arithmetic when its own error bound lies in it, so the numerical zeros of stored boundaries cost nothing. The
  propagated bounds now include the rounding of the connection's entries: entries that cancel to zero in the working
  arithmetic returned `Ok` with reported errors of zero. Higgs+jet records are identical bit for bit. Regression tests for
  every case, a test of the domain's edges in every kind of number, and the tabulated test extended to both edges.
- The letter rounding estimate of the canonical kernel includes the rounding of derivative terms that cancel where those of the
  value do not: a root letter whose derivative is noise or zero in the working arithmetic, in double-double or MPFR arithmetic
  and independent of the range of the numbers, returned `Ok` with reported errors far below the true ones. A few nonplanar
  Higgs+jet letters had their rounding understated this way: 243 of 2,472 grid records and 6 of 800 bank records, all
  nonplanar, change their reported rounding, by at most `1.7e-4` of the largest reported error of a transport.
- Typed boundary evidence: `transport_cache::EvidenceKind` (`Recomputed`, `Supplied`, `KernelEstimate`) with
  `BoundaryAccuracy::{evidence, is_kernel_estimate, kernel_hops}`. Kernel estimates are complete per coefficient and are
  inherited by the next kernel transport without the uniform `10^-verified_digits` floor, so chains of kernel transports do not
  fail on it; their advertised digits still fall by up to two per hop down to the requested digits. The kind is kept by
  exact-coordinate hits and reindexing, never read from the provenance, and defaults to `Supplied` when deserialized without
  it. A kernel boundary's provenance records its hop count and its origin instead of nesting every hop. The binary boundary
  cache format is version 9.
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
