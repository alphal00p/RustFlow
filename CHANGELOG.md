# Changelog

## Unreleased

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
- Validation at a five-loop vacuum node (class 16359, eps = 1/150000, 569 masters): 59.2-63.8 digits agreement with the reference
  tool's sample on the five target masters, 0.57x its CPU time; thread-count and kill/resume identity controls.
