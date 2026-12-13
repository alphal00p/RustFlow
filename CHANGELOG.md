# Changelog

## Unreleased

### Added
- Opt-in bounded global seed-envelope closure (`RustRedBackend::envelope`, `EnvelopeOptions`, off by default) for uncut native reductions without supplied seeds or providers (`src/native/envelope.rs`, `docs/higher-loop-reduction.md`). Before the level loop, it eliminates RustRed's IBP rows over one seed box modulo `2^61 - 1` (using deterministic parallel windows of 8,192 rows for boxes of 50,000+ rows, matching sequential pivots, pivot rows and formation identically), replays structurally reached pivots exactly over rational functions, and hands surviving leaves to the level loop. Supports bounded widening (`widenings`), an optional one-dot `masters` check, and automatic decline back to the ordinary closure on any modular mismatch or equation bound (`max_equations`, default 8,000,000). The full envelope configuration (including `max_equations`) enters both `RustRedBackend::identity()` and native checkpoint stage keys; with `envelope: None` (default), identities, checkpoints, rules and four-loop results are unchanged. Measured: D2302 main graph 101,291 -> 5,497 rules (10.9 s), derivative extension +1,524 rules (22.5 s); D2021 main graph 8,775 -> 1,901 rules; D1992 main graph 246,328 -> 18,130 rules; D2947 with `masters` 49 s -> 3.8 s (96.6–100 digits vs pin). Tests: `tests/native_envelope.rs`, `native::envelope::tests`, and `reduction::symbolic_dag::tests::a_bounded_closure_builds_a_raw_graph_with_the_closures_prepared_system`.

### Fixed
- Resonant orders of the numerical Frobenius recurrence (`frobenius::resonant`) no longer divide by rounding residues (Review X blocker B1). At a resonant order `k` the recurrence solves `S(M, count) x = b` with `M = (lambda + k) I - R` singular. The former solver (`solve_any`) took a pivot or an inconsistency for nonzero above the fixed, unscaled tolerance `10^-(bits/4)`, and a strict (endpoint) evaluation above exactly zero. On the zero end of D2302's 62-master system (`e0b892c371bd`, `|M|` near `10^14`) an analytic zero pivot came out at `10^-77.1` at 90 digits, above the tolerance `10^-78`, while true pivots of the same matrix are as small as `10^-15.3`. The solver divided by it and returned a basis with 19 correct digits and no error. At 100 digits the residues stayed below the tolerance by 0.7 digits, and a strict evaluation accepted every residue.
  - When the residue and the exponent are rational (every sampled reduction system), the pivot columns, a pivot row for each and a basis of the left null space of `S` are computed exactly over `Q` (`ResonantStructure`, cached per preparation, shift and `count`). The numerical solve takes the exactly nonsingular square system of those rows and columns, and `b` is consistent when every left null vector `w` gives `|w b|` zero against `sum_j |w_j b_j|`.
  - Other systems (parameters, irrational exponents) and the fixed-width real recurrence (`real_recurrence::eliminate`) carry a majorant for every entry, the sum of the magnitudes it was formed from (with `|lambda + k|` on the diagonal), and compare each pivot and remainder with its own majorant. The fixed-width recurrence takes the MPFR solve whenever an exact structure exists.
  - A magnitude is zero at most `2^(-bits/2)` times its scale, nonzero above `2^(-bits/4)` times it, and undecided in between: an undecided test is `Error::InsufficientPrecision` (asking for `bits + max(bits/2, 64)`), never a basis. Strict and ordinary evaluations take the same tests.
  - D2302 (`frobenius::block_preparation_tests`, order 60, at `1/10^4` and `1/10^6`, residual digits of the prepared bases in the source system): with shear normal forms at zero, 60, 65, 70, 80, 90, 95 and 100 working digits now give 55.2, 60.7, 65.5, 75.2, 85.7, 90.5 and 95.7 digits at the first point (before 33.1, 19.9, 19.4, 18.6, 18.8, 92.1 and 97.4), strict and ordinary alike (strict before: 15.8 to 17.9 at every precision from 65 to 200, with rank gaps of exactly 0 at 65 and 95, and no result within 34 minutes at 60). Strict evaluations at infinity hold 54.9 to 194.7 digits (before 3.0 to 5.4). Sylvester normal forms at zero give 58.3 and 62.6 at 60 and 65 (before 17.2); in strict mode 58.3 to 161.7 (before 14.5 to 17.0, with runs of 199 s, 1,080 s and over 32 minutes); at infinity, 0.4 to 2.4 digits fewer than before in ordinary evaluations (46.7 to 186.9) and 46.7 to 186.9 in strict ones (before -0.4 to 11.2). Rank gaps are those of the ordinary evaluation at every precision (1.6e-35 and 1.6e-45 at zero). Evaluations take 11 to 22 s at zero and 7 to 15 s at infinity, as before, at a machine load of 250 to 310.
  - Tests: `frobenius::resonant_tests` (exact structures against the reduced row echelon form; singular resonant systems conjugated by shears `I + 10^6 E` and `I + 10^9 E`, at 40 to 95 digits, solved to the precision or declined with `InsufficientPrecision`, never wrong, where the former solver returned wrong solutions without an error; undecided tests that ask for more precision, which then decides them; a multi-logarithm resonant recurrence at 60 to 200 digits, ordinary and strict, against its residual), and `solve_any_tests`, `solve_any_adversarial_tests`, `real_recurrence_tests` and `stepped_tests` on the new tests.
- Review X follow-ups to the block-triangular Fuchsian normalization (`c0d048e2`).
  - `max_balances` of `fuchsian_form` and `fuchsian_form_with_context` is documented as a budget per normalized system, not a total: the block path gives each irregular diagonal block its own `max_balances` (or its own Moser bound when `None`), so `K` blocks may take up to `K * max_balances` balances. The documentation of `fuchsian_on_fractions` no longer calls a one-component normalization unchanged: it takes kernel balances first and may differ from the original whole-matrix balances, as another Fuchsian form of the same system.
  - `normalize::fraction_tests` requires the block normalization to succeed wherever the original one succeeds (it skipped a failed block normalization), and `block_tests::one_component_takes_the_whole_matrix_balances` states what it compares (the production one-component path against `moser_on_fractions` with kernel balances) and checks the change of basis.
  - Review X's adversarial tests: `normalize::review_x_tests` (every screened kernel candidate an exact projector with an exact screen, deep chains of high-order off-diagonal poles in every layout, uneven off-diagonal shears, symbolic and irreducibly irregular block systems, cancellation from another thread during `fuchsian_form_with_context`, single-component production normalizations with kernel balances as exact changes of basis; ignored: the shear analysis of a cached system) and `native::modular_replay::proof::review_x_batch_tests` (a slow earlier error after a later decline still decides; randomized batches keep the serial prefix).
- Review V follow-ups to the Frobenius preparation and graph replay work (`46167d80`).
  - `PreparedFrobenius::evaluate` (and its endpoint and fixed-sum forms) reports `evaluated the prepared Frobenius recurrence (N masters, order K, elapsed_ms: T)` only for systems of at least 16 masters or evaluations of at least 50 ms (`frobenius::reports_evaluation`): a fit evaluates small systems thousands of times and each wrote a line to `solver.log`. The line is emitted after the basis is finished and a cancellation requested at that point no longer discards the basis; the caller sees it at its next step. Tests: `frobenius::report_tests`.
  - `prepare_frobenius` normalizes through `DifferentialSystem::fuchsian_form_with_context` (the public `fuchsian_form(max_balances)` is unchanged and calls it), which checks the context's cancellation before every balance and Jordan-chain subset, and reads the entries as fractions once for both the balance budget (`normalize::balance_budget`, now of those fractions) and the normalization, instead of converting the whole matrix twice. Test: `frobenius::report_tests::a_cancelled_normalization_returns_cancelled`.
  - Proof primes checked at once on idle helpers (`modular_replay::proof::check_batch`) stop early once a prime of the batch declines or fails: the checks of later primes see a shared stop flag (the least deciding prime index) and return before their next pass, while earlier primes run to their end, so the outcome read in prime order is the serial loop's. Tests: `native::modular_replay::proof::batch_tests`, and the serial-against-helpers proofs of `modular_replay::tests` unchanged.
- Native rule conversion (`native::convert_raw`, plus `bubble_subloops`) now omits RHS terms whose sectors are already certified zero in the solve's `zero` set, after recording any nonconstant denominator in `nonzero_conditions`. Before, sector-census routes, parametric rules and sector reductions kept zero-subsector terms on the RHS, and `prune_zero_leaves` then materialized an empty `Z -> {}` stub rule in `result.rules` and `visited` for every such term. On four-loop D144 with sector-census routes enabled, 34,751 zero-sector stub rules inflated `visited + pending` past `max_targets = 65536` even though only ~29,700 real integrals were searched; with zero-sector RHS terms omitted on conversion, D144 completes in 28.9 s / 232 CPU-s at 32,205 rules (33 % fewer than pinned `3d39b446`'s 47,733), matching sealed coefficients to 32 digits. `prune_zero_leaves` remains for supplied seeds, providers and checkpoints. Test: `native::tests::convert_raw_omits_certified_zero_terms_and_keeps_their_guards`.
- A request waiting for a Feynman-parameter system that another worker is reducing runs the leaf searches offered on the fit's board meanwhile (`native::parallel::Board::wait_helping`), as a worker waiting for a shared graph search does, instead of sleeping until the system is stored; a repeated reduction used to help the same way. Outside a fit it waits as before. Alternating 16-worker fits: D140 27.4 to 29.7 s against 26.9 to 29.3 s for the pin's binary and 27.8 to 32.1 s without claims; D186 and D187 within the pin's runs; coefficients unchanged. D2877 at 262,144 targets: 788.5 s, 2,435 CPU-s, peak 0.98 GB, identical output. Test: `ft::tests::a_request_waiting_for_a_system_helps_with_offered_leaf_searches`.
- A fit's concurrent samples reduce each Feynman-parameter system once (`ft::FtEvaluator::claim_system`). They share one evaluator and reach the same systems at about the same time, but each looked in the memo and, finding nothing, reduced the system itself: during D2877's sampling (L5_g8_lambda0) up to 16 identical parametric searches and sector reductions ran side by side, and the resident set rose from 0.5 GB to 6.1 GB, unseen by the memory governor (at most 430 MiB reserved). A request for a system that another worker is reducing now waits for it, checking for cancellation; a claim dropped by an error or an unwind wakes the waiters, and one of them reduces the system. A thread that already holds a claim never waits and reduces next to the claimant as before: a Rayon worker blocked in a nested pool during a reduction may run a queued sample on the same stack, which would otherwise wait for its own claim. D2877 at 262,144 reduction targets: peak 6.05 to 0.81 GB, 7,291 to 2,541 CPU-s, wall 972 and 971 s, identical output; 81 systems reduced and 460 waits. Four-loop coefficients are unchanged (D186: 100 systems reduced, 20 waits; D187: 86 and 4; D140: 32 and 51). The numerical-paths line counts systems reduced and waits. Tests: `tests/ft.rs` `concurrent_requests_reduce_a_feynman_parameter_system_once` (eight threads: 16 reductions instead of 2 without the claim) and `ft::tests::a_thread_holding_a_claim_never_waits_for_a_system`.
- A native coefficient product or sum puts both operands on one variable map before Symbolica sees them (`native::coefficient::on_one_map`). Symbolica unifies operands with differing maps only in their numerators and the left operand's denominator bases; the right operand's bases kept their old map, and a later operation whose left bases disagreed with the right numerator recursed until the stack overflowed. D1992 of L5_g8_lambda0 (reduction targets raised to 2^20) aborted this way after 5,390 s, in the native reduction of a Feynman-parameter system of its recursive boundary. Values are unchanged: the rewrite only renames variables, and results whose operands differed keep `reduced_prime_bases` false as before. Test: `native::coefficient::tests::operands_in_differing_variable_maps_give_results_in_one_map`.
- A Feynman-parameter integral whose endpoint bucket is ambiguous is repeated with more guard digits (at most `LOCAL_PRECISION_RETRIES` = 2 times) and passes only if the bucket shrinks with them, as an ordinary flow's buckets do (`ft::FtEvaluator::evaluate`, `engine::resolve_projected_limits`). It used the sealed `engine::project_limit`, which has no retry: D2877 of L5_g8_lambda0 failed every sample on an analytically zero x^0 log x constant 0.6 to 1.6 digits above its constants' own uncertainty. D2877 now verifies 20 digits (116 of 1,730 integrals repeated, every repeated bucket a numerical zero); four-loop fits repeat nothing. Test: `tests/ft.rs`, D2877's four-loop family at 30 guard digits.
- A Feynman-parameter endpoint series is matched where its omitted orders reach the working precision (`ft::match_radius`): at the fraction 10^(-(digits + guard + 8) / order) of its radius (clamped below at 1e-4) when an eighth does not reach it. At an eighth, a value held about 0.9·order digits whatever the working precision (a two-loop sunset at 40 digits and order 40 came out with 36). The nonzero coefficients of D187 and D140 change at relative 3.3e-57 (real parts 3.8e-58) and 6e-79 or less, and D187's numerically zero eps^-2 coefficient (2e-44, against a comparison error of 2e-38) by 5e-70, all far below their verified digits; D186, D216, D21, D061 and D124 are unchanged. Test: `tests/ft.rs`, the sunset at order 40 to 40 digits.
- Rank decisions of the boundary plan and the boundary constraint solve hold a pivot above the rounding its row's elimination can leave (`numeric::above_rounding`: 2^(16 - bits) times the largest combined term times the number of combinations), not only above the absolute tolerance 10^-check. With entries above about 2^(bits - 16)·10^-check, rounding could pass the absolute test, fix a constant from noise and escape the residual check of the square system. The fallback pivot and the event ("pivots at rounding noise") are counted. No decision changed on the five-loop graphs measured. Tests: `numeric::constraint_tests` at rows of size 1e50.
- Loop regions are enumerated from the exact count of routings, C(b, L), times the 2^L hard/soft assignments, within `regions::MAX_REGION_CANDIDATES` = 2^22, instead of a budget of 10,000 split as 10,000 / 2^L routings (312 at five loops, while twelve distinct lines give 792). A family above the limit fails before any work with an `Error::Limit` naming both counts and the constant. Families the old budget admitted enumerate the same regions in the same order. Tests: `tests/regions.rs`, the five-loop cube (12 lines, 163 regions) and the contracted cube (11 lines, 142 regions).
- Review fixes of the allocator trimmer and the fixed mmap threshold (`allocator`). Values never depend on either: a trim returns only pages no allocation uses, and the threshold only decides where an allocation lives.
  - The fixed 256 KiB threshold is not set when the environment sets one (`MALLOC_MMAP_THRESHOLD_`, or `glibc.malloc.mmap_threshold` in `GLIBC_TUNABLES`): a user's setting is no longer overridden. `docs/usage.md` documents the setting, that it is process-wide and stays set (a Python host keeps it), and that with Symbolica's `faster_alloc` feature (mimalloc) the trimmer and threshold act only on allocations made through glibc's `malloc`. The module notes now say what glibc does: a request of at least the threshold is mapped on its own unless a free chunk of its arena holds it. The `mallopt` safety note states that glibc documents the call as MT-Unsafe and what a race changes (where memory lives, never values).
  - One trimmer thread serves the whole process (`allocator::Trimmer` is a handle to it; the first handle starts it, the last one stops it) instead of one per sample pool, so concurrent fits no longer trim in parallel.
  - The per-fit progress line counts the trims made while the fit ran (`allocator::TrimLedger`; every fit running during a trim is credited with it) and its longest trim among them, instead of process-wide counters and a process-wide maximum. It is emitted only for a finished fit, and a cancellation that arrives after the fit finished no longer discards the fit. The line keeps its prefix: `returned freed allocator pages N times in S s (longest L s) while the fit ran`.
  - `mod allocator` is compiled only with the `automatic` feature, which every user of it needs (no dead-code warnings without it).
  - Tests the review found missing for the replay admission gate: `admits_replay_now` answers as `admit_replay` decides, and a whole gated replay parks its layout, waits behind a replay that holds the budget, lays the layout out again and replays the same rows as an unhindered replay.
  - Tests: each trimmer counts its own trims and the tests assert on those (the old ones read process-wide counters, which a trim anywhere satisfied); the threshold, an environment threshold and a trim's release of resident memory are observed through `mallinfo2().hblks` and the resident set in a fresh child process of the test binary, where no concurrent test disturbs them.
- Review fixes in the vendored RustRed's target-block lift (`hot-ym/builds` `98e50f49`, `b23beedb`, `3e44a6bd`, on top of `40dec81b`). Rules and replays are unchanged.
  - `98e50f49`: no row after a complete run's last wanted pivot is critical. `decide` ends a complete run before it counts the last row as decided, so a lane could take the next row as critical, a row Symbolica's reducer never reads (possibly with a zero leading entry); the native panic sent the lift back to the reducer with the same answer, but whether the lanes answered depended on timing. `critical()` now also requires the run not to have finished. Regression test from the review: `elimination::tests::no_row_after_the_last_wanted_pivot_is_critical` (40,000 rounds of 302 rows on 4 threads, 16 lanes).
  - `b23beedb`: the large-lift thresholds (`ELIMINATION_ROWS`, `SHARED_FINISH_ROWS`, 192) are the same in tests as in production; tests set them per thread (`target_only::with_thresholds`). `random_systems` and `random_backends` run every lift large (0), every lift small (above every test size) and at the row-count boundary, so the lazy row import of lifts under 192 rows, which serves most production lifts, is now tested.
  - `3e44a6bd`: a large lift imports every row before its lanes start; the comment records why no unused row is imported (a numerical trace ends at a modular hit). Measured with a temporary trace in 16-worker fits: D186's 654 and D187's 317 large lifts decided every imported row (184,980 and 90,224 rows), imports took 3.3 and 1.6 s in all, at most 2.6 MB per lift.
- The symbolic graph table's eviction (`SymbolicDags::evict`) subtracts an entry's bytes from its running totals with `saturating_sub` (from a review). An entry's memo can grow between the pass that sums the totals and the pass that sheds it, so a plain subtraction could underflow (a panic in debug builds, a wrapped total that sheds everything in release builds).
- A level whose wait for a generic domain search started ahead ends with a cancellation no longer searches that domain again (from a review). `prepare_level` re-checks the cancellation after `AheadGenerics::take` returns nothing, in its map over two or more sectors and after a level of one sector; before, the map ran `Bank::search_generic` on the spot and a one-sector level left the search to the sector's own preparation, a search that does not look at the cancellation (up to 24 s on D187). Test: `native::level_tests::a_cancelled_wait_for_a_search_started_ahead_searches_nothing_again` (levels of one and two sectors whose searches started ahead wait for the cancellation: the level reports `Cancelled` and no bank has a domain installed).
- First-attempt guard and infinity-match room: fixes from an independent review of both.
  - The first-attempt guard for divergent endpoint buckets is capped at the working digits (`digits + guard_digits`).
    The rule `ceil(log10(F_b / F_0) + e - w)` had no upper limit: a target weight `10^400 / eta + 3` on a constant
    sector asked for 383 more digits, and `10^2000000 / eta + 3` gave sized options that passed validation and then
    failed the evaluation with `precision overflow` before any of its own work, an error that is not retried. A first
    attempt now runs at no more than twice the working digits; a bucket that needs more fails its check as an unsized
    attempt does, and the precision retry decides. An estimate that fails, a rule that fails and sized options that do
    not validate all leave the first attempt unsized, so the estimate never decides how an evaluation fails. The guards
    chosen on D186 (0) and D187 (11 to 18 digits) are below the cap.
  - A moved infinity-match retreat is kept only when its matching point is nearer than the unmoved outer start by
    more than the room gain, a factor two (`infinity_match::gaining_candidates`). Moved candidates lie at one and
    four matching ratios, so for an unmoved start between two and four ratios the farther one (ratio 8, start at 24
    radii: candidate at 32) started at or beyond that start; had the nearer one been rejected and it accepted, the
    flow would have been transported from farther out than without the room. The sized match of a moved start is
    always kept, the retreat only beyond eight ratios.
  - A planning error on the moved path falls back to the unmoved candidates and path, as a start without room
    does; only cancellation is passed on.
  - Tests (`engine::first_attempt_review_tests`, adapted from the review): the cap for weights of `10^400` and
    `10^2000000` and the same end of the evaluation with and without the rule; every kept retreat is more than twice
    nearer than the unmoved start; a start with any candidate is never moved (28,000 start and ratio pairs); a retry after a sized attempt is
    never below the unsized retry (guards 0 to 400 on five profiles); an unsized flow is bit-identical whether the
    estimate ran before, after or never; a single large pole on a real flow is not sized.
  - Known limits from the review, unchanged. `Ambiguity::resolve` calls a smaller ambiguous bucket zero when it fell
    by half the added digits since the earlier attempt; beside a sized bucket the first attempt's noise is lower, so a
    persistent residue that the unsized retry resolved as zero (`10^-60` under `10^-40` of noise) can now be seen
    again and rejected with an accuracy error instead. The sized bucket itself is never ambiguous. The per-sample
    memo key carries the problem, epsilon and precision bits but not the options: a child reached by two sizing
    chains with the same total can get series orders differing by one, the first one computed is kept, and values
    then depend on sibling order at the rounding level, never within the requested digits. Retries already had this.
  - What the estimate costs, measured after the review asked (D186, 16 workers, `first_attempt` trace records, which
    now carry the seconds of each step): 2,953 estimates take 67 s in all (102 s in a run under heavier host load).
    Of these, 43.5 s are the exact Frobenius preparation of the endpoint system and a part of the 17.2 s of the
    order-one basis are its exact rows; the endpoint expansion needs both and finds them built, so they are work
    done earlier, not added. The estimate's own work is the order-one recurrence, the basis at a projection order
    above one (3.8 s) and the factor sums (1.7 s): at most 23 s over the 16 workers, under 1.5 s on a sample's
    path. Every guard on D186 is 0. No rule to skip estimates was added.
- Univariate exact replay and family cost policy: fixes from an independent review of both, which found no
  exactness defect in the kernel or the policy.
  - The factors of a denominator are ordered by degree and then coefficients before they enter the table of bases
    (`univariate::factor`). Symbolica lists the factors of one polynomial in an order that varies between calls, so
    the numbering of the bases varied from run to run. No value depends on the numbering, but the test
    `lazy_backward_rows_make_each_coefficient_once` compared values of two separately built tables and failed in 11
    of 24 runs.
  - A numerator or base of degree 65536 or more is refused with a limit error when a row is converted to an
    expression (`Converter::atom`); the exponent was cast to sixteen bits and would have wrapped. Not reachable at
    present sizes (degree bounds of 15 on D186).
  - The report of an exact replay names why its modular attempt was skipped (`ReplayReport::skip`): measured
    costlier, an attempt of its family declined, another replay of the family measuring it, or admitted as an exact
    replay. The last two cases and a family decline were all printed as "measured costlier".
  - The module documentation states what the uniqueness proof checks and what it takes from Symbolica: bases are
    checked to be primitive with a positive leading coefficient and positive degree and to multiply back to their
    denominator; that they are irreducible is Symbolica's factorization, as for the generic rows. The arithmetic
    does not use it, so values are exact either way; only the identity of the expression with the generic row
    rests on it.
  - Tests adopted from the review: 800 random sums of products with coefficients up to 2,000 bits, degree 30 and
    12 adversarial bases against cross-multiplication, independently checked invariants and Symbolica's factorized
    form (`univariate::differential`); graphs whose bases have equal images modulo the filter prime, a leading
    coefficient that vanishes there, or factor only on the fiber; coefficients that are each in one variable but
    not the same one; the word sentinel, regulator degrees beyond a byte and coefficients wider than a word of the
    parsed terms.
  - Known limits from the review, unchanged. The scan that rejects a non-scalar coefficient on an edge no row
    retains runs only for a modular attempt and the generic fallback, so a graph with one would give rows on the
    direct path and an error on the others; no graph of the reducer has one. The footprint of a snapshot does not
    count its parsed-coefficient cache. The claim and deferral of a family's single unmeasured attempt in
    `replay_admitted` have state-machine tests only: no test holds a probe while another replay of the family runs
    through the backend, or checks its release after a failed or cancelled holder.
- Fixed-width real Frobenius recurrence: corrections from an independent review, which found no code defect.
  - The stated bound of the quotient by a rounded reciprocal left out the truncation of its one-product sum. It is
    `(2 + u + (1 + u)^2 (L + 1) 2^-62) u |t / U_rr|`, at most `3u |t / U_rr|`, not `(2 + u) u |t / U_rr|` (module
    documentation and the entry below). No code reads the bound: the accuracy of a basis is accounted afterwards,
    by its defect check and check points.
  - The fused update `round(a - f b)` of the resonant elimination is more accurate than the MPFR kernel's `mul_sub`,
    which rounds the product and then the difference; the entry below said they were alike.
  - Tests adopted from the review (`frobenius::recurrence::real_recurrence::width_tests`): the fixed-width basis
    against the MPFR one and a reference 256 bits wider at 65, 128, 129, 192, 256, 259 (the production width), 320,
    448, 512, 640 and 1024 bits, with errors within `2^(13 + log2(k + 1))` units of the last place from 128 bits,
    the same logarithm counts and exact structural zeros; a digest that retains coefficients gives the full basis
    bit for bit and, after a forced restart at order 5, the MPFR stream's retained values.
  - Known gaps from the review, unchanged. No test places a pivot or a right-hand side within a few units of the
    `10^(-p/4)` tolerance of the resonant elimination, where the fixed-width and the MPFR decision may differ
    because the MPFR decision itself depends on its roundings there. The branches of
    `RecursiveBoundary::plan_retained` that fall back to the complete basis (a plan that is not a region plan, an
    error other than a retention miss) and a precision-refined match after a retained plan have no test. A complex
    sample or an unsupported width compiles the polynomial rows before it declines to the MPFR recurrence, which
    repeats that work; production samples are real.
- A generic domain search started ahead (`native::parallel::Ahead`) is waited for only until cancellation, and one
  that panicked without being used is reported. Both from a review of the board's background shares.
  - `Ahead::take` waited on its condition variable without a timeout for an item another thread was running, without
    looking at the cancellation token, and so did a helper whose item took a search started ahead. It now waits in
    20 ms steps and returns `None` once the token is cancelled, which leaves the search to the caller's own search,
    which reports the cancellation. The module note that a helper never waits is corrected: a helper waits only for
    work already running on another thread (the share's claim lock, the running helpers of a share its item offers,
    or a search started ahead that another thread runs), and every such wait ends on cancellation.
  - A search started ahead that panicked and was never taken (its level no longer needed it, or the build ended
    first) was dropped with its outcome. The last holder of its outcomes, possibly a helper finishing after the build,
    now reports it as a `Progress::Stage` event naming the sector and the panic message. A taken panic still resumes
    in the level that takes it.
  - Known and unchanged: a sample worker blocked on a graph's build lock that helps with a search started ahead keeps
    running it after the lock is released, and an `Ahead` dropped by its build lets the searches already started
    finish on their helpers; neither changes a rule.
  - Tests: `a_cancelled_owner_stops_waiting_for_an_item_a_helper_runs`,
    `a_panic_no_owner_took_is_reported_once_with_its_item`.
- Shed idle search memos before evicting graphs when the shared-graph table exceeds its budget
  (`reduction::symbolic_dag::SymbolicDags::evict`). Family memos count toward the table's budget (4 GiB), but the
  table evicted least recently used graphs first and shed the memos of families not being searched only above their
  own budget (512 MiB), so a table over budget dropped a graph, which costs a whole build, while idle memos, which cost
  only repeated searches, stayed. It now sheds idle memos, least recently searched first, while they exceed their
  budget or the table exceeds its budget, and only then evicts graphs. From a review of the memo budgets.
  `idle_memos_are_shed_before_graphs_are_evicted` gives a table room for both families' graphs and the searched
  family's memo: the idle memo goes and no graph is evicted (before, the older graph was).
- Keep the MPFR sums for Frobenius bases that an exact-zero test reads.
  - The fixed-width right-hand sides sum exact products and round once, so they do not reproduce the exact zeros that MPFR's rounded products leave: `-7 - 3 round(-7/3)` is zero in the registers, where the rounded product is `-7`, and a residual below the rounding in the fixed-width sum. The sealed endpoint projection (`project_limit_at_digits`: spectral and supplied-connection flows, `ft`, `linear`, the algebraic and sampled-recovery paths) skips a divergent bucket only when it is exactly empty. On such a basis it reported an uncancelled divergence where it used to pass, at 128, 250 and 400 bits on a 3x3 example from review: an accuracy error, never a wrong value, and not seen on D186, D187, D216, D21 or the sector graphs.
  - `PreparedFrobenius::evaluate` takes the MPFR sums again. `evaluate_with_fixed_sums` is the fixed-width form, used for the streamed bases and for the ordinary flow's infinity basis, its refinements and its full endpoint basis, whose readers judge coefficients against tolerances, the working precision or a refined basis. The ordinary flow computes what it did before.
  - The module note that every decision of a non-strict domain is a magnitude test is corrected, and the 3x3 example is a test.
  - Known from the same review and unchanged: the streamed defect check combines per-column sums, so within about a digit of its threshold it can decide differently from the materialized check, on the conservative side (the bit identity of the streamed and materialized fits is an observation on the tested graphs, not a guarantee); a refined retained basis rounds its start coordinate at the basis precision; a real point in a cut request is an error instead of a fallback to the full basis, which the engine cannot reach; and `RetainedBasis::nonzero_components` skips unkept components without recording a miss.
- Close the inputs on which the exact-fraction and block-solve paths could leave the paths they replace. None is reached by the engine's own callers; all were found by review.
  - `numeric::solve_sparse_constraints` takes the full elimination for operands that are not finite or not of the working precision. The full elimination rounds a wider right-hand side or entry when it first subtracts a zero from it, a block only when it is eliminated, so the block solve differed in the last bits on such systems (173 of 400 with 160-bit right-hand sides in a 64-bit solve).
  - `algebra::matmul` leaves shapes that do not multiply to the atom product, which rejects them. The fraction product returned a truncated matrix for a 2x3 times 2x2 product.
  - `DifferentialSystem::change_basis` reports an exactly singular basis as the inverse's error even when the zero pivot is hidden in how an entry is written (`1/(1-x) + 1/(x-1)`). The fractions decide singularity; the atom fallback could accept such a basis, as the atom path always could.
  - The numerical Frobenius domain no longer trusts a slice address alone: the grouped transformation terms are checked against the structure of the terms they are applied to, and the sparse recurrence rows serve only the slice they were read from, any other being read on its own.
  - New tests fuzz the constraint solve (interleaved blocks, cross-block rows, pivots at and below the tolerance, wider operands), the fraction products, basis changes, determinants and reductions on entries that are not normalized (sign-reversed, non-primitive and reducible denominators, hidden zeros), the exponent offsets on random expression trees, the register solves on rank-deficient systems, and the shared exact rows under a concurrent and a cancelled first use.
  - Known from the same review and unchanged: columns stepped together share the admission's logarithm width, so a run within that margin of its memory limit can be refused earlier than column by column (values never change); and the shared exact rows live as long as the preparation without being counted by any budget.
- Keep the records of the shared-graph request dump (`RUSTFLOW_DAG_DUMP`) whole lines when sample workers request the same family at once.
  - A record was formatted straight into the file, which issues many small writes; concurrent requests of one family interleaved them, and 25 of the 166 lines of D187's `amflow_boundary_single_mass_child_06ce0523bd1f` dump could not be parsed, so the offline build bench refused the file. Each record is now formatted first and appended in one write under a process-wide lock (`dump::append_line`). A unit test appends 320 records of 20–59 kB from 8 threads and parses every line back.
  - Diagnostic only: nothing in a run reads the dump.
- Judge an ordinary physical limit's divergent buckets by the working precision its endpoint constants were matched at, not by the arithmetic precision.
  - `PreparedFlow::evaluate_once` projects through `frobenius::project_limit_terms_at_accuracy` with the evaluation's working precision (`digits + guard_digits`, which already sets the endpoint check digits). Each constant's own uncertainty is at least `2^(16 - working bits) max|c|` (`10^-working max|c|`) instead of the rounding of the arithmetic precision, which includes `arithmetic_guard_digits`. Transport is checked at `max(digits + 8, digits + guard_digits - 10)` digits and the arithmetic guard digits are scratch, so an analytically zero endpoint constant is left at about the working precision: more arithmetic digits do not shrink it and a refined basis (same constants) does not either.
  - D144 (sector protocol at `da02de85`, 124 working digits, 160 arithmetic guard digits, 85 check digits) left such constants at `10^-131`–`10^-139` of the largest one, in `eta^-1` and `eta^-2` buckets whose noise scale (`sum |w f| max|c|`) is `10^6`–`10^15`: buckets of `10^-118`–`10^-147`, 33–61 digits below the `10^-85` tolerance, judged against an own uncertainty of `~10^-278`. They were ambiguous, so each evaluation retried with `check digits + 8` more arithmetic digits (guard 160 → 259 → 359), the buckets plateaued and were rejected as persistent poles, sample coordinates were retried at higher working precision, and fit grids were abandoned (125 local and 36 sample retries, none recovered, 16.1 GB peak against 4.5 GB and no retries at `97a39b8a`, before the run was stopped after 1.6 hours). At the working precision every bucket logged on the first grid is zero with 7–15 digits to spare.
  - The acceptance keeps its form and its cap at the check ceiling, and the projected value is unchanged. A tiny weight on a nonzero constant that is alone in its bucket (`10^-100/eta` on `y = 1`) stays uncancelled, since its uncertainty scales with the weight; beside a weight on a constant that is zero to working precision (`(10^-100/eta, 1/eta)` on `(1, ~0)`), the tiny pole is accepted below the working precision, like the semantic change below. A constant above the working precision stays ambiguous and is retried by its excess over it, not by the check digits. Constants supplied exactly (`project_limit_terms`, the sealed `project_limit_at_digits`) keep the rounding of the basis precision.
  - Semantic change: a tiny nonzero constant on a divergent weight below the working precision is now a numerical zero, for example `(10^-100, 1)` on `(1/eta, 1)` in a 60-digit evaluation, whose finite value is `1` either way. At 102 digits and above it stays ambiguous.
  - Known limit: constants that are only as accurate as the transport check (up to 10 digits below the working precision) still sit above the floor. They are retried and rejected as before, with a smaller retry. In D144 this affected buckets seen only after sample-level retries at 164 and 204 working digits.
  - Known limits from review: the smaller retry lets `Ambiguity::resolve` call a bucket zero when first-attempt arithmetic rounding `e` digits above the floor hid a persistent residue up to about `e/2 - 4` digits above it (still at least 10 digits under the check ceiling). Spectral and supplied (sealed) evaluations keep the arithmetic-precision floor and have no precision retry, so with `arithmetic_guard_digits > 0` they can still reject such buckets. The floor `2^(16 - working bits) max|c|` lies within a factor of 2 below `10^-working max|c|`.
  - `transport_profile::working_precision` derives the floor from `FlowOptions`; a unit test checks that it ignores the arithmetic guard and is unchanged by `retry_options`.
- Check every divergent bucket of every target before accepting a physical limit, and cap the refined-basis shortcut at the check ceiling.
  - `frobenius::project_limit_terms` now collects every failing divergent bucket (`ProjectedLimit::divergences`) instead of stopping at the first, and requires `norm <= tol * max(scale, 1)` (with at least two added bits) before accepting a refined-basis shrinkage. An earlier ambiguous bucket that resolves to zero on retry can no longer hide a later genuine pole or second ambiguous bucket on the same target, and basis rounding above the check ceiling cannot mask a pole or pass an out-of-tolerance coarse finite part.
  - `PreparedFlow::evaluate_once` (`resolve_projected_limits`) evaluates every divergent bucket across all targets before returning: any definite accuracy failure takes precedence over a precision retry, and ambiguous buckets on multiple targets are recorded together so they resolve in a single precision retry instead of consuming one retry per target.
- Trim refined endpoint evaluations, release finished defect rows early, and share a table-wide prefetch memory budget.
  - When a divergent physical-limit bucket triggers the higher-precision endpoint basis check
    (`project_limit_terms(.., refined)`), the refined basis is evaluated only through
    `frobenius::limit_projection_order` — the deepest series index `floor(-lambda) - min_v` any target projection
    reads, capped at `options.series_order` — instead of the full transport series order. Because the Frobenius
    recurrence and basis transformation are causal (`low <= 0`), every projected coefficient is bit-identical to the
    full-order evaluation while avoiding 891-bit order-80 allocations on large resonant endpoint systems (such as
    D187's 54-master and 35-master families across 16 workers).
  - `DefectRows::at_infinity` is dropped immediately after the infinity match before ODE transport and endpoint
    projection, `DefectRows::at_origin` is built per defect check instead of held across projection/refinement, and
    the endpoint bases are released before any spectral arm.
  - All `DagBackend` workers sharing a `SymbolicDags` table now share a 64 MiB table-wide prefetch budget
    (`MAX_TABLE_PREFETCH_BYTES`) via an atomic RAII charge in addition to the per-backend cap, preventing 16
    concurrent workers from hoarding up to 512 MiB of prefetched reductions across recursion levels.
- Large replays of a shared symbolic graph run within a memory budget. When sixteen workers waited for the D186 `part0`
  build (132,988 retained nodes), all of them replayed it at once as it was published, each with a modular attempt
  and an exact replay of about 420 MB: the 5 GB cgroup killed the fit. D187 reached its 5 GB limit the same way.
  - A replay of at least 4,096 retained nodes is admitted by its estimated working set, 640 bytes per retained node or
    distinct coefficient with a modular attempt and 384 bytes exactly (16 concurrent compact replays of D186 `part0`
    peaked at 628 and 373). Up to 768 MiB of such estimates run at once: four D186 `part0` replays with a modular
    attempt, seven exact ones, and all sixteen of D187 `part0` or `06ce0523bd1f`. An estimate above the budget is
    clamped to it, so any replay runs, alone at worst; smaller replays never wait.
  - Waiters hold no lock and help with offered leaf work (coefficient conversion and forward rows of the running
    replays, native searches) instead of sleeping, and return `Cancelled` when their run is. A permit returns its
    share when dropped, also on an error or panic.
  - The modular-or-exact budget is read when the replay is admitted, and a replay records its measured cost before
    returning its share: replays of the same target set that waited for it skip a modular attempt measured costlier
    instead of planning its proof again.
  - When the last large replay ends after one of at least 32,768 retained nodes, freed pages are returned to the
    operating system (`malloc_trim`).
- Frobenius matches and physical-limit projections judge defects and divergent buckets by the solution itself.
  - The source defect `rho = D theta y - M y` is compared with `tol |D_i(z)| max_j max(|y_j|, |theta y_j|)` instead of
    with the size of its own terms. A cancelling coupling such as `theta a = 8 H z (b - c) + K (8 z)^K b` (`H = 10^60`,
    `K = 128`) made the terms huge while the solution and the omitted unit term stayed small, so a truncation that
    missed that term passed at `eta = 0` and at `eta = infinity`. The omitted-power majorant uses
    `|ln r| + pi` and `exp(Re lambda ln r + |Im lambda| pi)`, rounded upward, so it bounds the whole circle rather
    than the positive real ray.
  - Defect ratios are compared as MPFR logarithms (`defect::log10_ratio`, shared with the endpoint match), so a ratio
    of `10^-600` no longer underflows `f64` to zero and a positive excess never reads as a pass. A defect that fails
    only where every failing row is within its rounding noise asks for more working bits
    (`InsufficientPrecision`) instead of rejecting the match.
  - A divergent bucket is accepted as zero only when it cancelled through the check digits among its own terms, or
    lies within its constants' own uncertainty (working-precision rounding relative to the largest constant, the change
    from the reference constants), each capped at the tolerance times the finite scale. A sum within only what noise
    at the tolerance in every constant could leave is ambiguous: constants `(10^-100, 1)` with weights `(1/eta, 1)`
    previously projected to `1`. The ordinary physical limit repeats an ambiguous bucket at higher precision
    (`InsufficientPrecision`), accepts it as zero once its amplitude shrank by at least half the added digits, and
    otherwise rejects it with `Error::Accuracy`. The sealed `project_limit_at_digits` has no such retry and maps every
    divergence to `Error::Accuracy`.
  - An analytically zero entry of the numerical endpoint basis is left at the rounding of the recurrence and basis
    transformation that built it, and times a nonzero constant it looked like a pole. The sampled AMF limits of D186
    and D187 (`1/160000`, 488 and 595 bits) failed this way, also at 42f5ecf2: entries of `10^-138` at order 1 of
    shifted `eta^-2` columns, multiplying constants of `10^7`. When a bucket fails at the working precision, the
    ordinary physical limit now evaluates the endpoint basis once more at `max(64, bits / 2)` more bits and projects
    the same constants on it (`project_limit_terms(.., refined)`). The bucket is the basis's rounding, and zero, if it
    shrank by at least half the added bits. A nonzero entry or a tiny constant does not shrink and is classified as
    before. Transport is not repeated.
- Symbolic DAG predictions, prefetches, probe overrides and native helpers respect their limits.
  - A `Progress::Reduction` callback that installs a probe override now sends that reduction to the inner backend,
    as an override installed before the call already did; the shared table neither serves nor records it.
  - The follow predictor keeps at most 256 predicted next requests per family. Their bytes are charged to the table's
    memory budget and evict with it, and an evicted family forgets its predictions. Prefetched joint reductions are
    held per backend within 32 MiB: an entry larger than that is not stored, a newer entry replaces older ones of the
    same family or of dead snapshots, and the oldest are dropped to fit.
  - When concurrent sibling coordinates fail, the failure of the earliest sibling wins even if it was deferred because
    another worker was building it; the walk waits for earlier deferred siblings before returning a later failure.
  - A helping waiter whose own job was cancelled leaves after the item it is running instead of draining the whole
    shared board.
- Modular replay proofs use checked arithmetic, release their atom maps, and plan within their budget.
  - Atom exponents and proven degrees are summed, negated and multiplied with checked arithmetic throughout bounding
    (`sum`, `cofactor`, `Atoms::part`, the integer-atom refinement, `coprime_base`, `row_bounds` and the per-row
    `requirement`). A chain `P * (P^(2^14))^(2^17)` reached `P^(2^31 + 1)`, which wrapped to a negative `i32`
    exponent and moved `P` into the denominator bound. Any overflow now declines the modular replay
    (`Decline::Overflow`), and the replay runs exactly.
  - `row_bounds` counts each node's parent references and drops a child's atom map after its last parent (roots keep
    theirs). Live bytes of the maps, the atom table and per-node scratch are priced with checked arithmetic before each
    allocation against 128 MiB per bounding (`Decline::ProofMemory`). A 36,000-edge chain of distinct factors `x - j`
    previously held every map at once (5.2 GB on one worker) before admission ran.
  - Planning checks each row's primes (at most 2^12), points (at most 2^14) and finite height before the first round,
    so a billion-bit row declines at once. Rows are planned in decreasing prime order (one pass instead of two scans
    per round), the cancellation check runs every 64 rounds, and planning stops once the work exceeds the budget.
    Bounds that overflow, exceed proof memory or exceed the per-row limits are recorded as unbounded work and skipped on
    later fibers of the same target set.
  - A measured exact replay caps the proof budget directly at 0.8 of its cost (2.0 once a modular replay was measured
    faster). The fixed 2^22-unit default applies only while the exact cost is unknown. Previously it was also a floor,
    so a 10 ms exact replay still admitted about 50 ms of proof work.
- Modular replays of shared symbolic graphs are accepted only with a deductive proof; otherwise the replay is exact.
  Previously a reconstruction was accepted after agreeing with two further primes at fresh points, so an entry whose
  exact value vanishes modulo every sampled prime (for instance `p q1 q2` behind a 128-rule unit chain) came back as
  zero.
  - Every edge coefficient is split once into atoms: irreducible primitive factors of its numerator and denominator,
    and the prime-power and residual parts of their integer contents. Along post-order each node's exact row is
    bounded as `A_v R_v`, where `A_v` is a product of atoms with signed exponents (numerator atoms cancel denominator
    atoms) and `R_v` is a row of integer polynomials with a proven degree and upward-rounded `log2` L1 norm.
  - For a candidate `n / q` the difference to the exact row is `G / (D_t q)` with `G = q N_t - D_t n` in `Z[x]`.
    Agreement of every entry (zeros included) at `deg G + 1` distinct regular points modulo dedicated 62-bit primes
    whose product exceeds the height bound proves `G = 0`. The denominators of the checked entries are inverted
    together.
  - Bounds are computed before reconstruction. A replay whose proof would cost more than 2^22 work units (a few
    hundredths of a second), 2^14 points per prime or 2^12 primes runs exactly, without paying for the modular passes.
    The stage message reports the bound, the proof's primes and points, and the bounding and checking time.
  - `Pass::new` prices its support bitsets with checked arithmetic before allocating them, and per-entry tables are
    priced before the first point. An unaffordable replay is forward-only or declines for memory.

  Measured on all 62 dumped D186/D187 graphs at eps = 1/160000, single-threaded on a heavily loaded host (load
  400-640). Every result was identical to exact replay.
  - Deductive bounds are loose wherever IBP sums cancel. D186 part0 (132,988 nodes) needs degree 17 and 121,972 bits
    against at most 3,592 bits in its entries: 1,968 primes and 400 s, against 58.8 s exact. D187 `8c07322c6b16`
    (7,040 nodes) needs degree 393 (actual 6) and 14,182 bits: 60 s, against 54 s exact. No measured proof was
    cheaper than the exact replay it replaced. The cheapest losses were 0.56 s against 0.37 s; the worst small one
    (94 primes) took 3.5 s against 0.37 s.
  - With the final budget, D186 proves 10 graphs, replays 15 exactly after bounding and 7 below the modular size;
    D187 proves 3, 19 and 8. Proofs take 1.3 s and 0.8 s per coordinate (at most 0.23 s each). Bounding the declined
    graphs costs 6.5 s and 5.7 s per coordinate.
  - This gives back the modular replay speedup of the previous release: replay per coordinate is now about the exact
    replay time. In this survey that was 132 s for D186 and 147 s for D187 (all exact), against 14-16 s and 9 s
    before. The modular passes themselves were unchanged (D186 part0 in 6.6-9.6 s).

- Matched Frobenius expansions are checked against their source equation, and a divergent endpoint bucket is discarded
  only when its sum is a genuine cancellation.
  - A truncated series can agree with a longer truncation and still be wrong: a gap series has no terms between the
    retained order and a large omitted power. The matched solution now has to satisfy the exact polynomial rows
    `D theta y = M y` at the matching point, at `eta = 0`, at the nearer `eta = infinity` match and at the outer
    infinity start. The bound is the evaluated residual plus a no-cancellation majorant of every omitted power, relative
    to a majorant of the row's own terms. Nearer matches at infinity and the ordinary origin endpoint are held to the
    transport tolerance, and a failing nearer candidate is skipped. The outer infinity start and the sealed endpoint of
    supplied and spectral flows were never trusted beyond the requested accuracy, and are held to `digits + 8`. A
    failing outer start moves four times further out for ordinary flows (at most four times) and otherwise returns an
    accuracy error, as does a failing sealed endpoint.
  - A divergent bucket in `project_limit_terms` is accepted as cancelled only if nothing entered it, or if its sum is
    within the tolerance of both the size that constant noise could leave there (the bucket's summed `|w f|` times the
    largest `|c|`) and the finite value's scale (at least one). A tiny weight on a nonzero constant, such as
    `10^-100/eta`, is reported instead of discarded. When precision cannot cancel the bucket it is retried as before.
    A genuine divergence is now `Error::Accuracy` (was `Error::Numerical`).
  - `local_check_digits` takes the transport precision, so a check never demands digits the transport cannot carry.
    `endpoint_radius` forms `10^-e` in MPFR and stays strictly positive for thousands of check digits (it underflowed
    to zero in `f64`).

- Correctness fixes in the fit scheduler, sibling walk, boundary planning, Taylor screening and epsilon grids.
  - A one-loop boundary planned from a basis prefix returns `Truncated`, so the complete basis plans it. A prefix
    cannot see a leading column that starts above its order.
  - The detached symbolic-search thread runs under the caller's cooperative Symbolica budgets, which are thread-local
    and were dropped before.
  - Shared symbolic graphs follow the session's probe-provenance rule. Under `RUSTRED_PROBE_POINT` (or on Windows) a
    family is reduced unshared, and a search that observed the override is used once and never published.
  - Waits for a family's graph build or a build permit help with offered work as before, and now return
    `Error::Cancelled` when their run is cancelled.
  - A sibling pass stops at its earliest failure in walk order, whichever thread fails first. A later sibling failing
    first no longer stops an earlier one from starting, so the reported error and every value before it no longer
    depend on scheduling.
  - The last allowed predicate of a Taylor chart is never screened, so a chart always reaches its complete residual
    before giving up.
  - Wide (non-compact) epsilon grids never repeat a node of an earlier attempt. At width 20, attempt 1's tenfold
    radius with 22 half-nodes repeated two of attempt 0's nodes. A repeating grid is now contracted, as compact grids
    are, and its working precision follows the contracted radius.

### Changed
- Fuchsian normalization of a system of fractions (`normalize::fuchsian_on_fractions`, so `prepare_frobenius` and `fuchsian_form`) keeps the block-triangular structure of the system and lowers ranks by kernel balances. Normal forms and transformations differ from those of the whole-matrix balances; they are other Fuchsian forms of the same system (`normal == source.change_basis(T)`), with smaller coefficients.
  - When no diagonal shearing makes the system Fuchsian and its graph (an edge `i -> j` for every nonzero `a_ij`) has several strongly connected components (`normalize::components`, Tarjan's order, in which the matrix is block lower triangular), each irregular diagonal block is normalized alone by Moser's balances (within its own Moser bound), the whole system takes the block-diagonal change of basis `T_p^-1 A_pq T_q`, and a diagonal shearing removes the poles of order two and more left in the off-diagonal blocks (`normalize::fuchsian_by_blocks`). With Fuchsian diagonal blocks and an acyclic block graph that shearing always exists. Zero blocks stay zero, so the normal form has the source's blocks. A system of one component takes Moser's balances on the whole matrix.
  - A Moser step first tries a balance by a projector onto the kernel of the leading coefficient `A0` along coordinates (`normalize::kernel_balance`): with the reduced kernel basis `u_k` (one at its free index `f_k`), `P = sum u_k e_(f_k)^T` over the whole kernel or a single `u_k`, whose new leading coefficient `(I - P)(A0 + A1 P)` is screened on rational numbers. The candidate of least new rank is applied if it lowers `(order, rank)`, so Moser's bound still holds; otherwise the Jordan-chain projectors are tried as before. Its entries are those of the kernel basis, where the chain projectors carry the inverse of the whole Jordan basis: on the 28-master block of D2302 their coefficients grew to 15,006 digits.
  - D2302's 62-master system (`e0b892c371bd`, 21 components of at most 28 masters, `frobenius::prep_bench`, one test thread, unpinned, at a machine load of 190 to 300): at zero, which never finished before (26,075-digit coefficients by the 27th balance), the preparation takes 2.2 s, with a 1.13 MB normal form, a 0.20 MB transformation and a 36 MiB resident peak; at infinity it takes 1.5 s with a 0.71 MB normal form, where the whole-matrix balances took 506 s (on 4 CPUs), 116 MB and 495 MiB. Blocks alone, without kernel balances, took 297 s at infinity (43 MB) and 4,204 s at zero (262 MB, 1.06 GiB peak). Of the next largest cached systems (21 to 25 masters), `83a3db39dccd` at zero takes 0.03 s instead of 0.38 s (normal form 52 KB instead of 221 KB, whose four components the whole-matrix balances merged into one of 19 masters); the preparations of the others are unchanged (equal digests).
  - Soundness on D2302 (`frobenius::block_preparation_tests`, order 60, at `1/10^4` and `1/10^6`): the prepared bases solve the source system to 116.9 and 114.5 digits at zero and 111.5 and 109.1 at infinity at 120 working digits (161.7 to 194.6 at 200), with column-scaled pivots of 5.6e-32 and 5.6e-44 at zero and 9.8e-34 and 2.7e-38 at infinity that do not change between 120 and 200 digits (a scaling by powers of `x`, not a singular basis). At infinity the whole-matrix basis spans the same solutions: `Y_whole M = Y_block`, with `M` solved at the first point, holds to 56.7 digits at the second (200 digits; the whole-matrix basis solves the system to only 7.4 and 9.2 digits there). Its resonant solves are ill-conditioned: at 60 to 120 working digits the whole-matrix evaluation returns `InsufficientPrecision` (asking for 324 to 622 bits), where before the resonant fix it returned a basis with no correct digit (0.0 at 100 digits; at 200, 87.2 digits of agreement and 5.2 and 7.1 of residual). The prepared bases need correct resonant solves: before the fix of the resonant zero tests (`frobenius::resonant`, Review X B1, under Fixed) the shear normal form at zero held only 19 to 33 digits at 60 to 90 working digits, and the normal system's own basis lost them the same way, so the evaluation lost them, not the normalization. With it, the bases hold 55.2 to 95.7 digits at zero and 54.9 to 94.7 at infinity at 60 to 100 working digits (at the first point; 54.8 to 95.5 and 52.9 to 92.1 at the second), strict endpoint evaluations alike.
  - Removing the off-diagonal poles by unipotent gauges `I + B x^-k` (a Sylvester equation per block, `normalize::sylvester_on_fractions`) instead was measured and is kept for tests and the bench (`RUSTFLOW_FROBENIUS_BENCH_POLICY=sylvester|shear|whole`): on D2302 it prepares in 4.2 s and 1.7 s with normal forms of 1.46 and 0.79 MB. Its bases evaluate about as fast; at zero they hold 58.3 to 98.0 digits at 60 to 100 working digits (shear 55.2 to 95.7), at infinity about 8 digits fewer than the shear bases (46.7 to 86.7 against 54.9 to 94.7). Before the resonant fix neither was reliable at zero: the Sylvester bases lost their digits at 60 and 65 working digits (17 digits) and the shear bases at 65 to 90 (19 to 20), each by a rounding residue taken for a pivot. The bench also prints the blocks, the transformation's Laurent orders and the exponents' span (`prep_bench::preparation_shape`).
  - Tests: `normalize::block_tests` (components, random block systems with irregular, resonant and coupled blocks under both policies, cancellation, one-component systems, the direct shearing), `normalize::fraction_tests` (whole-matrix reference against the original atom normalization, block forms as changes of basis), `frobenius::block_preparation_tests` (block and whole-matrix bases of random systems span the same solutions; ignored, a cached system: `RUSTFLOW_BLOCK_SOUNDNESS`).
- A modular graph replay checks its proof primes on the fit's idle helpers (`native::modular_replay::proof::prove_with`, `ProofHelpers`): up to `MAX_PARALLEL_PRIMES` = 16 primes at once, as many as the active rows still need. The checks are read in prime order and the first that decides ends the round, as in the serial loop, so the outcome, the primes, points and passes are the serial ones; checks the serial loop would not have reached are discarded. Without helpers the loop is the serial one. D1898's 15,624-node boundary graph (`amflow_boundary_single_mass_child#cf8cec5afb70`, 25 targets, proof of degree 83 and 4,973 bits over 81 primes and 7,128 points): 22.8 s serial, 3.8 s with 8 helpers, identical rows (the exact replay takes 52 to 58 s on one thread). The cost policy is unchanged: its default budget still declines this proof (planned 4e9 units), and a fit's helpers are idle only in its tails. `bench_dumped_replays` takes `RUSTFLOW_REPLAY_BENCH_HELPERS=N` idle helpers. Test: `native::modular_replay::tests::primes_checked_at_once_prove_exactly_what_serial_checks_prove` (valid, corrupted and truncated rows, and whole replays, serial and with helpers alike).
- Frobenius preparation (`DifferentialSystem::prepare_frobenius`) builds the eigenvalues, generalized eigenspaces and leading Jordan chains of a residue of rational numbers on rational numbers (`frobenius::rational_leading`, `algebra::rational_eigen`), and reads the residue of a system of fractions from their Laurent coefficients (`normalize::laurent`); other residues keep the atom path. The values, and so the prepared object, are those of the atom path. Its progress reports how long each phase took: `collected the exact Frobenius denominator conditions (N conditions, elapsed_ms: T)`, `normalized the exact Frobenius system (N masters, elapsed_ms: T)`, `factored the exact Frobenius indicial blocks (B blocks, R roots, rational|atom path, elapsed_ms: T)`, `constructed the exact Frobenius eigenspaces (N masters, elapsed_ms: T)` and `evaluated the prepared Frobenius recurrence (N masters, order K, elapsed_ms: T)`; the existing stage names are unchanged. On D2302's 62-master system at infinity the preparation takes 506 s on 4 CPUs (normalization 334 s, residue and indicial factorization 46 s, eigenspaces 126 s) with a 495 MiB resident peak; the normal form alone holds 116 MB of atoms. `frobenius::prep_bench::bench_cached_frobenius_preparations` (ignored) prepares cached reduction systems and prints each stage, the resident growth and a digest of the prepared object (`RUSTFLOW_FROBENIUS_BENCH`, `_MIN`, `_LIMIT`, `_ENDS`, `_ATOMS` for the atom eigenspaces, `_LIVE`). Tests: `frobenius::typed_preparation_tests` (Fuchsian and balanced systems, irrational residues, a 20-master system and, ignored, cached production systems: typed and atom preparations identical).
- Fuchsian normalization on fractions (`normalize::fuchsian_on_fractions`) takes every Moser step on rational numbers (`normalize_typed`: leading and subleading Laurent coefficients, ranks, nilpotent Jordan chains, their basis and inverse, chain and refined projectors) and applies a balance by its closed form. A projector `P = UV` (`VU = I`, from its reduced row echelon form) gives `A' = A + (x-1)PA + (1/x-1)AP + (2-x-1/x)PAP + P/x` and `T' = T + (1/x-1)(TU)V`, instead of the general change of basis `B^-1 A B - B^-1 B'` with a dense `B`; a projector that does not factor that way keeps the general change. Each rank and kernel comes from a unique echelon form and each product is exact, so every decision, the normal system and the transformation are the values of the atom loop. The balance budget of `prepare_frobenius` is Moser's bound, `(p - 1)(n + 1)` balances for a pole of order `p` and `n` masters (at least 32, `normalize::balance_budget`): every balance lowers `(order, rank)`, so the bound never cuts a converging normalization short, where the fixed 32 stopped a 62-master system of D2302 (order 7, about 49 balances needed) with `Limit("Fuchsian normalization balance budget exhausted")`. Measured on that system (`frobenius::prep_bench`, 4 CPUs): a balance after the 24th takes 6.8, 26 and 216 s instead of 32, 240 and 1,772 s, and the end at infinity normalizes in 334 s (20 balances). The end at zero still does not finish: its coefficients grow from 53 to 2,583 digits (leading coefficients from 77 to 2,977) and its fractions from 18,903 to 84,252 terms within 25 balances (87,876 terms and 26,075-digit coefficients by the 27th, `frobenius::prep_bench` trace), and finding the Jordan chains of the 26th takes 400 s on either path. Tests: `normalize::fraction_tests` (against the original atom normalization) and `frobenius::typed_preparation_tests::closed_form_balances_equal_general_changes_of_basis` (gauged systems of 3 to 12 masters, closed form against the general change: identical normal forms, transformations and preparations).
- A coordinate of a fit releases each sampled boundary flow once its values are stored (`recursive::RecursiveBoundary::evaluate_many`), instead of keeping every flow it prepared in its memo until the sample ends. A sampled flow is asked for again only while its values are missing (another walk of the coordinate evaluates it, or its evaluation failed), or at another precision, which on a coordinate now prepares it again; preparation does not depend on the precision, so values are unchanged. Only a fit's coordinates (`sampled_coordinate_at`) release their flows: a provider made with `RecursiveBoundary::new` keeps them, so a refinement at another precision still reuses its preparations (`boundary_batches_share_preparations_and_preserve_mass_choices`, unchanged).
- Rational eigenvalues of a residue whose entries are rational numbers come from a typed characteristic polynomial (`algebra::rational_eigen`): a Hessenberg similarity over `Q` (O(n³) rational operations) and the minors recurrence, cleared to a primitive integer polynomial and factored over `Z`, instead of the determinant of `λI - A` over rational functions of a fresh symbol and the factorization of that atom. The polynomial is the same and its factorization over `Q` unique, so roots, multiplicities and the error for an irreducible factor of degree above one are unchanged; other residues keep the atom path (`algebra::eigenvalues_on_atoms`). Kernels, row-reduced forms and products of rational matrices are typed as well (`rref`, `nullspace`, `matmul`, `apply`), each equal to the atom functions' values. Tests: `algebra::rational_eigen::tests` (random matrices up to 6×6, Jordan structures with defective blocks, repeated and integer-spaced eigenvalues, irrational factors, sparse 20×20 and 30×30 matrices and a 50×50 residue with known roots, each against the atom path).
  - Measured with a temporary trace in 16-worker fits: D186's 16 coordinates prepared 2,926 sampled flows and asked for 4 of them again, all at the same precision; their memos held about 100 MB of allocation-tagged memory at the late peak (DE derivations about 50 MB, the rest of the preparations about 16 MB, memo keys about 13 MB), released only as each sample ended. D187 asked for 623 of 3,334 again, 622 of them at a higher precision, which now prepare again.
  - 16-worker fits, six of each graph, two blocks of them interleaved with the parent: D186 peak 0.658 to 0.821 GB, median 0.72 (parent 0.771 to 0.931, median 0.90); D187 0.734 to 0.767 GB, median 0.74 (parent 0.729 to 0.819, median 0.77). CPU per block −1.1% and +0.5% on D186, −0.4% and +1.2% on D187; wall within the shared machine's noise. The peak is a burst of under a second at the end of the fit, when the coordinates stream, check and compile in lockstep, so it moves by about 0.15 GB from run to run. Coefficients, errors, digits and samples are bit-identical, as are D216 (16 and 1 workers), D21, and the sector controls D061, D124 and D140.
  - Tests: `sampled_coordinate_releases_its_memo_and_shares_exact_flows` and `sampled_flows_return_their_preparations_and_prepare_them_again_identically` check that a standalone provider keeps its sampled flow and a coordinate gives the same value with its memo holding no flow once its values are stored, that another precision prepares the flow again, and that the released flow evaluated again (preparing its bases' preparations again) gives exactly the values of a fresh flow.
- Tests and small follow-ups from an independent review of the packed search rules, the index-only raw builds and the idle memo cap (which found no path to a changed value, a failure or a hang).
  - Tests written by the review: `native::parametric::tests::packed_boundaries_round_trip` (every coefficient width and both wide variants with the same `Integer` variant after decoding, a wide-table index and a term count beyond one varint byte, every exponent width up to `u16::MAX`, terms with none and with all 256 exponents nonzero, 0, 1, 255 and 256 variables, zero polynomials, empty branches), `sets_of_256_maps_pack_and_257_stay_plain` (map index 255 round-trips; a 257th map met after 256 polynomials were encoded leaves the set plain with its rules intact), `packed_sets_scan_like_plain_sets` (on searched rays a scan of the packed set finds the same first rule as a scan of the plain set, 375 applications), and `reduction::symbolic_dag::tests::an_extension_after_a_dropped_memo_builds_the_same_graph` (a family extended after its idle memo was dropped holds the same raw graph by full equality and gives the same reductions as with the memo kept, where the kept memo answers part of the extension).
  - The table counts the builds and extensions that start with a new search memo after the family's memo was dropped (`DagStats::memo_restarts`), and their progress line says so: these repeat searches, which is what the 32 MiB bound on idle memos can cost. On D186 and D187 the bound repeats nothing (ray memo hits 838 and 837, 835 and 833 with the former and the present bound); other graphs were not measured.
  - The comment at `native::parametric::memo::MAX_SESSION_BYTES` said the tables hold about half of the charge. Packed sets are charged about their real bytes, so a memo at the cap holds about 256 MiB; D186's largest family charges 64 MB.
  - `native.rs` no longer re-exports `MAX_SESSION_BYTES`, unused since the idle memo bound stopped being a multiple of it.
  - This file had two "Changed" sections under "Unreleased" and listed two older entries in both (merges had repeated them). There is one section again, newest entries first, and the repeats are removed.
- A `RUSTFLOW_MEMORY_BUDGET` that is set but is not a size fails the fit when it starts, instead of silently giving the default budget (the minor items of the same review).
  - `2GB`, `1.5G`, `512MiB` and `unlimited` all fell back to 512 MiB without a message, so a fit meant to run without a budget waited for the default and showed it only in the last progress line. The value is now bytes or a whole number with a `K`, `M` or `G` suffix that may be followed by `B` or `iB` (binary units, case ignored), or `off`; an unset or empty variable gives the default; anything else is `Error::InvalidInput` naming the variable and the value (`governor::configured_budget`, `budget_from`, `parse_budget`).
  - `docs/usage.md` now says that each fit has its own budget (two fits at once in one process each get the whole of it), and that once the charges alone reach the budget the governed phases run one at a time: a budget far below what a fit's flows keep costs wall time, never values.
  - `allocator::map_large_allocations` sets glibc's mmap threshold twice. A `free` of a mapped block on another thread checks that the threshold is still dynamic and then stores the block's size as the threshold without a lock, so one that made its check before the first call could overwrite the fixed value for the rest of the process (memory behaviour only); the comment states it.
  - Tests: `governor::tests::sampled_two_loop_fits_do_not_depend_on_the_budget` (a two-loop sampled fit with three workers gives the same result with the budget off and at one byte, with streamed bases and charges; the existing test is a one-loop tadpole), `a_set_but_invalid_budget_is_an_error`, more spellings in `budgets_parse_from_text`. Two tests no longer depend on a waiter being scheduled within a fixed time: `reduction::symbolic_dag::tests::a_gated_replay_parks_waits_lays_out_again_and_replays_the_same_rows` waits until the replay has asked for admission (`Governor::waiting`, tests only) instead of 100 ms, and `governor::tests::waiters_help_and_offered_work_is_never_stalled` offers its items again until the waiter has taken one.
- A worker that waits for the memory governor and helps with offered work meanwhile takes a freed budget at most one offered item later (from an independent review of the governor, which found no hang, no lost bytes and no way for a value to depend on the budget or on timing).
  - The waiter helped until no share had work left for it and only then looked at its admission again (`native::parallel::Board::wait_helping`). Only the queue's front may start, so while the front helped with a long list of leaf items a budget that was entirely free admitted no one behind it either. The replay gate this governor replaced let each waiter take free bytes on its own, so this was a regression for waiters behind the front; it could not deadlock, because offered items are finite. The governor now counts the changes that may admit a waiter (bytes returned, an admission that stopped running or became a charge, a reservation that shrank, the queue's front moving; `Governor::wake`), and a helping waiter leaves offered work between two items when the count moved since its admission was last checked. The graph builds' permit wait passes no such signal and helps as before.
  - A divergent-power refinement evaluates the refined endpoint basis from the preparation its flow already holds for the endpoint basis, instead of asking the flow's cache again (`engine.rs`). When a sampled child flow is evaluated on two threads at once, the one that finishes first returns the cached preparation; the other then rebuilt it, or waited for a third thread rebuilding it, while admitted (the one place an admitted phase waited for a lock), and compared a basis of the second preparation with one of the first, which agreed only because the preparation is deterministic.
  - Tests: `governor::tests::the_head_waiter_takes_a_free_budget_between_helped_items` (the budget is returned at item 6 of 600 offered; before, the front and a small request behind it were both admitted at item 600) and `concurrent_admissions_charges_cancellations_and_panics_return_every_byte` (24 threads that admit, nest, resize, keep charges, are cancelled and unwind, with and without a board: nothing reserved, running or queued at the end), both written by the review. The governor's tests pass 10 times of 10 and the library tests once (860 passed, 0 failed).
  - D186 and D187 are not expected to change: on the 16-worker D186 fit 9 of 12,040 admissions waited, 26 s of worker time in all, and one of 13,511 on D187.
- Give each command-line test its own temporary directory (tests only; `tests/cli.rs`, `tests/cli_algebraic.rs`). `Temporary::new` named the directory from the process id and the clock, so two tests of one binary starting together could share it and overwrite each other's `input.json`; `prescribed_rootful_canonical_cli_tracks_the_declared_sheet` failed that way once in a full suite run. The name now also carries a per-process counter.
- Count a shortened first proposal as the whole halvings it skips, and test the floor and the count (from an independent re-check of the step-prediction fixes below, which found them safe to merge and nothing that changes what a check certifies).
  - The transport started its trials at `ceil(log2(cap / radius))`. Its last trial was then between one and two times `2^-31` of the unshortened proposal, not "within a factor two below it" as the entry below says: a chart acceptable only between `2^-31` and `2^-30` of the proposal passed without the prediction and ended in the accuracy error with it. The count is now `floor(log2(cap / radius))`, which makes that entry's statement true: the trials reach the smallest unpredicted trial and stop within a factor two below it.
  - Tests: `ode::step_size_tests::shortened_proposal_counts_as_the_halvings_it_skips` (a mock chart that predicts 1/8, 1/12, 1/3 and 9/10 of the proposal and accepts nothing: 29, 29, 31 and 32 trials, the first at the predicted fraction and the last in `(2^-32, 2^-31]` of the proposal, with the accuracy error naming the trials made); `predicted_radius_is_where_the_certificate_stops_certifying` now also checks that a proposal `2^20` times the predicted radius is shortened to it and one `2^40` times it is left alone. Before, no test failed with the floor back at 64 bits or the trials started at zero.
  - Known limit, now stated at `ROUNDING_MARGIN_LOG2` and pinned by `ode::prediction_tests::predicted_steps_near_the_rounding_floor_grow_by_less_than_four`: within about 15 bits of the rounding floor (guards of 7 digits and below under the default tolerance rule; the default guard is 40) the certificate's rounding part lies between a quarter and the whole of the budget, and the prediction shortens a proposal that would have passed. The re-check measured up to 3.3 times the charts (stiff pole, guard 6, order 189: 80 against 24; a one-bit sweep at order 189 is affected from 97 to 108 bits and at parity from 109), no step limit reached, and parity at guards 12, 18, 40 and 60. Aiming the rounding part at the whole budget removes the growth; it is not adopted because two of 59 ill-conditioned transports at guard 12 then lost 1.5 digits and fell below the 20 requested.
  - Known and left as it is: the tail's aim of `2^-32` does not depend on the order. On complex paths at order 40 and guard 12 the predicted transport takes 21 to 40% more charts (733 to 885, 63 to 88, 523 to 634; none rejected on either side); at orders 80 and 189 it takes fewer on the same paths (ratios 0.70 to 0.91) except one at guard 12 and order 80 (93 to 107).
  - Observed by the re-check and older than this work: on paths where a solution falls far below one and grows back (`y = (2 / (2 - x))^300` through `x = -2`), a transport returns values with fewer digits than requested, down to none, with and without the prediction. The trial budget is `tolerance * max(1, |y|)`, an absolute bound where `|y| < 1`, and `FlowDiagnostics` documents that the transport gives no forward-error certificate.
- A sample's flow returns the exact preparations of its bases (normal form, eigenspaces, transformation, the copies of its system and the lazily built exact rows) when its evaluation returns, not only the infinity preparation after the infinity match. A recursive boundary keeps every sampled child flow in its coordinate's memo until the sample ends, to evaluate it again at another precision, so their endpoint preparations accumulated over the whole fit: on D186 the allocation-tagged exact normal form grew from 17 to 48 MB and the full-basis bookkeeping (`frob.full.other`, the exact rows) from 14 to 84 MB before the samples ended. A later evaluation at another precision prepares them again from the same exact system, with the same exact result; a precision retry inside one evaluation keeps them; a flow shared by several samples keeps them. Values cannot change: preparations are exact and recomputed deterministically. Tests: `recursive::sampled_flows_return_their_preparations_and_prepare_them_again_identically` (a memoized sampled flow holds neither preparation after evaluating, the shared exact flow keeps its endpoint preparation, and the sampled flow evaluated again at 80 digits gives exactly a fresh flow's values). Measured (16-worker cold production fits, two each, values identical to the merged baseline 2228d0ce in every run; wall s / CPU s / cgroup peak GB): D186 159.6 / 1,579 / 1.191 and 165.0 / 1,642 / 1.151, against 165.7 / 1,565 / 1.286 and 171.1 / 1,596 / 1.414 with the previous entry's binary and 157.1 / 1,566 / 1.557 and 174.1 / 1,621 / 1.541 with the baseline; D187 137.7 / 1,495 / 1.152 and 143.1 / 1,535 / 1.132, against 182.7 / 1,555 / 1.252 and 188.5 / 1,483 / 1.169 (a loaded host) and 134.4 / 1,446 / 1.283 and 141.0 / 1,479 / 1.377. Cost: D186 prepares no basis again (5,885 to 5,912 exact normalizations per fit in every run); D187 evaluates about 620 sampled child flows again at another precision and so prepares 6,702 instead of 6,079 (previous entry) and 5,450 (baseline, which also keeps the infinity preparations), about 3% more CPU than the baseline and within the run-to-run spread in wall time.
- The memory governor's default budget is 512 MiB instead of 384 MiB, chosen from its trade-off curve (16-worker cold production fits of the previous entry's binary, Socket 1 of the shared host; wall s / cgroup peak GB; values identical to the merged baseline at every budget): D186: unlimited 173.4 / 1.184, 512 MiB 174.2 / 1.234 (8 replays waited, 18.8 s in total), 384 MiB 159.5 / 1.288 (21 waited), 256 MiB 162.7 / 1.385 (45 waited, 157 s). D187: unlimited 157.5 / 1.265, 512 MiB 139.0 / 1.188 (15 waited, 0.7 s), 384 MiB 156.9 / 1.174 and 158.9 / 1.080 (63 and 192 waited, 50 and 140 s), 256 MiB 161.8 / 1.186 (389 waited, 429 s). The peak, all of it anonymous memory late in the fit (D186 near 140 s, D187 between 90 and 140 s), does not follow the budget: it is set by memory outside the governed phases (graph-build memos, state flows keep across recursive children, the allocator's free pages) and by when the samples overlap, which moves it by about 0.1 GB from run to run. Below 512 MiB the budget only adds waiting (on D187 at 384 MiB the retained streams fill it since the previous entry), so the default is the smallest budget that the two fits almost never wait for; it still bounds how many heavy working sets overlap, which is what raised the peak by 0.26 to 0.29 GB when replays became faster. `docs/usage.md` says what the budget does and does not bound.
- The governor counts what a flow holds rather than what a phase builds. The retained stream of an infinity basis outlives its stream until the boundary match ends, possibly across recursive children, so its admission is kept as a charge (`Reservation::into_charge`) until the constants are matched; a full endpoint basis keeps its admission until the basis is dropped. A charge no longer counts as a running phase and never waits, so holding it across the match cannot stall the queue (`an_admission_kept_as_a_charge_counts_but_does_not_run`); while the endpoint admission is held the flow waits for nothing but the shared exact preparation slot, whose holder never waits for the governor. Values cannot change: admission only orders phases. Measured at the default budget (16 workers, cold, against the previous entry's binary; values identical to the merged baseline in every run): D186 peak 1.288 GB instead of 1.388 GB at the same wall time (159.5 s, 159.3 s); D187 peaks 1.174 and 1.080 GB instead of 1.135 and 1.239 GB, but wall 156.9 and 158.9 s instead of 141.7 and 147.1 s, because the retained streams now fill the budget and 63 and 192 admissions waited (none before). The default budget is chosen again from the trade-off curve in a later entry.
- A sample's flow returns the exact preparation of its infinity basis (normal form, eigenspaces and exact rows, `FrobeniusPreparations::release`) once the infinity match is made: nothing after the match reads it. A flow shared by several samples keeps it. Should the flow be evaluated again (a retry with more arithmetic digits), the preparation is made again from the same exact system, with the same exact result (`released_preparations_are_prepared_again_identically`); a slot that an evaluation is building or reading is left alone. Values cannot change: the preparation is exact and recomputed deterministically, and no sampled fit of D186 or D187 retries. On the 16-worker cold fits of D186 and D187 with the governor at its default budget, cgroup peak memory is 1.388 GB on D186 (merged baseline 1.560 GB, earlier 1.433 to 1.461 GB) and 1.135 GB on D187 (1.30 to 1.34 GB), at the same wall time and with no governor waits on D187. Tagged live bytes at the sampled peak of D186 fall from 1,126 MB to 792 MB (exact normal form 93 to 46 MB, eigenspaces 63 to 37 MB, infinity prefix 79 to 12 MB).
- One memory budget for the heavy phases of a sampled fit (`governor`), of which the replay admission gate is now a client. Admission decides only when a phase runs, never what it computes, so values do not depend on the budget or on the order of admission.
  - Phases that take a reservation of their estimated working set before they allocate, and return it when they end: replays of at least 4,096 retained nodes (`PreparedReplay::working_set`), Frobenius bases held whole (`estimate::basis`, columns × components × orders × the solver's complex size), the retained stream of an infinity basis (`Retention::kept_values`), compiles of the auxiliary-mass equation (`estimate::compile`, four times the expressions' storage plus four values per entry) and Taylor transport (`CompiledSystem::taylor_workspace_bytes`).
  - A phase whose estimate does not fit next to the running ones waits in arrival order, helping with leaf searches other workers offer. The oldest waiter starts once no admitted phase runs, whatever is charged or estimated, so a phase above the whole budget runs alone and nothing waits forever. A thread that holds an admission, or helps while it waits for one, is admitted at once, so admissions never wait inside one another. A cancelled or unwinding waiter leaves the queue. Admitted phases never wait for other work while they hold their reservation; memory held across such waits is charged (never waits) instead. The module notes state these rules and the interface for the graph builds (`Governor::admit`, `Governor::charge`, `Reservation::resize`), which do not use it yet.
  - The budget is `RUSTFLOW_MEMORY_BUDGET` (bytes, or with `K`, `M`, `G`; `0` or `off` disables it), 384 MiB by default. It is a process setting rather than a `FlowOptions` field: the options' debug form identifies archived fits. A fit's progress log ends with a `memory governor` line (admissions, waits by phase and seconds, most bytes reserved and phases admitted at once).
  - The replay working-set estimates are measured again, alone, with `bench_dumped_replays` (glibc heap growth): 371 bytes per retained node or coefficient with a modular attempt and 191 to 240 exactly on D186 `part0`, 360 and 215 to 265 on D187 `part0`. They are now 384 and 224 bytes instead of 640 and 384, which were measured over concurrent replays. A snapshot's parsed-coefficient cache (`ReplayCache`) is about 12 MB for D186 `part0` and 3 MB for D187 `part0`; it is held by the shared table (one per snapshot, for all samples) and stays outside the budget; the first replay of a snapshot, which builds it, is within the exact estimate's range.
  - Tests: `governor::tests` (waiting until an estimate fits, arrival order, a request above the budget, nesting, holders that want more, charges that cannot stall the queue, cancelled and unwinding waiters, estimates re-read while waiting, a disabled governor, waiters that help with offered work) and `fits_do_not_depend_on_the_budget` (a fit with three workers gives the same values with the governor off and with a one-byte budget, under which admitted phases run one at a time; all bytes return). The replay gate tests run on the governor.
  - Production fits (16 workers, cold, measured together with the release of the infinity preparation in the next entry, against the merged baseline 6c8b0afc): at the default budget the governor delayed 20 of 12,045 admissions on D186 (12 replays for 43.9 s in total, 8 bases for 8.4 s) and none of 13,511 on D187; wall 159.3 s (baseline 159.6 s) on D186 and 141.7 s (136.1 s) on D187. Coefficients, comparison errors, working bits, verified digits, samples, refinements and status are identical.
- The search memos of families not being searched keep at most 32 MiB together (`MAX_IDLE_MEMO_BYTES`, two session budgets or 512 MiB before), least recently searched dropped first. With packed rules a memo's charge is close to its real bytes, and the former bound never bound: about 110 MB of idle memos stayed live to the end of D186's fit. A family searched again after its memo was dropped repeats its searches; the results are the same.
  - Measured (allocation-tagged 16-worker fits, the bound set through a temporary override in an instrumented build of this tree): idle memos at the end of the fit 112 to 47 MB (D186) and to 39 MB (D187); the build side's live bytes (`build.*`, which in that build also held the RustRed calls) peaked at 233 MB on D186 and 226 MB on D187, against 306 and 206 MB before, the peaks set by the searches in flight, which vary from run to run; wall 149.8 and 146.1 s, CPU 1594 and 1558 s against 1633 and 1568.
- Parametric banks and the session's search memo keep each ray and generic-domain search's rules packed (`native::parametric::packed::RuleSet`) instead of as RustRed's `SectorRule`s. A packed set keeps each rule's case, target, dispatch policy, exception branches and RHS integrals, and every polynomial as bytes: the index of its variable map in the set's table of distinct maps, and per term a variable-length coefficient (or the index of a wider one in a table of clones) and the variable indices and values of its nonzero exponents. The seed sources of the candidates, which no lookup reads, are dropped. A set with more than 256 distinct variable maps, or a polynomial with more than 256 variables, stays unpacked. The memo charges a packed set its packed size (`memo::set_bytes`), so the same budgets hold more searches.
  - Exactness: a packed polynomial decodes to one with the same coefficients and exponents over an equal variable map (Symbolica compares maps by value), and `parametric::apply` checks a packed rule in the same order as an unpacked one, decoding a polynomial where it cloned one before. A lookup therefore applies the same rule with the same guards, descent and result.
  - Tests: `parametric::tests::packed_rules_apply_as_the_rules_they_pack` (a four-line generic domain and five rays, including production `Bank::search_missing_ray` outcomes: every polynomial decodes equal and every target over four inactive patterns applies alike), `parametric::tests::extreme_terms_and_variable_maps_pack_exactly_and_wide_maps_stay_plain` (`i64::MIN` and `i64::MAX` coefficients, a wide coefficient, a `u16::MAX` exponent, separately allocated equal maps sharing one table entry, a renamed variable failing alike, a 257-variable polynomial left unpacked) and packed charges in `memo::tests::limit_aware_rule_bytes_refuse_oversized_tails_and_charge_affine_charts`.
  - Memory (allocation-tagged 16-worker fits on top of the rule-index change below): the build side's live bytes (`rr.*`, `build.*`) peak at 306 instead of 637 MB on D186 and 206 instead of 460 MB on D187 (a set is now packed in the build's own scopes, so part of what `rr.ray_search` held is tagged `build.*`). Honest fits: cgroup peaks 1.27 GB (D186) and 0.99 GB (D187) instead of 1.56 and 1.30 GB for next2's baseline, at 1515 and 1435 CPU-s instead of 1565 and 1508. Offline D186 `part0` build bench (16 workers): 47.6 s, 378 MB maximum resident and 349 user-s instead of 59.7 s, 799 MB and 389 user-s.
  - The fitted coefficients, comparison errors, working bits, verified digits, samples, refinements and status of both fits are identical to next2's baseline.
- Raw symbolic builds hold their rules only in their rule index (`native::rule_index::RuleIndex`), not also as ordered maps of integrals and coefficient expressions. `FrontierCache::insert_rules` records a raw build's new and replaced rules in the index alone; an extension starts from an index of the earlier graph (`native::RawRestart`, `RuleIndex::from_graph`) instead of expanding the graph back to maps (`RawGraph::to_parts`); and the finished build's graph is assembled from the index (`RawGraph::from_index`). Only the exact fallback expansion, where a build's finite-field images are unavailable, materializes the maps for its pass.
  - Exactness: the index replaces a rule exactly when the map did (an equal rule is kept, a different one replaces it and invalidates the cached weighted frontier), and `RawGraph::from_index` numbers integrals by rank and coefficients by first use in integral order as `RawGraph::new` does from the maps, with the same flags, rows, guards and capacities. The graph, and therefore every replay, is the same.
  - Tests: `rule_index::tests::an_index_of_a_graph_equals_the_index_of_its_maps` (200 random graphs), `raw_graph::tests::a_graph_from_the_index_equals_the_graph_from_maps` (200 rounds with replaced rules and extra visited and residual integrals: equal graphs and footprints) and `native::tests::an_indexed_cache_holds_the_rules_a_map_holds` (100 rounds of 20 random batches: the same rules, rule counts, residual membership, frontier invalidation and materialized maps as a map-holding cache).
  - Memory (allocation-tagged 16-worker fits against ef15c4b3): the build helpers' live bytes peak at 6 instead of 183 MB (D186) and 5 instead of 37 MB (D187), the build owners' at 92 instead of 120 and 39 instead of 54 MB, and the owner's allocations around a search (the restart) at 68 instead of 225 and 44 instead of 77 MB. All build-side tags together (`rr.*`, `build.*`) peak at 637 instead of 821 MB on D186 and 460 instead of 521 MB on D187; the rest is the ray banks and search memo (`rr.ray_search`, 570 and 368 MB). Offline D186 `part0` build bench (16 workers): process peak 799 instead of 940 MB, 59.7 and 58.4 s on the loaded host.
  - The fitted coefficients, comparison errors, working bits, verified digits, samples, refinements and status of both fits are identical to ef15c4b3's.
- Scope the test switch that makes a flow build its full infinity basis to one family (tests only; `frobenius::stream::retention_stats`). The switch was process-wide, so while `recursive::retained_infinity_bases_*` held it on, the flows of any test running in the same process built full bases too. `recursive::coordinates_share_exact_region_algebra_with_identical_values` compares its own evaluations bit for bit and failed in four of six runs beside those tests, with values differing near the 88th digit. `FULL` now names the ε symbol of the family it applies to (derived families copy their parent's symbol, so its nested flows follow), the engine asks `retention_stats::full(family.epsilon)`, and the retained-basis test asserts through the new `SWITCHED` count that the switch reached its own flows. No production code path changes: the switch exists only under `cfg(test)`.
- Compile and run `ode::step_size_tests` again (tests only). The file lost its module declaration in 3f1daeae and was edited twice since without being built; its nine tests (bracketed proposals at two precisions with a complex waypoint reversal, the sparse entire defect guard, the nonmonotone predicate of a mock system, trial budgets, cancellation and fatal errors during the optional search, the explicit default and waypoint budgets, no upward trials after a successful first proposal) pass as they stand.
- Document what the fixed-width forms leave unchecked, as the review found, and correct the entry "Sum the Taylor values … in fixed-width arithmetic" below, which says no bound reads those values. They are read: the conditioning check measures its enclosures against them, the trial budgets (`source::bounds_fit_budget`, `local_budget`) scale with them, and the point defects (`residual_is_small`) compare the derivative defect with a budget scaled by their magnitude, without a rounding allowance. Their error, within `2 (N + 1) u Σ |c_k|₁ |h|₁^k`, is no larger than that of the MPFR kernel those readers took before.
  - `conditioning::check_balls`: on Taylor charts the fixed balls and the values sum the same coefficients by the same Horner steps, so the difference `delta` between the ball centers and the values is zero or about zero by construction and no longer an independent check of the values; the radius still measures their conditioning (comment).
  - Known and left as they are (comments): `Mag` exponents add as unchecked `i64` (`Mag::mul`; a wrap needs a widened MPFR exponent range and a radius near its ends); `Fixed::coefficients` (`conditioning/native.rs`) converts under a `debug_assert` only, exact by construction; `fixed_taylor` returns +0 where MPFR may return -0, and no reader looks at the sign of a zero.
- Test the step prediction on whole transports (`ode::prediction_tests::predicted_steps_stay_near_the_unpredicted_proposal`): on the six fixtures where the review found the steps collapsing (20 digits, order 80, integer residual: the stiff pole at guard 40, the coupled system at guards 40 and 60, the pole at guards 18 and 12, the coupled system at guard 12), the predicted transport finishes within the default `max_steps`, accepts at most a quarter more charts (plus two) than the tail and pole proposals alone, rejects at most an eighth of its charts more, and carries the requested 20 digits against the exact value or the unpredicted transport. It now accepts 188, 136, 250, 11, 11 and 69 charts, the unpredicted counts, with no rejected trial; before these fixes it took 1,300, 2,509, 3,726, 35 and 2,623 charts and hit the step limit on the last.
- Test the fixed-width balls where only the register error or the second-order Horner term keeps them enclosures, and the recurrence certificate above two limbs (tests only; the review's mutants of `numeric::fixed_ball` found these terms unpinned).
  - `numeric::fixed_ball::tests::cancellation`: a shift, a Horner step and a ball sum with `a = -fl(b c)` at full-width operands, where the register error `(L + 1) T ulp` is the whole error of the stored center, at 2 to 16 limbs; the Horner step with radii comparable to the centers or larger, at every corner of the boxes and every limb count; the shift at degrees 60 and 189 at 190, 448 and 1024 bits; radii at both ends of MPFR's exponent range next to guarded centers, compared with the exactly checked shift without them (exact rationals there take minutes). Under the review's mutation switch, dropping the register error from the shift (m1) or the Horner step (m8), or the radius of `z` from the Horner step's `|z| + z.r` (m11), now fails `shift_near_cancellation_is_enclosed`, `horner_near_cancellation_is_enclosed` and `horner_with_wide_balls_encloses_every_corner` respectively, where no test failed before. m16 (`BallSum::upper` without its `2^-52` slack) and m18 (a rounded ball without its one-product register error) still pass every test: the `2^-53` upward rounding of `Mag::of_real` exceeds either term, so they may be equivalent.
  - `ode::recurrence::tests::fixed_tail_brackets_at_every_width` brackets the exact rational tail at 129 to 1024 bits, and `complex_proof_bounds_the_exact_defect_at_wide_limbs` checks that the certificate bounds the exact rational defect at 190, 448 and 933 bits and agrees with the MPFR ball certificate within a factor 1.0000000000000009.
- Give the step prediction a floor and count a shortened proposal as the halvings it skips (`ode::recurrence::PREDICTION_FLOOR_BITS`, `transport_series_observed`). The prediction proposes nothing below `2^-31` of the tail and pole proposals; before, it went down to `2^-64` of them, from where the 32 local trials could halve a step until it rounded back to its center (`InsufficientPrecision`). The transport now starts its trials at `ceil(log2(cap / radius))`, so they end at the smallest step of the unpredicted trials (`2^-31` of the proposal) or within a factor two below it, with the same accuracy error as without a prediction; the error reports the trials made.
  - Tests: `predicted_radius_is_where_the_certificate_stops_certifying` checks that a tolerance nothing meets down to the floor leaves the proposal unchanged.
  - Measured (16-worker production fits, cold, `run_profile.py` on Socket 1, this entry with the two below, against ef15c4b3): D186 166.9 s wall and 1,589.5 CPU s (162.9 and 1,565.4 before), D187 141.0 s and 1,527.7 (142.1 and 1,508.2), peaks 1.57 and 1.31 GB, within the run-to-run spread of the shared host. Traced fits: D186 52,521 charts (62,354 with the old model, 51,001 plus 4,749 rejected trials without the prediction), transport 441.2 CPU s (497.5); D187 55,321 charts (72,759 with the old model, 60,346 plus 4,119 rejected without it), transport 467.8 CPU s. The 13% more predicates of the old model are gone: the L0 family of D186 takes 26,996 charts instead of 36,470 (26,008 without the prediction). No rejected trial and no retry; the coefficients agree with the sealed 50e62768 references to 31.6 (D186) and 32.3 (D187) digits, as before (20 requested).
- Aim only the high-order tail of a predicted step's defect at `2^-32` of its budget, and the stored recurrence's discrepancy and rounding at a quarter (`ode::recurrence::ROUNDING_MARGIN_LOG2`). Those shrink only linearly with the step and leave the transported values at the working precision whatever the step; aimed at `2^-32` too, they asked for steps below the certificate's rounding floor whenever the tolerance is less than `2^32` units of the working precision (guards below about 18 digits), and the steps collapsed: on the review's pole fixture `y' = 10/(2 - x) y` at 20 digits and order 80, 2,623 charts at guard 12 and 35 at guard 18 instead of 11, and the coupled system hit the step limit at guard 12.
  - The tail's aim stays at `2^-32`, chosen by measurement (`ode::chart_bench`, 11 heavy D186 and D187 transports at order 189 and 415 bits, `RUSTFLOW_PREDICTION_MARGIN` now setting the tail's aim, with the value scale above and the floor below): 288 charts at `2^-8`, 292 at `2^-16`, 303 at `2^-32` and 316 at `2^-48`, none rejected, against 362 charts and 260 rejected trials without the prediction; worst agreement with a replay aimed at `2^-150` 36.5, 38.7, 43.4 and 47.9 digits. `2^-16` would save 4% of the charts for 4.7 digits, and with the whole bound at a quarter the D187 fit took 30 retries instead of 16. The `2^-150` replay itself now takes 447 charts; with both parts aimed there it took 32,922.
- Scale the budget that the certificate's step prediction aims at by the endpoint value along the step (`Certificate::predicted_radius`), the value the trials scale their budgets by. Before, it took the lower estimate `|y_i(0)| - Σ_{k >= 1} |P_k| r^k`, which drops to one as soon as a solution grows across the step, so the predicted steps of growing solutions shrank far below the tail proposal: on the review's integer-residual fixtures at 20 digits and order 80, the stiff pole `y' = 300/(2 - x) y` took 1,300 charts at guard 40 instead of 188 without the prediction, and a coupled stiff three-component system 2,509 at guard 40 and 3,726 at guard 60 instead of 136 and 250.
  - Form: `SeriesSystem::certified_step_radius` passes the chart's Taylor coefficients and the proposed step. The prediction sums `Σ_k P_{k,i} u^k r^k`, `u = step / (|step.re| + |step.im|)`, by Horner's rule on `f64` parts with an `i64` exponent (`ScaledComplex`, `scaled_series`), and takes its larger part, less the allowance `4 (N + 1) 2^-53 Σ_k |P_k| r^k` of the sum, as the value; where the lower estimate is larger, or the allowance leaves nothing, the lower estimate stands. It remains a proposal: the trials measure their budgets with the endpoint values at the working precision, every check decides as before, and a rejected trial is halved as before.
  - Tests: `ode::recurrence::tests::complex_scaled_series_match_high_precision_sums` (400 sums of up to 120 complex terms with exponents up to `2^±10^5`, zeros and cancelling neighbours, each part within the allowance of a 256-bit sum); `predicted_radius_is_where_the_certificate_stops_certifying` predicts along each of its four directions and checks that a tolerance below the stored recurrence's rounding leaves the proposal alone.
- Replays choose between a modular attempt and the exact replay per family as well as per target set. This changes which path a replay takes, never its result: an accepted modular replay is proven equal to the exact one, and a declined or skipped one replays exactly.
  - The estimate a declined modular attempt records (`ReplayCost::estimate`) now includes the seconds it spent bounding the rows, which every attempt pays before admission can decline it. Before, it counted only the planned proof work at 12 ns a unit. `ADMIT_SHARE` (0.8) and `MEASURED_SHARE` (2.0) are unchanged.
  - Until a set has a modular measurement of its own, only one replay of its whole family at a time makes a modular attempt (`ReplayCost::claim`, `FamilyCost::probing`). The others replay exactly and report `modular skipped (another replay of the family is measuring it)`. An unmeasured attempt declined at an estimate above `ADMIT_SHARE` of its set's exact replay marks the family (`FamilyCost::declined`): its sets without measurements of their own then replay exactly, until a modular replay of the family is measured. Which replay of a family makes the attempt depends on timing; the results do not, because both paths give the same rows.
  - The replay admission gate estimates a replay that would be deferred to its family's attempt as the exact replay it then makes (`ReplayCost::peek`), and a replay admitted for an exact working set replays exactly. `REPLAY_BYTES` (768 MiB) and the working-set estimates of 640 and 384 bytes per unit are unchanged.
  - Tests: `symbolic_dag::tests::bounding_time_counts_toward_a_declined_attempt` and `unmeasured_modular_attempts_are_single_flight_per_family` (a claim defers the other replays of the family, a dear declined attempt marks the family and a cheap one does not, and a measured modular replay clears the mark).
  - Production fits (16 workers, cold, Socket 1 of the shared host, this entry and the univariate kernel above together, against 684e0e1e): D186 221.9 instead of 224.9 s wall and 1878.9 instead of 2145.7 CPU seconds; D187 168.5 instead of 193.7 s and 1816.8 instead of 2090.9 CPU seconds. Coefficients, comparison errors, working bits, verified digits, samples, refinements and status are identical. Profiled fits: replay phases 341 to 88 s (D186) and 288 to 68 s (D187); idle at the admission gate 224 to 19 core-seconds (D186) and 0 to 0 (D187); D186 `part0` modular attempts 16 to 0.
  - Memory (allocation-tagged fits): replay heap summed over workers peaks at 265 instead of 429 MB (D186) and 167 instead of 513 MB (D187). The process peak rose, from 1.40 to 1.73 GB on D186 and from 1.76 to 2.03 GB on D187, with the replays holding 20 and 21 MB at the tagged peak: shorter replays let more Frobenius phases overlap (`frob.stream.infinity` 164 to 341 MB at its peak on D186, `frob.full.infinity_regenerate` 416 to 659 MB on D187).
- Exact replays whose specialized coefficients depend on at most one variable run in a univariate kernel (`native::graph_replay::univariate`) instead of generic rational-function arithmetic, on coefficients parsed once per snapshot (`graph_replay::cache`). The heavy D186 `part0` replays, whose modular proofs are declined (bounds of degree 15 and 66,000 to 83,000 bits against a true degree 2 and 3,700 to 4,700 bits), spend their time here.
  - Form and proof: a value is `num / (scale * prod b^k)` over a table of primitive irreducible bases with positive leading coefficients, the factors of Symbolica's complete univariate factorization of the coefficient denominators. With no base dividing `num` and `scale` coprime to the content of `num`, the form is unique (proof in the module documentation, from unique factorization in `Z[x]` and Gauss's lemma), so a row entry reduced to it is the exact sum whatever the order of its products, and its expression is Symbolica's canonical factorized form of the same function: the rows are the same expressions as the generic exact rows. Every base division is an exact division over `Z`; the residue filter modulo 4294967291 in front of it is one-sided (a nonzero remainder proves that a base does not divide; division is concluded only from an exact quotient), and every denominator factorization is checked by multiplying it back. Nothing is accepted from residues.
  - Fallbacks: a fiber whose coefficients mention a second variable or another regulator, a term that is not a polynomial fraction, or a factorization that does not multiply back replays through the generic rows as before. Modular replays and their proofs are unchanged; the exact replay after a declined modular attempt uses the kernel on its dense one-variable coefficients.
  - Coefficients: the graph of a snapshot parses its coefficients once into reduced fractions in the regulator and one variable (`ReplayCache` on the immutable `RawDag`: shared by the samples of one run, never across runs), and each fiber specializes them by homogenization. A replay specializes and factors only the denominators first, each distinct primitive denominator once; backward rows make a coefficient's value at the first edge that reads it and release it after the last, forward rows make all values first, in parallel.
  - Layouts: replays of the same target sets share one compact layout (`ReplayCache::shape`) while any of them holds it, built once under a per-set lock. The layout is a deterministic function of the graph and the targets, so sharing does not depend on which replay built it.
  - Integer paths: a factor with scale 1 allocates nothing, the least common scale starts from the widest scale and takes an lcm only for a scale that does not divide it, and the content gcd starts from the narrowest coefficient. Each gives the same integers as before.
  - Tests: `graph_replay::tests::univariate_rows_with_repeated_and_fiber_factored_bases_match_the_expander`, `univariate_and_generic_rows_agree_with_helpers` and `rows_that_cancel_to_zero_in_one_variable_are_empty` compare the kernel with the generic rows; `lazy_backward_rows_make_each_coefficient_once`, `a_shared_cache_serves_concurrent_fibers_like_a_cache_of_their_own` (six concurrent replays, three fibers in both directions, in three start orders, against a cache of their own) and `replays_of_one_set_share_their_layout_while_held` cover the cache; `univariate::tests::the_filter_never_rejects_a_multiple_and_quotients_are_exact` and `sums_of_products_equal_the_generic_arithmetic` cover the arithmetic.
  - Speed (callgrind, D186 `part0` request 1 replayed by the test bench `graph_replay::bench` on one core): rows 42.9 G to 10.3 G instructions (4.2 times; the integer paths alone 11.7 G to 10.3 G); specialization, conversion and rows 345.5 to 121.9 s under valgrind (2.8 times).
  - Memory: a D186 `part0` replay holds 36 MB of heap at its peak, against 25 to 38 MB of values, 24 MB of rows and 12 MB of layout per replay before; D187 `part0` holds 10.8 MB.
- Keep the Moser normalization of a system of rational functions on fractions from one balance to the next (`normalize::fuchsian_on_fractions`): the diagonal shearing test, every candidate balance and the accepted ones change basis on the entries' fractions (`T^-1 (A T - dT/dx)`, as `algebra::rational_change_basis` computed it), the transformation's products stay fractions, and the system and its transformation are written as atoms once, at the end, where each change of basis wrote and the next step read back its whole matrix.
  - Exactness: the values are the same exact rational functions, each step's decisions (the shearing's orders and potentials, leading and subleading coefficients, ranks, Jordan chains, projectors, balances and candidate scores) read the same values, and every atom written is the normalized atom of its value, which depends only on the value; so the Fuchsian system and its transformation are the same atoms. A system with another symbol keeps the atom loop; a balance outside the fractions or a singular change of basis, which cannot occur, would restart on the atom loop and give its result or error.
  - Tests (`normalize::fraction_tests`): the 43 rational systems of the whole-normalization test (Jordan-chain subsets, refined projectors, the integration tests' cubic pole and chain mixing, an irregular singularity rejected with the same error) now run on fractions throughout and still equal the original normalization's atoms; a balance budget one short of the cubic pole's gives the original's error and the exact budget its result; a system with a symbolic coefficient takes the atom loop and equals the original.
  - Speed (one D187 coordinate on one core, side by side with the previous binary, transport 25.2 and 26.4 s): exact normalization 6.12 to 3.57 s; the sample is identical.
  - Measured (16-worker production fits with the profiling build, cold caches, against baecb477): exact normalization 27.5 to 20.4 CPU s on D186 and 78.9 to 49.6 on D187, and its live bytes summed over the workers peak at 0.088 and 0.083 GB (0.082 and 0.118); the Frobenius, boundary, endpoint and differential-equation phases together 411 to 399 (D186) and 550 to 502 (D187). The fitted coefficients are identical to the previous fit's on both graphs.
- Plan a recursive boundary whose planning prefix cannot certify its region plan from a retained stream of the complete infinity basis (`recursive::RecursiveBoundary::plan_retained`). Such a plan has candidates that read orders beyond any prefix, typically the constraint rows of a column class absent from every region of some component, which read every order of that column. It used to build the complete basis in full, plan on it, release it while the recursive children ran, build it in full again for the match and keep it through the flow's transport. It is now streamed with the retention of its region powers (the `boundary::region_retention` the retained match already uses), planned from what the stream kept, and released before the children run; after them the basis streams again with its values at the outer start and the nearer-match candidates, and is matched as a retained basis, as a plan the prefix certifies always was.
  - Exactness: a retained basis plans as the complete one would, or a read outside the retention fails (`boundary::retention_tests`), and the planning stream's coefficients are those of the full basis the old path built (the same `evaluate_with_fixed_sums` recurrence at the same precision and order); so the plan, the recursive region data and the constants are the same, and the match checks the planned orders against its retained basis as before. A declined stream or a missed read builds the complete basis and plans on it as before. The planning stream keeps no point values and builds no transport set-up (`frobenius::stream::RetainedReads::Plan`), which the children would otherwise hold. The transport then starts from the digest's sums of the same coefficients at the outer start and the candidates, as every retained match does, instead of the full basis' evaluation: the same values within the digest's bound.
  - Tests (`recursive::planning_tests`): the sunset at planning orders 8, 0, 1 and 2 gives the complete-basis values bit for bit; at order 0 the prefix cannot certify one boundary's plan, which is planned from a retained stream without a missed read; a retention without any order of a column that shares its exponent class with another makes that plan miss a read, and the complete basis plans instead, with the same values. The counter of prefix-certified plans now counts both match paths (it counted only the full-basis one).
  - Measured (16-worker production fits with the profiling build, cold caches, against 054a64e7, together with d28f7a99's normalization): the last 32 full infinity regenerations of each graph (2.7 CPU s on D186, 8.8 on D187) and their full-basis matches are gone; the streams that replace them add 4.0 and 9.8 CPU s to the streamed infinity bases, and the plan read from the planning stream is counted with the basis completion (D187 plan 26.2 to 22.8, completion 0.9 to 5.0 CPU s), so the CPU is about the same. The recurrence-plus-matching live bytes summed over the workers peak at 0.179 GB on D186 (0.294) and 0.244 GB on D187 (0.615, of which the regenerations 0.464), and the fits' memory at 1.44 GB (1.63) and 1.78 GB (1.97). The fitted coefficients are identical to the previous fit's on both graphs and agree with the sealed references to 31.6 and 32.3 digits (20 requested).
- Normalize Fuchsian systems with fewer conversions between atoms and fractions (`normalize`): when every entry is a rational function of the system's variable with rational coefficients, the leading and subleading Laurent coefficients of the Moser reduction are read from the entries' normalized fractions (exact long division of numerator by denominator at zero) instead of from atom series, each iteration reads the entries once for both, and the inverses of its Jordan-chain and mixing matrices are taken on fractions instead of on normalized atoms. `Fractions::write` writes a constant as its number, which `together` and `cancel` leave unchanged.
  - Exactness: every value is the same exact rational function or number, and every atom the normalization keeps is the normalized atom of that value, which depends only on the value (see `algebra::fractions`); so the Fuchsian system, its transformation and every decision (orders, ranks, chains, projectors) are the same. A system with another symbol, a non-rational coefficient or a nonzero atom that is the zero function keeps the atom path; a matrix the fractions find singular takes the atom inverse and its error.
  - Tests (`normalize::fraction_tests`): Laurent coefficients at six orders around the valuation of 300 random rational functions equal the atom series' coefficients, printed form included; the leading matrices and orders of 60 gauge-transformed systems equal those of the original code; inverses of 120 number and rational-function matrices equal `algebra::inverse`'s, and singular ones give its error; constants write their number; and the whole normalization equals the original one, kept verbatim for the test, on 40 gauge-transformed systems (Jordan-chain subsets for up to five unknowns, the refined projector for twelve), on the integration tests' cubic pole and chain-mixing systems, and on an irregular singularity it rejects with the same error.
  - Speed (one D187 coordinate on one core, side by side with the previous binary, transport 24.7 s in both): exact normalization 6.79 to 4.42 s over 486 systems, most of it the one 54-unknown system that takes 14 refined-projector balances; the sample is the same in all printed digits (about 80).
  - Measured (16-worker production fits with the profiling build, cold caches, against 054a64e7, together with the next change): exact normalization 34.5 to 27.5 CPU s on D186 and 119.3 to 78.9 on D187; its live bytes summed over the workers peak at 0.082 and 0.118 GB (0.093 and 0.095 before; the sum depends on how many workers normalize at once). The fitted coefficients are identical to the previous fit's on both graphs.
- Stream Frobenius bases at real coordinates in `(0, 1]` as at every other point (`engine::streamed_bases`): the infinity basis of a retained boundary match, its nearer-match candidates, the check points and the physical endpoint basis no longer fall back to the full basis when a point they read is real and inside the unit disk. The fallback existed because `FrobeniusBasis::evaluate` takes its real Horner form there (`frobenius::evaluate::real_column`), which a stream, consuming orders from the lowest, cannot reproduce bit for bit; the streams' fixed-width sums already differ from `evaluate`'s bits at every other point.
  - Form and bound: the digest sums the power form at a real point as at a complex one (point values within `2^(e - q + 4 + 2 bitlen(T))` of the exact sum of the same coefficients, `e` the largest term; the MPFR digest within its own rounding); the Horner values are within the same bound of the same exact sum, so the two agree to the working precision without being the same bits. The source-defect check streams its parts at the real point as at a complex one.
  - Readers: the retained match, the outer start and candidate checks, the check-point comparisons and the ordinary endpoint match, which already read the streams' sums at complex points; none of them tests a value for an exact zero. The bases these streams replace were `evaluate_with_fixed_sums` bases (the infinity regeneration and the ordinary endpoint), so the coefficients are the same; only the point sums change from the Horner form to the digest's. The ordinary endpoint's projection reads the stream's lowest orders, the same coefficients as before; the other flows' projection, the strict endpoint evaluation and the FT evaluator keep `PreparedFrobenius::evaluate`. An exponent that does not lift, a transformation that fails to evaluate or coefficients the full basis would reject still keep the full basis.
  - Tests (`frobenius::stream::tests`, `engine::streamed_bases::tests`, `recursive::retained_infinity_bases_stream_on_the_real_axis`): streamed point values at `1/3`, `1/2` and `1` (split at a cut and whole), with the fixed-width and the MPFR digest sums, and the full basis' Horner values are each within the bound above of sums 256 bits wider, on fixtures whose full basis takes the Horner form; the streamed source defect at a real point agrees with the full basis' as at a complex one, and so do the endpoint deficit decisions away from the rounding level; a Euclidean sunset, whose flow starts on the real axis, now matches on a retained basis (it fails with the old fallback restored) and its values agree with the full basis' to 40 digits (20 requested).
  - Effect (one D187 coordinate on one core, side by side with the previous binary): full infinity regenerations 31 to 2 and full endpoint bases 25 to 0, their 25 real-coordinate bases now streamed (infinity streams 187 to 212, endpoint streams 419 to 444, check streams 21 to 25); the Frobenius CPU is the same within the noise of the shared host, and the sample is the same in all printed digits (about 80).
  - Measured (16-worker production fits with the profiling build, cold caches, against 3c5853f6): full infinity regenerations 461 to 32 on D186 and 521 to 32 on D187 (the 32 left belong to a boundary its planning prefix cannot plan, two per sample), 6.3 to 2.7 and 12.2 to 8.8 CPU s, the full-basis matches after them 4.5 to 0.1 and 4.1 to 0.3 CPU s, and D186's 365 full endpoint bases (1.8 CPU s) gone; the Frobenius, boundary, endpoint and differential-equation phases together 432 to 416 (D186) and 601 to 568 (D187), within which single phases move by several CPU s with the shared host's load. The recurrence-plus-matching live bytes summed over the workers peak at 0.294 GB on D186 and 0.615 GB on D187 (0.245 and 0.509 at 9757d94a; the D187 peak is the remaining regenerations, 0.464 GB, and depends on how many workers' coincide). The fitted coefficients agree with the sealed references to 31.6 and 32.3 digits.
- Solve the resonant orders of the real Frobenius recurrence in fixed-width arithmetic (`frobenius::recurrence::real_recurrence::resonant`): where the fixed-width recurrence met an order `k` at which `lambda + k` is an eigenvalue of the residue, it converted the right-hand sides to MPFR values, solved with `solve_any` and converted the solution back; it now runs the same elimination on the fixed-width values.
  - Form: the same system as `resonant_next` (blocks `(lambda + k) I - R` coupled through the logarithms by `l + 1`, with as many extra logarithms as it takes to become consistent), the same Gauss-Jordan elimination as `solve_any` on a non-strict domain: in each column the pivot is the last row of largest magnitude, a column whose largest remaining magnitude is below `10^(-p / 4)` has no pivot, the system is inconsistent when a row left without a pivot has a right-hand side above `10^(-p / 4)`, and unknowns without a pivot are zero. Magnitudes and the tolerance are compared exactly in both, so the same values give the same decisions. Every update `a - f b` sums its two terms exactly and rounds once to `p` bits, where the MPFR kernel's `mul_sub` rounds the product and then the difference; the pivot row is multiplied by the reciprocal of its pivot rounded to `p` bits where the MPFR solver divides, one more rounding per entry. Values that leave `MAX_OPERAND_EXPONENT` restart the evaluation on the MPFR recurrence, as every other order does. A strict domain never sums in fixed width, and keeps the MPFR solver.
  - Effect on values: the solution differs from the MPFR solver's by rounding at `p` bits, amplified by the system's conditioning as in the MPFR solver; the pivot and consistency decisions are the same unless a magnitude lies within rounding of the tolerance, where the MPFR solver's own decision depends on the order of its roundings.
  - Tests (`frobenius::recurrence::real_recurrence::tests`): on 400 random real systems of sizes 2 to 10 (regular, with columns that are exact combinations of earlier ones, with ties of magnitude, consistent and inconsistent right-hand sides, values spread over `2^±10`), the fixed-width elimination makes the same consistency decision as `solve_any` and its solution is within `10^-60` of the MPFR one, relative to the largest unknown (a singular system has many solutions: agreement means the same pivots, with the unknowns without one zero); the real bases with resonant orders, solved either way, are within the same bound of a wider reference, and the fixtures take the fixed-width resonant solve.
  - Speed (one D186 coordinate on one core, side by side with the previous binary, transport 30.9 and 28.9 s): streamed endpoint bases 4.39 to 3.76 s, infinity bases 3.20 to 2.47 s, check bases 1.87 to 1.49 s, ordinary infinity prefix 1.76 to 0.99 s and other full bases 3.07 to 2.13 s; the sample is the same in all printed digits (about 80).
  - Measured (16-worker production fits of D186 and D187 with the profiling build, cold caches, against 9757d94a): D186 ordinary infinity prefixes 24.1 to 13.4 CPU s, other full bases 40.9 to 28.7, streamed infinity bases 45.3 to 35.0, endpoint bases 57.1 to 48.2, check bases 27.3 to 20.9, and the Frobenius, boundary, endpoint and differential-equation phases together 487 to 432; D187 22.7 to 14.1, 57.7 to 40.6, 45.8 to 38.6, 83.0 to 73.5, 35.2 to 28.4, together 645 to 601. The fitted coefficients agree with the sealed 50e62768 references to 31.6 (D186) and 32.3 (D187) digits (20 requested).
- Sum the streamed digest's point values and source-defect parts of real orders in fixed-width registers (`frobenius::stream::fixed`, on `numeric::fixed`): the real recurrence hands each order to its sink in fixed-width form (`BasisSink::real_order`, `RealRows`) instead of as MPFR values, and a digest request at precision `q` (`M = ceil(q / 64)` limbs, at least the basis width) sums it in `Acc` registers of `M + 2` limbs.
  - Form: a point request adds `t v` per component (`t = z^(lambda + k) log(z)^l`, the MPFR term power at `q` bits, `v` the real coefficient), two real products; a defect request adds `f a` and `f b` to its solution and `theta` sums with `b = round((lambda + k) a + (l + 1) a_{l+1})` (one rounding of two exact products at `q` bits), and `s |a|`, `s |b|` to its majorants (`s = r^k lr^l`), multiplied by the column's weight once when read. Every register is rounded once, to nearest at `q` bits, when read. The prefix and the retained coefficients are the same values as before, converted exactly; a defect's highest orders are kept in fixed-width form and converted when the check reads them.
  - Error bound: each sum of `T` products is within `(1 + (1 + u)(M + 1) T 2^-62) u Σ |t|₁ |v|` of the exact one (`u = 2^-q`), at most `2u Σ |t|₁ |v|`, where the MPFR registers, which round every product and partial sum, have about `(T + 1) u Σ |t|₁ |v|`. The majorants are the same quantity within a few units of `q` bits, relative; they only scale the rounding noise the defect check allows, whose meaning is unchanged.
  - Zeros and readers: a sum that no nonzero product reaches is an exact zero, as before; a sum that cancels exactly is an exact zero here where MPFR can leave a rounding residue, and the reverse needs MPFR's rounding to cancel a nonzero sum. The readers are those of the streamed bases (the matching's solves and comparisons and the source-defect check), which already read fixed-width coefficients. Orders of the MPFR recurrence (complex samples, restarts) are summed in the MPFR registers with the same bits as before.
  - Fallback, term by term: a term whose scalars have no exact `M`-limb form inside `MAX_OPERAND_EXPONENT` (a complex `lambda + k`, an infinite majorant scale), whose `b` would leave that range, or that would take a register past `MAX_SUM_WORK` products, goes to the request's MPFR registers from the converted coefficients, and a read adds both parts; a request narrower than the basis, outside 2 to 16 limbs, or a defect column with a nonfinite weight takes the MPFR registers for every term.
  - Tests (`frobenius::stream::fixed::tests`, `frobenius::stream::tests`, `engine::streamed_bases::tests`): the point and defect registers against exact sums at 65 to 1024 bits (2 to 16 limbs, requests wider than the basis, exponents spread over `2^±200`) are within the bound above, `theta` and its majorant within it plus the propagated error of each rounded `b`; exact cancellations and unreached components are exact zeros; every declined term leaves the registers untouched; streamed point values below and from a cut, at the basis precision and 64 and 96 bits above it, on the stepped and reuse fixtures, are within `2^(e - q + 4 + 2 bitlen(T))` of sums 256 bits wider over the same coefficients (`e` the largest term), and the MPFR digest, run by a test switch, still gives the full basis's bits; the defect checks agree as before; four threads sum the same bits.
  - Speed (one D186 coordinate on one core, side by side with the previous binary, transport 36.2 s in both): streamed infinity bases 9.1 to 4.0 s, endpoint bases 10.0 to 5.7 s, check bases 3.5 to 2.7 s; the sample agrees to 89 digits or more.
  - Measured (16-worker production fits of D186 and D187 with the profiling build, cold caches, against the real recurrence 8a46be62): D186 streamed endpoint bases 94.7 to 57.1 CPU s, infinity bases 86.3 to 45.3, check bases 33.2 to 27.3, and the Frobenius, boundary, endpoint and differential-equation phases together 557 to 487; D187 83.0 against 122.3, 45.8 against 88.6, 35.2 against 43.0, together 645 against 733. The recurrence-plus-matching live bytes summed over the workers peak at 0.245 GB on D186 (0.325 before the real recurrence) and 0.509 GB on D187 (0.651), of which the infinity regenerations 0.362 GB. The fitted coefficients agree with the sealed 50e62768 references to 31.6 (D186) and 32.3 (D187) digits (20 requested).
- Run the numerical Frobenius recurrence of a real sample in fixed-width arithmetic (`frobenius::real_recurrence`, on `numeric::fixed`) for the domains with fixed-width sums: the streamed infinity, check and endpoint bases are generated without allocating or rounding per operation.
  - Form: at a real `epsilon` sample every coefficient of the recurrence is real (the polynomial rows, the residue, the exponents, the leading vectors and the basis transformation; 4,052,488 real row orders and no complex one in the D186 and D187 fits), and the MPFR recurrence carried exactly zero imaginary parts through every operation. The coefficients are held as `Real<L>` at the working width (`L = ceil(p / 64)`, 2 to 16 limbs) and every value is one sum of exact products rounded once (`Acc`): the right-hand side of a row, log and order together with the triangular solve's `-(l + 1) next`, off-block and unit-lower forward terms of `(lambda + k) I - R` (factored per diagonal block with MPFR's partial pivoting); the back substitution; the quotient by the rounded reciprocal of the pivot; and each transformed entry over all the normal orders that reach it.
  - Error bound: each sum of `T` stored products is within `(1 + (1 + u)(L + 1) T 2^-62) u Σ |a| |b|` of the exact one, at most `2u Σ |a| |b|` within `MAX_SUM_WORK`; the quotient `round(t · round(1 / U_rr))` of a rounded numerator is within `(2 + u + (1 + u)^2 (L + 1) 2^-62) u |t / U_rr|`, at most `3u |t / U_rr|`, of `t / U_rr` (the product goes through the sum of one term; an earlier statement of `(2 + u) u` left its truncation out, and no code reads the bound). The MPFR recurrence rounds every product and partial sum (about `(T + 1) u Σ |a| |b|`) and every division (`u |t / U_rr|`), so the coefficients have error bounds of the same form and size, and they differ from the MPFR ones in the last bits.
  - Decisions and zeros: the resonance test, the MPFR solve of a resonant order (from the rounded right-hand side), the pivots and the dropping of a trailing logarithm row (every entry below the domain's tolerance, compared exactly) are those of the MPFR recurrence. A coefficient that no term reaches stays an exact zero; a cancelling sum of nonzero products can be an exact zero in one recurrence and a nonzero below the rounding in the other, so the recurrence serves only `evaluate_with_fixed_sums` and the streamed bases, whose readers judge coefficients against tolerances. `evaluate` and `evaluate_endpoint` keep the MPFR recurrence and give the same bits.
  - Fallback: a complex or nonconvertible input, a width outside 2 to 16 limbs, an exponent beyond `MAX_OPERAND_EXPONENT` or a sum beyond `MAX_SUM_WORK` runs the MPFR recurrence before the sink has seen anything; a solved value outside the exponent range restarts the sink (`BasisSink::restart`, which the streamed digest implements) on the MPFR recurrence.
  - Tests (`frobenius::real_recurrence::tests`): on the stepped and reuse fixtures at 30, 40 and 100 digits and orders 6 to 40, every coefficient of order `k` of the fixed and of the MPFR basis is within `2^(13 - p + bitlen(k + 1))` of a reference 256 bits wider, relative to the largest reference coefficient of its column through order `k`; structural zeros stay exact and imaginary parts zero; complex samples and the MPFR-sum domains never run it (same bits as with it disabled); a value forced out of range restarts the digest and the full basis onto the MPFR bits; four threads compute the same bits; the block solve agrees with the MPFR block solve to `10^-85` at 300 bits; exact magnitude comparisons and integer conversion.
  - Measured (16-worker production fits of D186 and D187 with the profiling build, cold caches, against 684e0e1e): D186 streamed endpoint bases 141.6 to 94.7 CPU s, infinity bases 117.0 to 86.3, check bases 60.5 to 33.2, infinity regenerations 11.3 to 6.4, and the Frobenius, boundary, endpoint and differential-equation phases together 665 to 557; D187 122.3 against 174.7, 88.6 against 114.6, 43.0 against 72.2, 13.8 against 21.5, together 733 against 826. The fitted coefficients agree with the previous fits to 77.5 (D186) and 47.3 (D187) digits and with the sealed 50e62768 references to 31.6 and 32.3 digits (20 requested).
- Aim each predicted first step at `2^-32` of every row's budget instead of a quarter (`ode::recurrence::PREDICTION_MARGIN_LOG2`): a chart accepted near its budget leaves as much error in the transported values, where a halved rejected trial used to leave almost none, and the endpoint matching after the transport cancels divergent combinations of those values far below the check tolerance. At a quarter, the D187 production fit (16 workers) took 30 auxiliary-mass retries instead of 16 and 4551 instead of 3039 CPU seconds.
  - The acceptance checks, their tolerances and the prediction model are unchanged; only the fraction the model is compared with moves. Each factor `2^-16` shortens a step by `2^(-16/N)` at order `N`.
  - Tests: `ode::recurrence::tests::predicted_radius_is_where_the_certificate_stops_certifying` now checks that `certify` accepts the predicted step at the full tolerance and at `2^-32` of it, and rejects four times the step at `2^-32` of it, in four directions at orders 12 and 40.
  - Accuracy (`ode::chart_bench`, 11 heavy transports at order 189 and 415 bits, endpoint values against a replay at `2^-150`, `RUSTFLOW_PREDICTION_MARGIN`; 7 transports, the other 4 exhaust the step budget at `2^-150`): worst agreement 60.7 digits at a quarter, 64.1 with the old proposals, 64.5 at `2^-16`, 69.7 at `2^-32`; at `2^-32` every transport but one (70.6 against 98.1 digits, where every old chart was a halved trial) ends at least as accurately as with the old proposals. Charts 286 at a quarter, 305 at `2^-32`, 362 with the old proposals (and their 260 rejected trials); still no rejected trial.
- Sum the Taylor values (`evaluate_taylor`) and the point-defect derivatives of each trial in fixed-width arithmetic: the endpoint and midpoint defects take 1.7 times less and the Taylor tail check 1.8 times less in the heavy D186 and D187 families, with the same steps and trials.
  - Form (`ode::fixed_taylor`): coefficients and point held exactly in the fixed form; each Horner step `s <- s h + c` (`s h + k c` for the derivative, with the exact integer `k`) sums its three real products per part in one register and rounds once to nearest at the working precision, where the MPFR kernel rounds the product and then the sum. Its error is at most `(L + 1) 3 ulp + u |s'|` per part, and the sum is within `2 (N + 1) u Σ |c_k|₁ |h|₁^k` of the exact one. These values are point estimates whose rounding the conditioning check measures, as before; no bound reads them. The transported values now differ from the kernel's in their last bits.
  - Fallback: a width outside 2 to 16 limbs, a coefficient or point wider than the working limbs, a nonfinite value, an exponent outside the fixed kernel's guard or a result outside MPFR's exponent range uses the MPFR kernel unchanged (a short row still panics, as in the kernel loop).
  - Tests (`ode::taylor_fixed_tests`): values and derivatives at 80 to 1024 bits (2 to 16 limbs, full and partial top limbs), degrees 0 to 189, coefficients spread over `2^±3400`, real and complex, against exact dyadic sums: every error is within the bound (largest `2^4.75 u Σ |c_k|₁ |h|₁^k`), and the mean log2 error relative to `u Σ |c_k|₁ |h|₁^k` is -23.35 against the kernel's -22.99 over 1274 sums; every fallback returns the kernel's values bit for bit.
  - Speed (`ode::chart_bench`, 11 heavy transports at order 189 and 415 bits, with and without `RUSTFLOW_MPFR_HORNER=1` side by side on one core each of the shared host): point defects 3.5 to 2.0 s and Taylor tail 0.9 to 0.5 s over 286 charts; every chart takes the same step and trials, and the endpoint values agree to 70.3 digits or more (20 requested).
- Evaluate the conditioning check in fixed-width midpoint-radius balls (`numeric::fixed_ball::horner`): the check costs 7 times less and its chart 5 times less in the heavy D186 and D187 families, with the same checked digits up to the rounding of the enclosures.
  - Form: `ConditioningChart::new` holds every stored coefficient exactly in the fixed form with the radius `|x| 2^-min(p, q)` of its one-unit perturbation (`q` the precision of the stored part, `|x|` bounded above by a `Mag`), the same set `perturbation_real` encloses; the step is perturbed the same way. The MPFR ball polynomials are built, exactly from the fixed form, only when the fixed evaluation declines.
  - Bound per Horner step `s <- s z + a` (all three balls): the real part of `(s.c + δ)(z.c + ε) + x - (s.c z.c + a.c)` is at most `s.r_re (|z.re| + z.r_re) + s.r_im (|z.im| + z.r_im) + |s.re| z.r_re + |s.im| z.r_im + a.r_re` (the imaginary part swaps the parts of `z` in the first two terms and the radii of `z` in the next two), and each part of `s.c z.c + a.c` is summed from three real products in one register and rounded once, adding `(L + 1) 3 ulp + u |c'|`. Every term rounds up. The enclosure is converted to a `ComplexBall` at the working precision for `check_balls`, unchanged.
  - Fallback: a width outside 2 to 16 limbs, a stored part or step wider than the working limbs, a nonfinite value, an exponent outside the fixed kernel's guard, or a check at another precision than the chart's evaluates the MPFR balls as before.
  - Tests (`ode::conditioning::fixed_tests`): the fixed balls contain the exact dyadic value at the stored centers and at random corners of every perturbation box at 80 to 1024 bits (2 to 16 limbs, full and partial top limbs), degrees 0 to 189, coefficients spread over `2^±3400`, real and complex polynomials and steps, and for `(1 - z)^d w` (`d` up to 60) next to its root at scales `2^±3000`; their radii are 0.35 to 2 times the MPFR balls' (twice where a step is exact, which the fixed step still charges `u |c'|`); on degree-189 charts at 128 to 1024 bits, 421 of 450 checks report the same digits or precision demand and the rest are one digit (the fixed one higher) or one bit apart; every fallback rebuilds the MPFR balls bit for bit. `exact_dyadic_balls_preserve_conditioning_within_one_ulp_of_the_budget` pins the MPFR perturbation balls and now forces them.
  - Speed (`ode::chart_bench`, 11 heavy transports at order 189 and 415 bits, with and without `RUSTFLOW_MPFR_CONDITIONING=1` side by side on one core each of the shared host): conditioning check 5.2 to 0.7 s, conditioning chart 1.4 to 0.3 s over 286 charts; every chart takes the same step and trials, and the endpoint values are bit for bit the same.
- Start each predicted chart at the step its recurrence certificate predicts to pass, instead of at the retained tail's proposal, which does not see the endpoint and whole-segment defects of coupled components: in the heavy D186 and D187 families every rejected trial disappears and a transport takes 1.5 times less CPU.
  - Prediction (`Certificate::predicted_radius`, through `SeriesSystem::certified_step_radius`): `Certificate::bounds` evaluated in `f64` logarithms, row by row (the retained products, the stored discrepancy, the generator's rounding and the high-order tail `r^N Σ |T_s| r^s`, over the better of the expanded and factored denominator lower bounds), compared with a quarter of each row's budget, `tolerance` times the larger of one and `|y_i(0)| - Σ_{k >= 1} |P_k| r^k`. The proposal is the largest radius up to the tail and pole proposals that passes, by bisection to 1/64 of a bit, or those proposals unchanged when the cap passes or nothing down to `2^-64` of it does. Like `bounds`, it measures a step by `|re| + |im|`: at order 189, measuring by the Euclidean length instead lets the tail grow by up to `2^94`. Series are summed by Horner's rule on `f64` significands with `i64` exponents. The prediction only chooses the first trial; every check (tail, endpoint and midpoint defects, whole-segment certificate or residual, conditioning) still decides, and a rejected trial is halved as before.
  - Tests: `ode::recurrence::tests::predicted_radius_is_where_the_certificate_stops_certifying` checks on the complex fixture (orders 12 and 40) that `certify` accepts a step of the predicted one-norm and rejects four times it in four directions, and that a cap the model passes comes back unchanged; `scaled_series_match_high_precision_sums` checks the Horner sums against 256-bit sums to `10^-9` of their logarithm for up to 200 terms with exponents up to `2^±10^6`, zeros and radii from `2^-10^4` to `2^2000`.
  - Speed (`ode::chart_bench`, `RUSTFLOW_CHART_ONLY=cert`, 11 heavy transports at order 189 and 415 bits, with and without `RUSTFLOW_SKIP_CERT_PROPOSAL=1` side by side on one core each of the shared host): charts 362 to 286, rejected trials 260 (173 endpoint, 87 whole-segment) to 0, transport CPU 40.8 to 26.9 s, of which the prediction 0.4 s. `RUSTFLOW_CHART_VALUES` writes each replay's endpoint values: the two proposals agree to 35.2 digits or more (20 requested); in the worst capture, the D187 35-master family, the last master is that sensitive to the step sequence alone (31.6 to 40.7 digits between the old proposal at orders 120 and 189 and the new one).
- Sum the recurrence certificate's high-order tail in fixed-width arithmetic too (`ode::recurrence::fixed`, `numeric::fixed_ball::BallSum`): with the fixed shift, the certificate costs 2.3 to 6.6 times less per chart in the heavy D186 and D187 families, and every chart is accepted or rejected as before.
  - Per chart, the fixed path translates every source row (denominator, factors, entries) once and sums each tail power `T_s = sum D_i (j + 1) P_{j+1} - sum A_i P_j` (`i + j - N = s`, the terms of `accumulate_tail`) in one `BallSum`: a fixed register per part for the center products and a one-norm radius `sum |delta|_1 (|b|_1 + |epsilon|_1) + |a|_1 |epsilon|_1` for the balls (the one-norm of a complex product is at most the product of the one-norms), rounded up. The certificate only reads `|T_s|_1`, so the sum yields an upper bound `(1 + 2^-52)(|re| + |im|) + register errors + radius` of the registers rounded at 64 bits (`|S'| <= (1 + 2^-64)|round(S')|`, register error `(L + 1) T ulp` with `T = 2` real products per part and term) and, for the width guard of complex charts, the lower bound `(1 - 2^-64)(|re| + |im|) - register errors - radius`, rounded down at 96 bits and clamped at zero. The stored `P_j` are exact; the weights `(j + 1) P_{j+1}` are balls of one register product rounded at all `64L` bits.
  - Fallback: any row the fixed form cannot hold leaves the whole chart to the MPFR balls (shifts as in the previous entry, ball tail as before). `RUSTFLOW_BALL_CERTIFICATE=1` (tests and `ode::chart_bench` only) forces it.
  - Tests: `numeric::fixed_ball::tests::ball_sums_bracket_every_sum_of_values_in_the_balls` checks the bounds against exact rationals at the center and random corners of every ball, at 2 to 16 limbs, for 1 to 700 terms, exponents spread over `2^±3000`, terms `2^4000` apart and exact cancellations; `integer_multiples_enclose_the_exact_product` checks the weights for multipliers up to `2^64 - 1`. `ode::recurrence::tests::fixed_tail_brackets_the_exact_rational_tail` translates the complex fixture's source exactly and checks that every certified tail power brackets the exact `|T_s|_1` (within `2^-40` relative) at orders 7 and 30, with and without a suffix of P; the fixed-against-ball bound ratio of the mixed-precision test is 1.0000000000000009.
  - Speed (`ode::chart_bench`, `RUSTFLOW_CHART_ONLY=cert`, order 189 at 415 bits, both variants of the same binary side by side on one core each of the shared host): certificate per chart 152.5 to 23.0 ms for the D186 35-master family, 82.2 to 25.2 ms for the D187 35-master family, 48.6 to 15.6 ms (24 masters), 43.7 to 15.2 ms (23 masters), 31.3 to 13.6 ms (54 masters), 30.5 to 8.2 ms (28 masters) and 24.5 to 9.5 ms (70 masters). All 362 charts of the 11 replayed transports take the same steps with the same trials.
- Translate the recurrence certificate's exact source rows to the chart center in fixed-width midpoint-radius arithmetic (`numeric::fixed_ball`), 4 to 6 times cheaper than the MPFR ball shift in the heavy D186 and D187 families, with the same downstream checks and the same accepted charts.
  - Form: a `Ball<L>` keeps the center in the fixed kernel's exact `L`-limb form and one radius per part as a `Mag`, an upper bound `m 2^e` with an `f64` significand in `[1, 2)` and an `i64` exponent. For nonnegative operands the nearest double of a sum or product is below the exact value by at most the spacing of doubles above it, so each `Mag` operation takes the next double up and returns an upper bound; an addend more than `2^1000` times smaller is replaced by a larger power of two. Magnitudes of stored values come from their top 53 significand bits plus one unit.
  - Bound per step `a <- a + b c` (the ball shift's triangular order, `c` the stored center held exactly): each part of `a.c + b.c c` is summed from three real products in one fixed register (`Acc::add_real` adds `a.c` as the product with one, bit for bit) and rounded once at the working precision. The new radius of the real part is `a.r_re + b.r_re |c_re| + b.r_im |c_im| + 3 (L + 1) ulp + u |center_re|` (the imaginary part swaps `|c_re|` and `|c_im|`): the propagated input radii, the register error of the module's bound (`ulp` from `Acc::ulp_exponent`), and the nearest rounding, which is at most `u` times the rounded value. Every term rounds up. The result is converted to a `ComplexBall` with center and radius at the working precision, so the exponent guards, the row discrepancies, the tail and the denominator lower bounds read it as before.
  - Fallback: a one-limb or wider-than-16-limb precision, a center or coefficient wider than the working limbs (such as the 156-bit center of the mixed-precision test), a nonfinite value, an exponent beyond the fixed kernel's guard, or a result outside MPFR's exponent range leaves the shift to the MPFR balls unchanged. Constants are not translated.
  - Tests: `numeric::fixed_ball::tests` check every `Mag` operation against exact rationals (2^-51 relative slack at most, gaps past 2^1000, the MPFR range ends), and that the shifted balls contain the exact translation of every point of the input boxes (the centers' translation plus the largest deviation over the box, at a corner) for 2 to 16 limbs at a full and a partial top limb, source degrees up to 24, exponents around `2^±3000` and centers around `2^±120`, real sources staying exactly real, total cancellation (`(x - c)^d (1 + x)`, whose cancelled coefficients come out within 5.5 units of `u sum binom(j, k) |a_j| |c|^(j-k)`) and every declining case. `numeric::fixed::adversarial::adding_a_value_is_a_product_with_one` pins `add_real` to the register update of a product with one at every width. `ode::recurrence::tests::complex_proof_bounds_the_exact_rational_defect_with_mixed_precision` now also runs at a working-precision center, where the fixed shift is taken, against the exact rational defect, and its bounds equal those of the MPFR shift.
  - Speed (`ode::chart_bench`, `RUSTFLOW_CHART_ONLY=cert` with temporary section timers, order 189 at 415 bits, both variants of the same binary side by side on one core each of the shared host, `RUSTFLOW_BALL_CERTIFICATE=1` forcing the MPFR balls): shift time per chart 61.4 to 9.6 ms for the D186 35-master family, 40.2 to 9.6 ms for the D187 35-master family, 15.0 to 5.2 ms (24 masters), 14.0 to 3.9 ms (23 masters) and 1.4 to 0.5 ms (70 masters). All 362 charts of the 11 replayed transports take the same steps with the same trials.
- Build against the RustRed tree vendored next to this checkout.
  - `Cargo.toml` patches `rustred`, `rustred-order` and `rustred-topology` to `../RustRed/crates/...`, the layout of a project that vendors both solvers side by side. The graph builds of this revision call RustRed interfaces that are not on RustRed's `main` (`7142e80e`) yet: the target-block lift, one native insertion per discovery seed and the public affine-case payload size. Against the unpatched dependency this revision does not compile.
  - `Cargo.lock` drops the git source of the three packages and nothing else; every other dependency stays at its locked revision.
  - A patch given in a cargo configuration file takes precedence over the manifest's, so a build can still name another RustRed tree without editing the manifest. A build that copies the manifest elsewhere has to rewrite the relative paths.
  - To be replaced by a git revision once the RustRed changes are published.
- The allocator trimmer also trims once a second has passed since its last trim (`allocator::Trimmer`, `IDLE`), besides trimming on every 32 MB of resident growth.
  - What a burst frees when it ends does not move the resident set, so a trimmer that waited for growth left it resident until the next burst. With the fixed mmap threshold the arenas hold the replay bursts' smaller blocks, and D187 stayed at 1.4 GB between its replay bursts and its infinity-basis regenerations (280-380 s), where it used to fall back to 1.0 GB.
  - Values never depend on it. Cold 16-worker fits, bit-identical to 57af9fab, against the threshold alone: D187 mean 797 to 719 MB and 1.76 to 1.77 GB peak (the regeneration burst; 1.63-1.79 GB across runs), 3,258 to 3,285 CPU-s, 935 trims in 22.9 s; D186 1.23 GB peak either way, mean 805 to 825 MB, 3,004 to 3,029 CPU-s, 789 trims in 34.3 s.
- The first multi-worker fit of a process fixes glibc's mmap threshold at 256 KiB (`allocator::map_large_allocations`, `mallopt(M_MMAP_THRESHOLD)`, Linux with glibc only), so every allocation of at least that size has its own mapping, which `free` returns at once.
  - glibc starts at 128 KiB but raises the threshold to the size of every mapped block freed, up to 32 MiB. After the first large replay or basis is freed, the next large buffers are carved from the arenas: freed, their pages stay resident until the next trim, and those that small long-lived blocks are later placed on stay resident for good. The fixed threshold also turns that adjustment off, for the rest of the process: a Python process that loads the extension keeps it after the fit.
  - Values never depend on it. Cold 16-worker fits on top of the coefficient release, bit-identical to 57af9fab: D186 1.39 to 1.23 GB peak and 941 to 805 MB mean (431.8 to 398.5 s, 2,983 to 3,004 CPU-s); D187 1.74 to 1.76 GB peak, set by a burst of concurrent infinity-basis regenerations that the threshold does not change (498.4 to 486.4 s, 3,253 to 3,258 CPU-s). The same setting through `MALLOC_MMAP_THRESHOLD_` on the binary before the coefficient release gave 1.44 to 1.21 GB on D186 and 1.75 to 1.63 GB on D187.
  - Measured and not taken: `MALLOC_ARENA_MAX=4` (D186 1.28 GB, but 2.1 times the CPU from arena contention) and mimalloc as the global allocator (D186 2.22 GB, D187 2.83 GB, about 2% less CPU).
- A backward exact replay releases each converted coefficient after its last edge (`compact::backward` takes the coefficients by value), as it already released each expanded row after its last parent. Every retained edge reads its coefficient once, children first, so the arithmetic and the rows are unchanged; the converted coefficients (35% of the tagged replay bytes at the D186 replay peak, 73% at D187's) now drain while the rows grow instead of staying until the replay ends. A test replays coefficients shared by edges of the first and the last rank in every direction against the expander.
- A modular replay holds one copy of the specialized coefficients instead of two, and a declined attempt hands its copy to the exact replay instead of a second specialization.
  - `modular_rows` consumes the specialized polynomials while making them dense, and on a decline returns the dense coefficients (`compact::Specialized::Dense`), which `compact::convert` turns back into the same sparse polynomials (`modular_replay::sparse`, the inverse of `dense`) chunk by chunk. A multivariate fiber returns its polynomials untouched. Before, the polynomials stayed alive beside their dense copy throughout the attempt, and a decline (11 of 16 grid tops of D186 decline the proof) converted the kept polynomials.
  - Tests check that `sparse` inverts `dense` term for term, and that univariate attempts starved of proof work and multivariate ones decline and replay rows equal to the copied rules' replay.
  - With the two changes before it (proof memo keys, parked layouts), cold 16-worker fits stay bit-identical to 57af9fab: D186 1.50 to 1.44 GB peak (456.9 to 389.6 s, 3,261 to 2,932 CPU-s), D187 1.85 to 1.75 GB (474.8 to 461.8 s, 3,164 to 3,140 CPU-s); the D140 sector graph 0.98 to 0.74 GB (59.1 to 54.9 s), same output.
- A large replay that has to wait for the replay memory budget releases its layout (`PreparedReplay::park`) and lays it out again when admitted, instead of holding it while it waits.
  - The layout of a large retained subgraph is several megabytes (mostly a rank for every graph node), and at 16 workers up to 15 replays of the D186 and D187 grid tops can wait for a turn at once. A replay is parked only when the gate has no room for it at the moment it asks (`SymbolicDagCache::admits_replay_now`); one that is admitted at once keeps its layout.
  - The admission still reads the retained node and coefficient counts, which the prepared replay now keeps beside the layout, so the estimate and the order of admission are unchanged. The second layout is computed by the same deterministic `Shape::new`, and a test checks that parked and unparked replays return the same rows in both replay modes.
- The modular replay's acceptance proof memoizes the atoms of each coefficient polynomial by a slice of the program's own coefficients instead of a copy of them, and hands its integer atoms to the coprime base instead of cloning them. Bounding a large replay held the distinct numerators and denominators twice (the dense program and the memo); it now holds them once. The atoms, their numbering and every bound are unchanged.
- Return the memory a multi-worker fit frees to the operating system while the fit runs (`allocator::Trimmer`, Linux with glibc only).
  - glibc keeps what a thread frees in that thread's arena, so a fit held the sum of its arenas' high-water marks instead of what was live: at 16 workers D186 and D187 peaked at 2.43 and 2.35 GB of resident memory with 0.5-0.6 GB of live allocations at the peak.
  - Every multi-worker `SampleWorkers` pool runs a background thread beside it. Every 50 ms it reads the resident set, and once that has grown by 32 MB since the last trim it calls `malloc_trim(0)`, which returns every free page of every arena. Growth is the only moment a trim can lower the peak and a trim walks every arena under its lock, so the thread stays idle while the resident set holds or falls. It stops and is joined when the pool is dropped. It needs no setting; elsewhere it does not start, and `trim_allocator` goes through the same call.
  - Values never depend on it (a trim returns only pages no allocation uses). Cold 16-worker fits, bit-identical to 57af9fab: D186 2.43 to 1.50 GB peak (443.7 to 456.9 s, 3,035 to 3,261 CPU-s), D187 2.35 to 1.85 GB (501.7 to 474.8 s, 3,311 to 3,164 CPU-s), at host load 210-300, where run-to-run noise is about 8%. The trimmer thread spent 43.5 s in 791 trims on D186 (longest 0.20 s) and 20.3 s in 842 trims on D187 (longest 0.22 s).
  - A fit reports its trims as a progress stage: `returned freed allocator pages N times in S s (longest L s)`.
- Generate the Taylor coefficients of rational charts in fixed-width arithmetic (`numeric::fixed`), 2.3 to 3.1 times cheaper per chart at the production widths, without changing what the recurrence certificate or any other check accepts.
  - Form: every stored row coefficient and Taylor coefficient is converted exactly to an inline `L`-limb significand with its own MPFR exponent and sign (`L = ceil(bits / 64)`, 2 to 16 limbs, one monomorphised kernel per width; no per-number headers and no allocation in the loop). Each derivative coefficient `Q_k` is the sum of its products in a two's-complement fixed-point register of `L + 2` limbs that follows the largest product exponent; each product adds its top limbs from a short product (columns `L - 2` and up, spelled out per width so that every width compiles to straight-line code). The sum is rounded once, to nearest-even at the working precision, and `P_{k+1} = Q_k / (k + 1)` is the correctly rounded quotient (bit for bit MPFR's). Results convert back to MPFR numbers exactly.
  - Error bound (proved in the module, checked by tests): `|Q_stored - Q_exact|_1 <= (1 + (L + 1) T 2^-62) u sum |a|_1 |b|_1` over the products of the stored row coefficients and stored values, below `2u sum |a|_1 |b|_1`. The recurrence certificate's a-priori generator model (`bounds`, `certify`, `guard_legacy_arithmetic`) charges `2(M + 2)u` times the same sum (at least `4u`) and `2u` for the division, so it holds for the new generator with room to spare. Every other check (Taylor tail, endpoint and midpoint defects, the integer and ball whole-segment residuals and their recertification, conditioning, the certificate's row discrepancy against the exact source, endpoint matching and precision retries) reads the stored coefficients after the fact.
  - Rounding: stored coefficients are no longer bit-identical to those of the MPFR kernel (one rounding per coefficient instead of one per operation, so their worst-case error bound is no larger); results agree with the MPFR kernel to the working precision less the propagation of its own rounding. Charts the fixed form cannot hold exactly (nonfinite values, seeds wider than the working limbs, one-limb precisions, results outside MPFR's exponent range) use the MPFR kernel unchanged. `ode::recurrence::tests::rounded_cancellation_leaves_a_low_degree_defect` forces the MPFR kernel for its rounded cancellation and checks that the fixed kernel computes the same sum exactly.
  - Speed, per complex multiply-add (`numeric::fixed_tests::fixed_and_mpfr_sums_per_width`, 30-term sums, one Socket-1 core of the shared host): MPFR kernel versus fixed kernel 305 to 66 ns at 249 bits (4 limbs, 4.6 times), 362 to 90 ns at 300 bits (4.0), 381 to 117 ns at 380 bits (3.3), 473 to 141 ns at 415 bits (3.4), 469 to 175 ns at 462 bits (2.7), 545 to 209 ns at 545 bits (2.6), 668 to 290 ns at 674 bits (2.3), 733 to 468 ns at 840 bits (14 limbs, 1.6) and 945 to 586 ns at 1024 bits (1.6); 8-term sums gain 4.0 to 1.5 times over the same widths. Per chart, on transports captured from the D186 and D187 production samples at 6cd1e2ce (`ode::chart_bench`, thread CPU time, best of 3, one core each): at 415 bits (20 digits, 7 limbs) the recurrence is 2.5 to 3.1 times cheaper for systems of 21 to 54 masters (n = 28: 33.1 ms to 12.1 ms, in a chart of 62.8 ms before) and 1.6 times for the 70-master system; at 462 bits (30 digits, 8 limbs) 2.3 to 2.6 times; at the D187 auxiliary-mass retry widths 502 and 588 bits 2.8 and 2.6 times, at 840 bits (14 limbs) 1.6 to 1.7 times. Row set-up plus recurrence falls from 40-59% of a chart to 22-37% at 415 and 462 bits, and replaying the captured transports takes 1.3 to 1.6 times less CPU (1.1 times for the 70-master system).
- Sum the right-hand sides of the numerical Frobenius recurrence in fixed-width arithmetic (`frobenius::recurrence::fixed_rhs`, on `numeric::fixed`) for non-strict evaluations.
  - Each entry of order `k` sums the row coefficients times stored coefficients of earlier orders, minus the denominator terms times the derivative terms. The products and operands are those of the MPFR registers: the derivative terms are still formed in MPFR, the row coefficients are converted once per evaluation and the earlier orders when first read in an order. Each sum is accumulated in an `(L + 2)`-limb register and rounded once to the working precision, dispatched on `L = ceil(p / 64)` from 2 to 16 limbs.
  - Error: with `T` real products the one-norm error is at most `(1 + (1 + u)(L + 1) T 2^-62) u Σ |a|₁ |b|₁`, `u = 2^-p` (the bound of `numeric::fixed`), against about `(T + 1) u Σ |a|₁ |b|₁` for the registers that round every product and partial sum. Values change in the last bits and are never less accurate than that bound.
  - Checks: a non-strict evaluation judges every coefficient by magnitude, against `p.tolerance(p.bits / 4)` (resonance, log truncation, singular solves) or at the working precision (defects, divergent buckets, the infinity check at 64 more bits, which runs the same sums at its own width). Exact zeros among the stored coefficients are skipped as before, and an entry without products is an exact positive zero. A strict evaluation (`evaluate_endpoint`) decides log truncation and resonant closure by exact zeros, which depend on how each value was rounded, and keeps the MPFR registers, as does any order with an operand that is not finite, is wider than the working limbs or has an exponent beyond `numeric::fixed::MAX_OPERAND_EXPONENT` (`2^26`) in magnitude, or a sum outside MPFR's exponent range; rows whose sums could exceed `MAX_SUM_WORK` are not converted. Every sum starts from operands converted from MPFR, so no exponent chain is longer than one sum.
  - Tests: every entry at 2 to 16 limbs (100 to 1024 bits, products spread over `2^±40`) is within the bound of the exact sum of the same stored operands; a strict domain gives the registers' values bit for bit without converting its rows; 1 and 17 limbs, a stored coefficient of 600 bits at 249, infinite operands and exponents one beyond the limit either way fall back to the registers, while exponents at the limit convert.
- A nearer infinity match streams its candidates one chunk at a time: the first, then the rest only if it is rejected.
  - The streamed outer basis and the regenerated check basis held two point sums and a source-defect sum for every
    candidate (about five per check in D187), while every D187 check accepts its first candidate.
  - Both bases now stream the first `infinity_match::STREAMED_CANDIDATES` (one) candidate. When every candidate
    held is rejected, the check streams the outer basis again to the remaining candidates
    (`streamed_bases::stream_candidates`, with the same recurrence and so the same values) and regenerates the
    check basis at them. A full basis serves every candidate.
  - Each candidate's point and defect sums are independent of the other requests, so every value, decision and
    error is unchanged; only a rejection costs a second pass.
  - Tests: the gap-series check streams one candidate and, when the source defect rejects it, the rest, deciding
    as the full basis does; a regenerated basis is streamed to the first candidate's points, then to the rest.
- A streamed basis accumulates its point values and source-defect sums in allocation-free registers.
  - Every order of every column added `p.add(&sum, &p.mul(a, b))` for each component, each logarithm and each
    requested point or defect check, allocating the product and the sum.
  - `stream::Sums` holds these sums in `numeric::kernel` registers (`Kernel::mul_add`), the same operations in
    the same order, so the values are the same bits, signed zeros included; without the native kernel it keeps
    the allocating formula. A faster kernel changes only this type.
  - The defect's `theta` operand and the no-cancellation majorants keep their allocating formulas.
  - Test: the register sums equal the allocating sums bit for bit, signed zeros included, for operands of the
    basis precision summed at the wider check precision.
- A recursive boundary streams the complete infinity basis instead of holding it, keeping only what its plan and match read.
  - The complete basis was the last full basis of an ordinary flow: built once per flow after the recursive
    children (3,360 times in D187) and held through the match, the compile, the outer-start check and a nearer
    match.
  - `boundary::region_retention` states what a region plan of the planned powers, and the match of the regions
    it plans, read:
    - every component of each column's lowest orders, up to the last order whose candidate cost
      `max(0, top + 2k)` stays within `MAX_REGION_HALF_ORDER` (`top` is the column's largest half-integer offset
      above a region power of the component);
    - for a component whose regions no column power reaches by an integer step (an absent class), the nonzero
      coefficients of that component at every order.
  - `Digest::with_retention` keeps exactly these while the basis streams (`RetainedBasis`). The plan and match
    read a basis through `boundary::BoundaryBasis`, which the full basis and the retained one implement. The
    retained one reports any read outside what it kept, and the provider then matches on the full basis.
  - `BoundaryProvider::constants_with_retained_basis` (crate internal, defaulting to the planning prefix) lets
    `RecursiveBoundary` complete the basis this way for any region plan the prefix certifies. A boundary
    without recursive values checks the prefix plan against the complete basis exactly as planning on the
    complete basis would. A precision-limited match streams again at the higher precision.
  - The same pass streams the other reads of the basis:
    - the values and the source-defect parts at the outer start;
    - with a nearer match, the values at each candidate's start and reference and the defect parts at its
      start, at the check precision (`infinity_match::check_precision`).
  - The transport set-up these points need (compile, outer start, endpoint, path and candidates) is built when
    the basis first streams, after the children, or after the constants as before.
  - The outer start, the initial values and a nearer match read the streamed values, which are the same bits as
    `evaluate` of the full basis. Streaming falls back to the full basis, which then continues exactly as
    before, when:
    - the outer-start defect check fails or does not evaluate (a retreat);
    - a point is real;
    - the exponents differ;
    - the coefficients would be rejected;
    - a spectral arm reads the basis.
  - The defect checks sum per column before applying the constants, as the streamed endpoint does: the residual
    can differ by the rounding bounds, and the streamed bound is never smaller. A start or candidate that passed
    with the full basis can therefore be retreated from, or skipped, only within those rounding bounds.
  - Tests:
    - 160 synthetic bases (mixed classes, logarithms and components) plan and match identically from the
      retained basis without a read outside it, and most retain fewer values;
    - reads outside a retention are reported;
    - the streamed outer start and candidates of the gap series give the same values, defect decision and
      match;
    - a recursive sunset evaluates bit for bit as with full bases, with no missed read.
- The numerical Frobenius recurrence can stream its basis order by order to consumers that state what they read.
  - `RecurrenceSink` takes each order of a column as soon as it is final. With polynomial rows, the order-`k`
    right-hand side reads orders `k - depth .. k - 1` only, so a streaming recurrence releases older orders.
  - All columns of a multi-column eigenspace, resonant ones included, step through the orders together with one
    factorization or one resonant system per order. Each column performs the same operations in the same order as
    on its own. An error is that of the lowest failing column.
  - `PreparedFrobenius::stream` runs the admission and row checks of `evaluate` and evaluates the basis
    transformation's terms. `BasisStream::run` applies the transformation per order: transformed order `m` is
    final after normal order `m`, and the top `span` partial orders follow at the column's end. A transformation
    that fails to evaluate returns `None`, and the caller evaluates the full basis, which raises the error in its
    own order.
  - `frobenius::stream::Digest` keeps what its consumers request:
    - Values at points, optionally split at a cut. These are forward sums, the operations of
      `FrobeniusBasis::evaluate` and `evaluate_split` in the same order, so they are bit-identical.
    - A prefix of the lowest orders, bit-identical.
    - Per-column parts of a source-defect check.
  - A point where `evaluate` would take its real reverse-Horner form (`z` real in `(0, 1]`) is not streamed; the
    caller keeps the full basis.
  - Dimension and finiteness failures surface at the first read, as `FrobeniusBasis::validate` raises them.
  - The defect's omitted powers are bit-identical. The top `DefectRows::top_orders` orders of each column are
    combined with the constants exactly as before.
  - The evaluated parts (`y`, `theta y` and their majorants) are summed per column and then combined. This
    reorders floating-point sums: the residual differs from the materialized one by at most the sum of both
    rounding bounds.
  - The streamed rounding bound sums `|c| M_c` per column. By the triangle inequality, it is never smaller than
    the bound of the combined sum.
  - Pass or fail still compares residual plus omitted powers with the budget, so a decision can change only
    within rounding of the budget.
  - The larger bound can only move a failure from "accuracy" to "insufficient precision", and the D186 and D187
    runs show no new precision retry.
- An ordinary flow streams its physical endpoint basis instead of holding it.
  - The checked endpoint match reads the basis only through `endpoint_match::EndpointBasis`: its order count, its
    values at the matching point split at the match's cut, and its source defect there.
  - The projection reads the lowest `limit_projection_order + 1 + span` orders. `StreamedEndpoint` streams the
    basis once with these requests and keeps only that prefix.
  - A retreat to a nearer matching point streams the same recurrence again. It has the same coefficients, so the
    values there are bit-identical too.
  - The full basis is still evaluated when the exponents do not lift, the transformation fails to evaluate, or the
    point is real in `(0, 1]`.
- A nearer infinity match streams its regenerated check basis to the candidate points.
  - `infinity_match::check_point_at` states the coordinates it reads, the start and reference of each candidate
    at the check precision. `streamed_bases::stream_points` then streams the +64-bit, order+16 basis to those
    points instead of holding it.
  - The values are bit-identical to `evaluate` of the full basis. A real coordinate, an exponent that does not
    lift or a transformation that fails to evaluate regenerates the full basis as before.
- The per-order work of a numerical Frobenius recurrence runs on in-place register arithmetic.
  - `numeric::factor_block` (the nonresonant per-order block factorization), `frobenius::solve_any` (the
    resonant elimination) and the basis transformation's per-order products load their entries once and use
    `kernel::Kernel::{mul_add, mul_sub, div}` in place, instead of allocating a fresh value for every product and
    sum. Each pivot column's norms are computed once.
  - The kernel operations reproduce the `Precision` operations bit for bit, and every loop keeps its operation
    order, pivot choice and tolerances, so the results are bit-identical. An entry that is not finite or not at
    the working precision falls back to the allocating code, which is kept for builds without the `native`
    feature.
  - The transformation groups its terms by row and shift once per domain, keeping their order.
  - `BlockSolve::solve_registers` reads its predecessor values without cloning them.
  - Tests compare each register path with the allocating one: factorizations at 64, 201 and 1000 bits with
    zeros, equal-norm pivots, negative zeros and singular blocks; resonant systems with singular blocks,
    consistent and inconsistent right-hand sides, strict and non-strict; and the transformation of random
    terms.
- Numerical Frobenius recurrences read only the nonzero terms of their polynomial rows.
  - The order-`k` right-hand side visited every coefficient of every row entry and tested it against zero.
    `frobenius::recurrence::sparse_rows` now reads an evaluation's rows once into their nonzero terms of positive
    power, in the order `polynomial_rhs` visits them, and `numerical_polynomial_rhs` iterates those. A term is left
    out exactly when it compares equal to zero, so the visited terms, products and sums are the same, in the same
    order.
  - `Precision::mul`, `div` and `norm` test exact zero parts with MPFR's zero predicate (`numeric::exactly_zero`)
    instead of a comparison with the `f64` zero through `mpfr_cmp_d`. Both agree on every value, NaN and infinities
    included, so every branch taken is the same.
  - Bit-identical. The comparison of `numerical_polynomial_rhs` with the generic `polynomial_rhs` runs on sparse
    rows, and `the_mpfr_zero_test_agrees_with_the_float_comparison` checks the predicate.
- Size automatic Laurent fits from the requested digits: a narrow window on two 8-node grids evaluated in one batch, with an automatic, bounded fallback to the previous wide design (`FlowOptions::epsilon_fit`, default `EpsilonFitDesign::Narrow { pole_depth: 2 }`; `wide` keeps the old design; CLI and Python `epsilon_fit = "narrow" | "narrow:<depth>" | "wide"`).
  - Window: powers `max(bound, min(-depth, last - 1))..=last`, so at least two powers and never below the caller's proven pole bound. Nodes: `n = max(8, 2w + 2, ceil((P + 6) / 2))` balanced exact rationals, rounded up to an even count, where `P` counts the powers from the bound: the union fit of both grids then keeps at least six nodes beyond the powers it fits (a proven bound of `epsilon^-12` takes 10 + 10 nodes; with 8 + 8 the union fit's own truncation exceeded the tolerance a thousandfold and rejected every first pair). The four-loop bound `epsilon^-8` keeps 8 + 8. Radius: the largest `1/({1,2,5} 10^D)` whose modelled truncation, with powers above the window bounded by `|c_p| <= |c_k| 10^(k-p)` (an assumed nearest regulator singularity at 1/10; measured four-loop and three-loop systems have 0.11–0.17), is `10^-(d+4)` relative. The second grid uses `8/45` of that radius and disjoint nodes. Digits: `d + max(4 + margin + ceil(log10 N), guard)`, where `d` is the compared accuracy, two digits beyond the requested one (see acceptance), with `N` the exact coefficient noise gain of the nodes for unit window coefficients and `margin = interpolation_margin_digits` the allowance for transport and endpoint losses; the second grid takes at least one digit more and 16 more series terms. At 20 requested digits and the production margin 32 this is `epsilon^-2..epsilon^0` on radii `1/200000` and `1/1125000` at 71 and 73 digits, against 16 nodes at 92 and 116 digits before; at 30 requested digits radii `1/10000000` and `1/56250000` at 84 and 86 digits.
  - Acceptance (all targets), every comparison at `d = requested digits + 2` in both designs: agreement at exactly the requested digits bounds a reported coefficient only to about one unit of its last requested digit (omitted `epsilon^-3`, `epsilon^-5` and `epsilon^-7` each leaking 0.24 of the tolerance would pass with an error of 0.72 units), so the wide design compares its two attempts two digits beyond the request as well. Both grids agree on every fitted power at `d` digits (relative, or absolute below `10^-d`); a union fit of both grids over every power from the bound (at most `2n` powers) agrees with the second grid on the window; and every omitted power in the union is an absolute zero at `d` digits whose leakage `|U_k| |G_B(k -> j)|` into each fitted power stays within a quarter of that power's tolerance. Every omitted power leaks into a fitted one (gain `~r^-(j-k)`), because the window has at least two powers. The union fit catches omitted poles whose leaks cancel between the grids.
  - Ladder: a rejected pair is followed by at most one more pair, then the wide design. A relevant omitted power (the deepest the union fit found) widens the window of the next pair; otherwise its radius is ten times smaller. A disagreement `e` digits beyond the tolerance adds `max(8, min(e, 32) + 4)` digits, to a widened pair too: the union fit interpolates both grids, so it also explains noise in one grid or truncation by omitted powers. The next pair runs only while its modelled cost (nodes times digits squared; the measured cost grows like digits^1.85) is at most half that of the wide design's first two attempts at the same floor. A widened pair is tried with the extra digits, then without them, then replaced by the smaller radius with the extra digits. An evaluation or fit failure that more digits may cure raises both grids of the next pair (`InsufficientPrecision` by its demand, otherwise by 32) and the wide design's first attempt. Modelled cost at 20 digits relative to the old fit (16 nodes at 92 + 16 at 116 digits): 0.24 for an accepted pair (8 + 8 nodes at 71 and 73 digits); at most 0.24 + 0.5 for a second pair; the wide design after that. A first pair that cannot be built (a limit or a failed node separation) leaves the fit to the wide design. In the tests, noise in one grid and a regulator singularity at 1/300 are cured by the smaller radius, a genuine `epsilon^-4` by the window `epsilon^-4..0` on 12 + 12 nodes, and poles at `epsilon^-3` and `epsilon^-5` (whose window would need 14 + 14 nodes) by the wide design.
  - Output: every power from the bound is reported. Omitted powers are exact zeros; their comparison error is the larger of the union estimate and the smallest single coefficient the two-grid comparison could miss, `min_j tol_j / |G_A(k -> j) - G_B(k -> j)|` (about `10^-33` of the simple pole for `epsilon^-3` at 20 digits). Fitted powers record the larger change against the first grid and against the union fit. `LaurentExpansion::fit_window` names the fitted powers (`None` for the wide design); the `rustflow` CLI writes it as `fit_window` and Python exposes `LaurentExpansion.fit_window`. `samples` and `validation_samples` both count the nodes of both grids (16 and 16 for the production pair), so consumers requiring at least as many nodes as powers accept narrow fits unchanged: the reported coefficients are the second grid's fit, the first grid is the independent determination, and the union fit of both tests every power from the bound.
  - Both grids of a pair form one batch on the sample worker pool (`fit_sample_grids`, `RecoveryGrid::evaluate_batch`): the most precise grid is fed first, coordinates are spread over the recursive sibling walks by their batch position, and one failed coordinate stops admission and local retries in the whole batch. A failed coordinate of a narrow grid retries at the digits its failure demands (+32 for accuracy and numerical failures) with 16 more series terms, as wide grids do. Sampled checkpoint keys bind the grid slot (`["narrow", n]`, or the wide attempt as before).
  - Offline validation on the stored D186 and D187 production samples (replayed through the unchanged 50e62768 checkpoints) and 387 reconstructed four-loop and three-loop functions: at 20 digits all in-window functions pass with union window errors of `10^-24`–`10^-26`; the window `epsilon^-1..0` flagged every one of 147 true `epsilon^-2` functions; no function was accepted wrongly at a loss of 32, 40 or 48 digits, or at 10, 30 and 40 digits. A synthetic `epsilon^-3` is detected down to `10^-32` of the simple pole and harmless below `10^-38`; cancelling `epsilon^-3`/`epsilon^-5` pairs pass the two-grid test and are always caught by the union fit.
  - Remaining assumptions: the truncation model (a regulator singularity much nearer than 1/10 is caught by the comparisons and costs the ladder, as tested at 1/2000 and 1/20000); a singularity many orders of magnitude inside the smallest node is beyond any sampling design (in a scan of this design before the two-digit guard, a simple pole of unit residue at `1/D` was rejected for every `D` from 64 to `1.8e11`, where the wide design stopped rejecting at `1.7e8`); agreement of two independent determinations is taken as accuracy, as before.
- The rest of the exact Frobenius preparation of a rational system also runs off atom arithmetic.
  - Valuations (`frobenius::valuation`), asked for every entry of every intermediate system by Moser reduction and
    diagonal shearing, expanded each entry as a Laurent series. For a nonzero rational function of `x` with rational
    coefficients the valuation is now the lowest power of its normalized numerator less that of its denominator, the
    series' trailing exponent; any other entry keeps the series.
  - `algebra::rref` of a matrix of real rational numbers runs the same Gauss-Jordan elimination (`row_reduce`) on exact
    rationals. On numbers every step on atoms is the exact rational operation, so pivots, swaps and the numbers
    written back are the same.
  - `algebra::determinant` (indicial characteristic polynomials among others) of rational functions of at most one
    symbol takes the same fraction-free elimination on Symbolica's fractions and writes the normalized result,
    `f.together().cancel()`, which depends only on the function.
  - Fractions carry 32-bit exponents: Symbolica panics on an exponent beyond the type, and Fuchsian shearing alone
    allows powers up to 10000.
  - Tests compare valuations with the series' trailing exponent for 300 random rational entries times `x^-4` to
    `x^7` and for poles, high zeros (`x^1000`, `x^70000`) and constants; 200 reductions of rational matrices (rank
    deficient, repeated and scaled rows, zero columns, large numbers) and the kernels built from them; and 120
    determinants of rational-function, number and characteristic matrices with repeated eigenvalues, each with the
    atom path by atom and printed form. Other entries (other symbols, functions, non-integer powers, complex and
    floating-point numbers, functions that are zero without being an atomic zero) keep the atom path.
  - On the D187 sample above, the exact preparation (`prepare_frobenius`) fell from 753 to 407 profile samples
    (1,177 at `50e62768`): valuations 189 to 30, determinants 135 to 58, reductions 125 to 14. The sample is
    byte-identical.
- Exact matrix products and basis changes of rational functions of one symbol run on Symbolica's normalized
  fractions (`algebra::fractions`). `algebra::matmul` and `DifferentialSystem::change_basis` normalized every
  intermediate sum and product as an atom (`together().cancel()`, converting between atoms and polynomials each time),
  about 11% of a D187 sample's CPU in `fuchsian_form` alone. When every entry is a rational function of at most one
  symbol with rational coefficients, they now read the entries once as fractions, compute exactly (the basis change
  `T^-1 (A T - dT/dx)` with a fraction Gauss-Jordan inverse that never escapes), and write each result as
  `f.together().cancel()`. For such functions that atom depends only on the function (numerator over the fully
  factored common denominator, common factors removed), so the results equal the atom path's normalized results. Any
  other entry (a second symbol, a function, a complex or non-rational coefficient) keeps the arithmetic on atoms.
  - Tests compare over 400 products (with cancellations) and 48 basis changes of rational systems of dimension 2 to 6
    (Moser balances `1 - P + P/x`, diagonal powers of `x`, unipotent constant bases and lower-triangular rational
    gauges) with the atom path, by atom and printed form, and check that other entries keep the atom path.
  - On the D187 sample above, `fuchsian_form` fell from 910 to 489 profile samples (`change_basis` 520 to 107, all
    matrix products 653 to 163) and the sample's CPU from 163.9 to 151.8 s with the sparse constraint solve; the sample
    is byte-identical.
- A full Frobenius basis steps the columns of an eigenspace together through the orders. The columns of a
  multi-column eigenspace share the shifted residue factorization at each order, which the column-by-column recurrence
  kept for every order (`(order + 1) n^2` values per eigenspace, about 41.5 MB for a 54-master system at 402 bits and
  order 80, held by each of 16 workers). Without a resonance at any order, the columns now advance one order at a time
  with one factorization live; each column takes the same operations in the same order as on its own. An error is
  that of the lowest failing column, as when the columns run one after another, and a resonance (or an error deciding
  one) keeps the column-by-column course.
  - Tests compare stepped columns bit for bit with columns computed one by one (without retained factorizations) on
    five systems (semisimple, symbolic, Jordan, mixed and resonant eigenspaces) at three precision/order pairs and
    three parameter values, with at most one live factorization; and compare errors and visited columns under
    rejected rows and refused columns, including failures of a later column before an earlier one.
  - The D187 sample above is byte-identical.
- The boundary constraint solve works on sparse rows. `FrobeniusBasis::match_region_constants` builds each constraint
  row from the entries of the columns in its exponent class (`numeric::ConstraintRow`) instead of a dense row over all
  columns, and `numeric::solve_sparse_constraints` eliminates each connected block of columns densely instead of the
  whole matrix and its copy for the residual check. Gauss-Jordan elimination combines two rows only through a nonzero
  entry in a pivot column, so the full elimination is that of the blocks: pivots (the last row of largest norm),
  row swaps and every block entry's arithmetic are those of the full matrix, and outside the blocks it only adds or
  subtracts zeros. Solutions, residuals, failures and refinement hints are unchanged; only the sign of an exact zero
  could differ. Constraints with nonfinite entries keep the full elimination.
  - Tests compare the sparse solve and the dense entry point with the full elimination value for value on shuffled
    block systems with unit, zero, duplicated and equal-norm rows at 30 and 120 digits, and on ties, rank deficiency,
    early ends, inconsistent systems with and without a refinement hint, and explicit zero entries.
  - On the D187 sample above, the constraint solve fell from 156 to 24 profile samples and the whole match from 163 to
    38; the sample is byte-identical. Memory is that of the blocks and sparse rows instead of two dense `m x n` copies.
- One Frobenius preparation serves all of its numerical evaluations. The exact recurrence rows (`x A` normalised and
  prepared as polynomial rows) and their storage estimates are built on first use and shared by every later
  evaluation of the preparation, at any precision, order or parameter value (lock-free: concurrent first users each
  build, the first stored set is kept). The resonance and log-truncation tolerance is computed once per evaluation.
  Resonances between complex-rational exponents are decided by their exact difference: an integer difference is
  resonant, and a difference at least `1/1024` from every integer (in real or imaginary part) is not, without the
  numerical test, which provably agrees from 16 bits. Other exponents keep the symbolic and numerical tests.
  - Bases are unchanged: tests evaluate shared preparations bit for bit like fresh ones (bases and endpoint bases at
    three parameter values, three precision/order pairs, with resonant rational and symbolic exponents, several
    eigenspaces, a Jordan block and a balanced higher pole), let concurrent first evaluations share one row set, and
    check the rational decision against the symbolic and numerical test at 16 to 2000 bits.
  - On the D187 sample above, the numerical Frobenius evaluation fell from 1,254 to 1,059 profile samples (about 4
    CPU-s), with resonance tests from 168 to 24 and row preparation from 85 to 50; the sample is byte-identical.
- Boundary region planning compares Frobenius exponents by exact rational arithmetic. Each match interns its
  exponents and their shifted powers once (`boundary::exponents::Exponents`). The offset of two affine exponents (a
  rational constant plus rational multiples of symbols, the form of lifted exponents `base + slope*eps`) is the
  difference of their constants when the slopes agree, instead of the normal form of `(a - b).together().cancel()`
  read back from its printed form. Any other exponent keeps that symbolic offset. The prefix plan and its check share
  one table, and candidate powers keep the order and identity of the former ordered atom set.
  - Plans, powers and constraints are unchanged. A D187 sample (`d34f86cd…`, one thread) is byte-identical to its
    `50e62768` receipt, and `plan_region_orders` fell from 9.1% to 1.1% of its CPU profile (838 to 93 profile
    samples at 49 Hz, about 15 CPU-s per sample).
  - Tests compare every offset, signed offset, index and half-offset with the symbolic normal form for rational,
    affine, multi-symbol, non-affine and out-of-range exponents, and the shifted powers with the normalised sums.
- A fit returns freed pages to the operating system (`malloc_trim`) right after releasing the search memos before a
  later grid, while every sample worker is idle. The trim after the previous grid ran before that release, so the
  memos' pages stayed resident into the next grid. A profiled cold 16-worker D187 fit with this change and the two
  below had a resident set of 1.17 GB and 1.59 GB 3 s and 15 s into the second grid, against 1.47 GB and 2.28 GB
  without the three, and peaked at 4.00 GB instead of 4.18 GB, with coefficients bit-identical to the 50e62768 receipt.
- The family search memo retains rules over affine cases, charging each case RustRed's census of its private
  allocations (`AffineCase::native_payload_bytes`, public since RustRed `d006247e` on `hot-ym/builds`; this needs that
  revision). Before, a rule vector holding an affine case was refused as unmeasurable, so a four-line generic domain
  with an affine exception was searched again by every later request of its family: in the 141 recorded requests of
  D187's `amflow_boundary_single_mass_child#06ce0523bd1f` such domains (one of 32 rules, 26–30 s of exact lifting) were
  refused five times. In the offline 16-thread build bench of those requests (with RustRed's batched column
  registration) the build took 99.8 s instead of 132.2 s and 205 CPU-s instead of 248, peaking at 563 MB instead of 606,
  with the same 25,649 rules; generic hits/admitted/refused/oversized 15/14/0/0 instead of 12/12/5/5. The per-entry and
  session limits are unchanged and count the census; a census that overflows still refuses.
- Ray (numeric-case) searches lift only their targets' rows (`NumericalExactBackend::SparseTargetOnlyFactorized`,
  RustRed 3832bfd2) instead of factorizing every row of the search. The new backend eliminates the block of columns up
  to the last target, solves one transposed triangular system per target for the weights of the source rows, and
  rebuilds that row as one sparse combination, checking that it has a unit at its target and no term on a forbidden
  column. That row is unique, so it is the factorized lift's monic row term for term; a block with a dependent row falls
  back to the factorized lift. In the offline 16-thread build bench of the recorded requests of D187's
  `amflow_boundary_single_mass_child#06ce0523bd1f` the build took 58.0 s instead of 95.3 s (the largest extension 36.8 s
  instead of 70.2 s) and 123 CPU-s instead of 179, peaking at 492 MB instead of 549, with the same 25,649 rules,
  185,798 terms, 6,671 guards and 44,791 distinct coefficients. `target_block_ray_lifts_give_the_factorized_lifts_rules`
  compares the reductions of five three-line ray targets under both backends.
- Symbolic native searches lift their exact rows with RustRed's factorized sparse backend
  (`SymbolicExactBackend::SparseFactorized`), as numeric-case searches already did (`ensure_solver`). Both backends
  eliminate the same rows with the same pivots; the factorized one keeps coefficient denominators factored during the
  lift and restores canonical (cancelled, normalised) rational coefficients before rule extraction, so the rules are
  equal term for term. Exact lifts were about two thirds of RustRed's CPU time in the shared builds. In the offline
  16-thread build bench of the 141 recorded requests of D187's `amflow_boundary_single_mass_child#06ce0523bd1f`
  (RustRed 7142e80e) the build took 105.7 s instead of 132.2 s and 200 CPU-s instead of 248, with the same 25,649
  rules, 185,798 terms and 6,671 guards and the same 606 MB peak. `factorized_symbolic_lifts_give_the_sparse_lifts_rules`
  compares a four-line generic domain's rules under both backends.
- A shared native search starts the generic numerator-domain search of a four-line sector as soon as one of the
  sector's integrals enters its structural frontier, on blocked and idle fit workers, while the search is still
  levels above it (`parallel::Workers::ahead`, `AheadGenerics`). A generic search depends only on its sector's solver,
  not on the targets, and can be a build's longest single search: in D187's
  `amflow_boundary_single_mass_child#06ce0523bd1f` one took 24–30 s on the build's own thread, after about 30 s of
  five-line levels during which the four-line integrals were already known. The level that needs the domain takes
  the outcome, waiting for it if it still runs or running it if no worker has started it, and installs it exactly
  as a search of its own; the level's fresh searches go first and outcomes are installed in sector order. Sectors
  whose domains the family memo already holds, zero sectors and sectors with a bubble pattern start nothing. The
  owned work is offered after any work whose owner waits on it, a withdrawn offer starts no further item, and a
  started search finishes on its worker. Builds report `started <n> generic domain searches ahead at <lines> lines`
  and each level `; <n> domains started ahead`. In a profiled cold 16-worker D187 fit (with the bounded memos below)
  the family's first extension started its 14 four-line domains at five lines and its four-line level prepared them
  with 74 rays in 6.1 s; the extension took 77 s instead of 101 s, the slowest first-grid sample waited 130 s instead
  of 163 s on builds, the first grid took 389 s instead of 430 s and the fit 656 s instead of 717 s, with
  bit-identical coefficients. 142 of the 153 domains started ahead were taken by their level.
- The sectors of one search level prepare their parametric rules together when the search shares work with other fit
  workers. Symmetry rules are applied first for every sector of the level, then every missing four-line generic
  numerator domain of every sector is searched concurrently, then every missing fixed ray of every sector, each set
  on the owner and any blocked or idle workers (with their own copies of the sources and sector solvers). Before, a
  level's sectors were prepared one after the other and only one sector's rays ran concurrently, so the level took
  the sum of its sectors' generic searches and longest rays: in D186's `part0` build 48 s against 9 s for the
  longest sector of each level. `Bank::prepare` is split into `wants_generic`/`search_generic`/`install_generic`
  and `missing_rays`/`search_missing_ray`/`install_rays`; outcomes are installed per sector in the order of its
  serial preparation, whose own call then finds nothing left to search, so the rules, guards, visited set and
  counters equal a serial pass (symmetry and parametric rules never share a target). A level reports
  `level parametric preparation: <sectors> sectors, <domains> generic domains, <rays> rays in <ms> ms`.
- The search memos of the shared graph table are bounded. Families not being searched keep at most 512 MiB charged
  between them (`MAX_IDLE_MEMO_BYTES`, two session budgets, about 0.25 GB resident), least recently searched dropped
  first after each build, and a fit releases every memo when a later grid starts (`SymbolicDags::
  release_search_memos`), keeping the graphs: the first grid's builds cover the later grids' requests (D186 and D187
  search nothing after it). Unbounded, D187's 177 families kept 0.9 GB charged, the first grid peaked 0.4 GB higher and
  the second grid started with 0.72 GB more in use, peaking at 4.63 GB against 4.10 GB before family memos; bounded,
  the first grid peaks at 3.69 GB and the fit at 4.18 GB. A family searched again after its memo was dropped only
  repeats its searches. Memo reports also count the refused entries that exceeded the per-entry limit or hold an
  affine chart (`hits/admitted/refused/oversized`).
- Every raw search of a family shares one search memo (fixed rays, four-line generic numerator domains and
  `solve_numeric_cases` batches, as a session memo holds them), kept by the family's entry in the shared graph table.
  A raw search used the session memo of whichever sample requested it, so each extension of a family, usually
  requested by another sample, searched again what the family's earlier builds had already searched: D187's
  `amflow_boundary_single_mass_child#06ce0523bd1f` ran the same 24 s generic domain search in each of its three
  extensions (the last one covered none of its 6 targets), on three different sample workers. The family memo is
  bound like a session memo (typed family fingerprint, no regulator value, source rows, zero census, depth), so every
  hit is the exact outcome of an identical search. Its charged bytes count toward the table's 4 GiB graph budget and it
  is released with the family's graph on eviction. The samples' session memos are left to their own (sampled) solves.
  A build's progress report ends with the family memo's charge and its hits, admissions and refusals per table.
- A shared leaf item offers the independent parts of its exact lift to the fit's board (`native::parallel::Workers`,
  RustRed's `solver::InnerMap`). Every item of `Workers::map_on` now runs with RustRed's inner map installed, backed by
  the same board, so a ray lift with the target-block backend can finish its targets on idle and blocked workers: the
  lift (RustRed `hot-ym/builds`) eliminates its block on its own thread as before, then inverts the diagonal of `L` and
  solves and rebuilds each target's row as parts of one nested share, combined in target order. A nested share follows
  the board's rules (its owner claims parts until none remain and waits only for helpers already running one), parts
  run with no map installed so they offer nothing further, and lifts below 192 source rows finish on their own thread,
  where the share would cost more than it saves. The weights solve the same triangular system and every rebuilt row
  passes the same native product check, so the rules are the same whichever thread finished a target. Offline bench
  of D187's `06ce0523bd1f` family (16 workers): the levels' ray preparation 29.6 to 33.0 s before, 26.0 s after (the
  20-ray level 4.1 to 4.6 s to 2.0 s); levels bound by one lift's elimination (a 15-ray level at 5.6 s) are unchanged.
  `an_items_lift_offers_its_parts_to_idle_workers_in_part_order` checks that the parts of one item run on other
  workers, return in order and do not nest.
- A ray lift with the target-block backend reduces its block's rows ahead on the fit's board (RustRed `hot-ym/builds`
  `40dec81b`, `solver::discovery::target_only::elimination`). The block's forward elimination, 56 % of lift time on
  D187's `06ce0523bd1f` family and 4 to 6 s of its 15-ray level in one 755-row lift, ran row after row in Symbolica's
  `SparseRowReducer`. Lifts of at least 192 source rows now run it as up to 16 lanes, parts of one nested share: a lane
  reduces rows up to 64 ahead of the first undecided one with the already normalized `U` rows and parks a row at the
  first column whose pivot is not decided yet; only the lane holding the first undecided row decides its pivot (or
  reports it dependent), and publishes the pivot before normalizing its `U` row. Every entry sees the reducer's field
  operations in the reducer's order, so the pivots and `L` are the reducer's whichever lane did what; the lift falls
  back to the reducer, unchanged, if a native operation panicked, the rows ran out or a rebuilt row fails the native
  product check. Offline bench of the same family (16 workers, two runs each on a loaded host): the 15-ray level 7.7 and
  6.8 s before, 2.0 and 1.7 s after; the levels' ray preparation 36.0 and 36.5 s before, 30.3 and 22.7 s after. A
  level whose generic domain searches had been started ahead during the 15-ray level now runs more of them itself
  (3.6 to 4.6 s before, 6.7 to 7.3 s after), as the workers that ran them ahead now reduce that level's lift.
- A raw build keeps one index of its rules for the whole build instead of walking its rule map twice per search round
  (`native::rule_index::RuleIndex`). Before each search, the build checked its graph and collected its leaves
  (`structural_frontier`), then laid the graph out again for the frontier support, both by looking each integral up
  in the rule map, and the support hashed every visited coefficient for its image. On D186's `part0` (190,855 rules,
  about 1,000,000 terms, 32 rounds) these walks took about 16 s of the build on its owner while every sample waited.
  The index numbers each integral and distinct coefficient when a rule first mentions it, stores each rule's children
  with coefficient ids in the rule's order, and is updated by `FrontierCache::insert_rules`, the only way the search
  loop changes its rules (zero pruning included). Its walks push and pop integrals as the walks over the map did, so
  they give the same leaves, the same first error (a cycle, or a rule raising its sector) and the same supports, and
  the coefficient images are kept by coefficient id. `indexed_structural_frontier_matches_the_rule_map` compares the
  indexed walk with the map walk on growing random graphs with cycles, sector raises, replaced and empty rules;
  `indexed_passes_with_kept_images_decide_as_the_original_pass` now also replaces rules between passes; unit-test
  builds check at every round that the index holds exactly the rules. Offline bench of D186 `part0` (16 workers,
  same graph): build 55.7 s to 41.7 s, support passes 8.9 s to 1.2 s, structural walks 7.4 s to 1.4 s.
- A raw build's frontier support pass indexes its dependency graph once per pass and keeps its coefficient images for
  the build (`raw_support::frontier_support`, `raw_support::Images`). The pass cloned every reachable integral into
  ordered maps (`dependency_plan`), looked each one up again by its integral, and evaluated every visited coefficient
  at every pass, although a build's later passes run over nearly the same graph: the tail of each level of D186's
  `part0` build ran 6 to 7 passes over 76,000 to 133,000 retained integrals for a few hundred new rules each, 1.6 to
  3.0 s apiece and about 30 s of the build, on its owner alone while every sample waited for it. Now one depth-first
  search over borrowed integrals (the same order as `dependency_plan`) lays out the children of each rule as indices,
  and an image is evaluated once per distinct coefficient, prime and fiber. The supports are the same: the same points,
  the same visiting order (so the same singular primes are skipped and the same unsupported coefficients decline), and
  images that depend only on the coefficient and the point. `indexed_passes_with_kept_images_decide_as_the_original_pass`
  compares the retained counts and supports with the original pass on random graphs that grow between passes, with
  singular points, singular coefficients and unsupported ones.
- A raw symbolic build decides its search frontiers from finite-field images of its coefficients instead of their exact
  expansion (`native::raw_support`). The raw graph keeps no expanded coefficient; the exact frontier expansion (forward
  or backward substitution of every retained rule as a rational function on the builder's regulator fiber, or the
  support probe with its exact proof of every zero image) only read off which terminal coefficients of the targets
  do not vanish. Now the same retained dependency graph is evaluated modulo two word primes at pseudo-random points,
  the regulator pinned to the image of its fiber value and the roots combined with pseudo-random weights, and the
  terminals with a nonzero image in either form the frontier. A nonzero image proves a nonzero coefficient; a zero
  image hides a nonzero one only if both primes divide it at their points. Such an integral would merely not be
  searched yet: every replay checks that each surviving leaf was searched and reports an unsearched one, and the
  family's graph is then extended by an exact search, so no reduction is accepted on modular evidence. A singular
  point tries the next prime, and coefficients that are not rational functions of plain symbols (or two singular
  primes of three) fall back to the exact expansion. Non-raw (sampled) solves are unchanged. The frontier of D187's
  `amflow_boundary#8c07322c6b16` extension spent 47 s of its 77 s in exact forward substitution (33 s for one
  level of 6,753 retained nodes and three roots).
- Shared symbolic graphs replay exactly on their compact form. The retained subgraph of a request is laid out once as
  compressed rows over dense ranks (terminals in integral order, distinct coefficients of retained edges as dense
  local identifiers), instead of copying the reachable rules into ordered maps (`RawGraph::rules_of`) and expanding
  them with a fresh expander that hashed every integral and coefficient expression. Backward substitution adds every
  terminal's products in child order and forward substitution visits pending ranks in the expander's reverse
  post-order, so each coefficient sum receives the same terms in the same order: the rows equal the copied-rules
  replay atom for atom, in either direction.
  - Each distinct coefficient is specialized on the fiber once and shared by a declined modular attempt and the exact
    replay after it (before, both specialized it). Specialization, conversion, forward rows and the final atom
    conversion are shared with blocked and idle fit workers, each with variable maps and a field of its own.
  - The direction is planned on the same ranks with the adaptive plan's estimates and, up to 65,536 reachable nodes,
    its limits, choosing the same direction. Beyond that node limit, where the adaptive plan always substituted
    forward, backward is chosen unless it needs more than twice the priced forward products, more than 262,144
    simultaneously live entries or 32 million products. The planner's work is linear in the retained edges times the
    terminal words (31 ms on D186 `part0`).
  - Dumped D186 `part0` (190,855 rules, 132,988 retained nodes, 860 terminals, 184 targets): 50-53 s forward with
    the copied rules (10.5-12.3 s when forced backward) and +228-244 MB peak RSS; 6.8-7.6 s backward and +44-46 MB
    compact. Sixteen concurrent exact replays: 60 s and +5.3 GB before, 8.0 s and +1.5 GB now. D187 `part0`
    (31,853 retained nodes) 1.9-2.2 s and +55 MB to 1.2-1.3 s and +11 MB; D187 `06ce0523bd1f` (22,475) 4.4-4.9 s and
    +74 MB to 3.4-3.7 s and +20 MB. Rows of every direction, compact and copied, were identical on all of them.
  - A coefficient of a retained edge whose denominator vanishes on the fiber is reported as a degenerate
    fiber even if a serial forward replay would never have multiplied by it, as the modular attempt and the parallel
    forward replay already did.
- The adaptive exact-substitution planner prices unweighted forward visits below a non-constant edge as heavy, like
  visits carrying a non-constant start weight: an unweighted row starts from the constant one, but every value below
  such an edge carries its poles and degree. The upper bound of the early relative-products check prices every
  unweighted visit so when any retained edge is non-constant; the refinement propagates heaviness along the edges.
  Weighted plans, calibrated separately, are unchanged, and either direction returns the same rows.
  - On the 62 dumped D186/D187 replay graphs, every plan that went forward on the unpriced bound (backward products
    up to 5.3 times the forward visits) ran 1.2 to 35 times faster backward, with identical rows. Each now plans
    backward: D187 `8c07322c6b16` 50 s to 1.4 s per request, D186 `778fd6b877db-29` 20 s to 2.1 s, `085f016d02df`
    8 s to 0.9 s, `655a49405da7-2` 7 s to 1.0 s, `d54e36ae0558` 5.3 s to 0.6 s.
- A family's shared symbolic graph replays each request together with the request that followed it on earlier fibers
  (the next differential-closure round: derivatives of the basis after the targets), and serves that request from
  the joint replay. A target's row is its canonical flattening through the graph whichever targets replay with it,
  so each group's rows are those of its own replay; the joint replay is used only if the graph already covers the
  predicted request, and served only on the same graph snapshot (any extension in between replays the request
  again). A failed joint replay falls back to replaying the request alone.
  - On the dumped D187 graph `8c07322c6b16` the two requests (3 targets, then 20 derivatives, 7,045 shared nodes)
    replayed exactly in 54 s and 63 s; jointly in 2.3 s, with identical rows. Every joint replay of consecutive
    dumped requests matched the separate replays.
  - Table statistics count joint replays and the requests they served.
- Shared symbolic graphs choose between modular and exact replay from measured costs. Each family's graph remembers,
  per requested target set, the seconds of its last exact replay, of its last admitted modular replay, and the
  estimated seconds (planned proof work at 12 ns per unit, the reconstruction included) of a proof that admission
  declined. Until the exact replay has been timed, a proof may plan the fixed 2^22 work units as before; afterwards
  one is attempted only if estimated below 0.8 of the exact replay (or up to twice it once a modular replay of the
  set was measured faster), and modular replay, bounding included, is skipped once measured or estimated slower.
  Choosing a path never changes a result: an accepted modular replay is proven equal to the exact one.
  - On the dumped D187 graphs this admits the proofs of `8c07322c6b16` (projected 45 s against 78 s and 86 s exact)
    and `778fd6b877db-29` (18 s against 29 s), and skips the bounds of D186 part0 (a 271 s proof against 74 s
    exact) on every coordinate after the first.
  - Stage messages report a skipped modular replay and a declined proof's planned work; table statistics count
    skips.
- The deductive bounds of modular replay proofs count each prime of the edges' integer contents once. Contents are
  split into primes below 2^12 and one residual, and residuals of different coefficients share large primes (values
  of the same regulator polynomials, such as 79999 or 239999 at eps = 1/160000). As separate atoms, the node-wise
  minimum counted a shared prime once per residual holding it. Integer atoms are now refined into a pairwise coprime
  base: a remainder tree gives each atom's part shared with the others, only those parts are refined against each
  other, and every decomposition is multiplied back and checked before it is used (soundness only needs atoms to
  be integer polynomials whose product is the coefficient).
  - On the 47 dumped D186/D187 programs the proven height drops 15-50%, and the planned proof work with it (D187
    `8c07322c6b16`: 14,194 to 11,733 bits; `778fd6b877db-29`: 10,536 to 6,757; D186 part0: 121,972 to 68,274). The
    proven degree is unchanged. Refining takes at most 0.2 s, except 4 s on D186 part0's 28,178 integer atoms.
  - A measurement of the remaining bound: on the unit circle, `log2 |D_t|` is within 1% of its L1 bound on
    every graph and dominates the height (integer content and spurious polynomial atoms), while the graph's
    absolute-value sum is 50-5,000 bits. Ball arithmetic on the numerator can therefore not shorten these proofs.

- Sample workers that have finished their own coordinate evaluate the remaining sibling boundary families of
  coordinates still running in the same fit grid, and otherwise the native leaf work those coordinates offer. Near the
  end of a grid most workers used to sit idle while a few walked long sibling lists alone.
  - A recursive boundary offers each pass over its sibling families on a fit-scoped board. Its own thread claims
    siblings until none remain, then waits only for siblings that helpers have already started. Values are stored by
    key and processed in walk order, so results are bit-identical to a single-threaded walk. A failure stops further
    siblings from starting, and the first failure in walk order is returned; a panic resumes on the owning thread
    after every running sibling has finished.
  - Deadlock freedom: a worker helps only once every coordinate of the grid has started and only when no coordinate
    of its own is still running further down its stack; a sibling running on a helper walks its own siblings itself
    instead of offering them. Each helper evaluates one sibling at a time on a thread whose own coordinate has already
    released its working set.
- A recursive region boundary builds the infinity Frobenius basis at the full series order once instead of twice.
  The boundary plan is now made from an order-8 prefix of the basis, the full basis is built after the recursive
  children have run, and the constants are matched against it. Previously the full basis was built to plan the
  regions, released while the children ran, and rebuilt for matching.
  - A prefix plan is used only when it provably equals the complete basis's plan: every candidate the complete
    planner processes must be decided within the prefix, and every column the prefix cannot see must cost more than
    the last processed candidate. Any other boundary, and every non-recursive one, builds the full basis first as
    before. The full basis's plan is checked against the prefix plan before matching and re-collects on a mismatch.
  - Region orders, constants and values are bit-identical to planning from the full basis (tested on a three-mass
    sunset with prefixes of orders 0, 1, 2 and 8). On the instrumented D186/D187 fits, 91-92% of boundary plans
    were decided by an order-8 prefix.
- Ordinary Taylor charts screen uncertified trial steps instead of building the complete adaptive residual for them.
  When the chart's recurrence certificate cannot certify a trial disk and its width guard neither rejects nor accepts
  the trial, a trial that can still be halved is rejected as an accuracy failure; the halved step is checked against
  the same certificate. Each chart screens at most two trials, after which (and on its last trial step, for unbudgeted
  queries and for Padé candidates) the complete residual is built exactly as before.
  - Screening only rejects. Every accepted step still carries a certified whole-segment defect bound within its
    budget, and the endpoint, conditioning and state checks are unchanged, so a screened chart can only take a
    shorter step than before. Step sequences, and therefore values in their last digits, can differ.
  - On the first grid of a cold D187 fit, the complete residual was built for 1,258 trials and cost 507
    thread-seconds (0.40 s each), while the certificates themselves took under 1 ms per chart. D186 built it 703
    times for 246 thread-seconds.
- Taylor transport proposes each identity-coordinate chart's first step from the chart's own tail
  (`StepSizeStrategy::Predicted`, now the default in the library and the `rustflow` CLI). Over 99% of the rejected
  trials of the halving default failed the Taylor-tail predicate, which the chart's last six retained coefficients
  determine, and accepted steps sat between one half and all of the largest passing step.
  - The proposal is the largest step, within half the nearest-pole distance, at which every component's tail
    estimate (exactly as the acceptance check forms it) meets 2^-16 of its tolerance. The margin keeps the endpoint
    and whole-segment defects, which carry the derivative of the same tail, mostly within their budgets; at series
    orders of 140-170 it shortens steps by about 7%.
  - Acceptance is unchanged: every proposal passes the same tail, endpoint, whole-segment, conditioning and state
    checks, and a rejected proposal is halved exactly as under `Halving`. Shrinking by 3/4 instead let the
    large-cancellation regression in `tests/conditioning.rs` return a wrong value (as the optional `Bracketed`
    strategy does), because per-step conditioning does not follow gradual cancellation across many steps; halving
    keeps that error report.
  - `"predicted"` is accepted by `options.step_size_strategy`; `"halving"` and `"bracketed"` are unchanged.

  - At low series orders the six retained tail powers reach down towards the constant term, so the margin
    shortens predicted steps much more there; such transports may prefer `Halving`.

  Measured on cold 16-worker D186/D187 full fits (guard 0, order 80, `CPUQuota=1600%`, `MemoryMax=5e9`,
  `MemorySwapMax=0`) against the previous release, on a shared host whose load varied widely. The measured build also
  carried the bit-identical conditioning register kernels below, so chart, rejection and Taylor counts belong to this
  change alone, while the wall times include both:
  - D186 accepted charts fell from 106,005/113,936 (first/second grid) to 68,246/74,575, and rejected trials from
    121,776/141,163 to 3,791/4,585, with no Taylor-tail rejections. Taylor recurrences took 665/1180 thread-seconds
    instead of 1008/1605. The fit took 880 s (grids 534 s and 345 s), against 958 s (569 s and 388 s) for the
    previous release, with a 3.78 GB peak.
  - With a smaller, order-dependent margin (about 2^-9), D187 accepted charts fell from 95,051/102,878 to
    60,167/65,732.
  - A quarter-tolerance margin left 7,384/10,276 defect rejections in D186, costing 769/1315 thread-seconds: a
    rejected trial costs about ten accepted ones.
  - Coefficients agree with the sealed Cycle 3 fits to 43.3/43.5 digits at `eps^-1` and 34.2/34.2 at `eps^0`, as
    before, with 20 verified digits, and with the previous release's fits to 83-89 digits.
- Chart conditioning bounds are evaluated in reusable MPFR registers with bit-identical results. Every chart builds
  `ConditioningChart` and checks each trial step against it; both allocated a ball per Horner step and per perturbation.
  - The real and complex Horner evaluations of the coefficient-modulus polynomials replay the ball multiplier's corner
    products and the ball sum in registers. Non-uniform precisions and nonfinite values keep the allocating loop.
  - In-range dyadic perturbations of a chart's values use the same registers, and each check reuses its decimal
    tolerances instead of rebuilding `10^-d` per component.
  - All certified bounds, tolerances and comparisons are unchanged: unit tests compare the register evaluations with
    the allocating ones bit for bit, and cold D186/D187 fits produce byte-identical results.

  On cold 16-worker D186/D187 fits with predicted steps (same charts and rejections), relative to the unchanged Taylor
  recurrences on a loaded host, `ConditioningChart::new` fell from 0.135-0.147 to 0.055-0.062 of the Taylor time
  (about 2.4x faster), and trial conditioning checks from 0.25-0.29 to 0.16-0.18 (about 1.6x faster). In the D186
  fit that is about 135+202 to 71+141 thread-seconds for `new` (first/second grid, before load correction).
- Numerical Frobenius recurrences factor and solve each order's shifted residue system without rebuilding it, with
  bit-identical coefficients.
  - The order-independent parts of `shift I - a0` (block-order check, negated diagonal blocks, off-block
    predecessors) are prepared once per series. Each non-resonant order only adds its shift to the diagonal blocks and
    factors them, as `BlockSolve::new` on the rebuilt dense matrix did. Exact recurrences use the same hook.
  - Block solves and the polynomial-row right-hand sides keep their sums, products and quotients in reusable
    `numeric::kernel` registers, in the same order as the allocating loops, which remain the fallback for nonfinite or
    mixed-precision values.
  - Unit tests compare the prepared factorizations, register solves and register right-hand sides with the dense and
    generic ones bit for bit; cold D186/D187 fits are byte-identical to the previous commit.

  Relative to the unchanged Taylor recurrences of the same cold D186/D187 fits on a loaded host, block factorizations
  fell from 0.16-0.22 to 0.036-0.052 of the Taylor time (about 4.5x faster), block solves from 0.17-0.23 to
  0.09-0.13 (about 1.9x) and the right-hand sides from 0.24-0.49 to 0.18-0.36 (about 1.3x). Whole Frobenius
  evaluations fell from 0.97-1.37 to 0.62-0.93 of the Taylor time (about 1.5x faster).
- Concurrent coordinates of a fit wait less for one another's shared symbolic reduction graph builds, and those builds
  use their helpers better. Graphs, guards and values are unchanged.
  - A recursive boundary defers a sibling request whose family another worker is building and evaluates its other
    siblings first. It waits (and helps) only when every remaining sibling is busy. Matching uses the request order, so
    the visiting order changes no value.
  - Within a fit grid, coordinate `i` of `n` starts its sibling walk `i/n` of the way through the siblings, instead of at
    an eps-hashed offset that often started several coordinates on the same family.
  - Shared ray and sector searches no longer contend on Symbolica reference counts. Every polynomial clone writes the
    reference count of its shared context, and helpers searching with the builder's solver spent about a quarter of
    their time on that one cache line (`MultivariatePolynomial::replace`). A helper now searches with its own solver,
    built with the builder's configuration over its own copy of the family's sources (about 1.3 ms per copy, kept per
    helper slot for the fit, and about 0.6 ms per solver).
  - The root rows of a forward exact frontier expansion are shared with idle workers like leaf searches. The
    coefficients the rows can use are first converted once, in shared chunks, and the rows then read them without
    cloning, each helper with its own coefficient field. One dominant row still runs on one thread (in D186's part0
    graph, 32.5 s of the 47 s of row work).

  Measured on cold 16-worker D186/D187 full fits (guard 0, order 80, `CPUQuota=1600%`, `MemoryMax=5e9`,
  `MemorySwapMax=0`) on a shared host whose load varied from about 55 to 300, so walls vary by up to 40 s per grid
  between identical runs:
  - Deferral and spread starts alone took D186 from 965 s to 915 s and D187 from 1014 s to 973 s.
  - With every change, D186's part0 graph build fell from 160.6 s to 119-133 s; its parametric-ray stretches are about
    40% shorter. The final fits took 958 s (D186; grids 569 s and 388 s) and 1021 s (D187; 672 s and 348 s), with
    peaks of 3.82/4.01 GB, on a busier host. A paired D187 run on the same host state took 649 s for the first grid
    with the helper copies, against 659 s without them.
  - Results are byte-identical to the fits with deferral and spread starts alone, and agree with the sealed Cycle 3
    fits as before (43.3/43.5 digits at `eps^-1`, 34.2/34.2 at `eps^0`, 20 verified digits). Cold 16-worker D21 and
    D216 fits are bit-identical to the previous release.
  - Neither fit reaches 900 s. D187's first grid waits on single ray searches of 3-20 s each in a few boundary
    families, and D186's part0 build on one 32.5 s frontier row; no helper can split either.
- An automatic fit's peak memory no longer grows with recursion depth. Each worker held, on every ancestor flow,
  numerical working sets that its recursive children never read; a worker now holds them only for the active flow.
  - A region boundary releases the infinity Frobenius basis while its recursive children run and rebuilds it,
    deterministically at the same precision and order, before matching. Region orders are planned before the release.
    (Superseded above: the plan now comes from an order-8 prefix and the full basis is built once.)
    Constants, rebuilt bases and values are bit-identical to matching against a resident basis (tested).
  - The compiled auxiliary-mass transport system is built after the boundary constants instead of before them.
  - Freed allocator arenas are returned to the operating system between fit grids, while every sample worker is idle
    (glibc only).
  - A fit refinement whose profile already rises above the previous attempt's working digits now uses that profile.
    The extra 32 digits apply only when the profile does not rise, for example after a precision hint overtook it.
    Failed attempts still raise the precision as before. On the compact four-loop grids, the second attempt uses 116
    instead of 124 working digits; its values agree with 124-digit values to 80-85 digits.

  Measured on cold 16-worker D186/D187 full fits (guard 0, order 80, `CPUQuota=1600%`, `MemoryMax=5e9`,
  `MemorySwapMax=0`) against the previous release:
  - Peak cgroup memory fell from 5.52 GB to 3.77 GB (D186) and from 6.04 GB to 4.01 GB (D187). In D186's second grid
    alone (warm symbolic cache, same CPUs and time) the peak fell from 5.67 GB to 3.76 GB, and steady-state memory from
    about 5.5 GB to 2.9 GB.
  - Wall time went from 985 s to 965 s (D186) and from 1035 s to 1014 s (D187). The second grid took 354 s and 344 s,
    against 359 s and 348 s.
  - There were no retained outer starts, no endpoint retries and no reduction fallbacks. Coefficients agree with the
    sealed Cycle 3 production fits to 43.3/43.5 digits at `eps^-1` and 34.2/34.2 digits at `eps^0`, as before, and
    20 digits are verified. Cold 16-worker D21 and D216 fits are bit-identical to the previous release.
- A shared symbolic reduction graph build shares its independent leaf searches with the fit's otherwise idle threads.
  These are the denominator-ray searches of each parametric-rule wave and the sector batches of each `SectorReduced`
  wave (eight per wave).
  - Sample workers blocked on the build lock or a build permit help instead of sleeping, and idle threads of the sample
    pool help through queued helper jobs. No second thread pool is created.
  - The building thread claims items itself and waits only for helpers already running one, so a busy pool never
    stalls a build. Helpers take no other locks and run under the builder's cooperative budgets.
  - Results merge serially in item order, so graphs, guards and values are bit-identical to a serial build.
    Cancellation withdraws the share before returning.
  - Symmetry searches are not shared, since they take no measurable time.
  - Ray searches scale sublinearly. Concurrent RustRed domain searches contend on atomic reference counts of shared
    Symbolica polynomial contexts (`MultivariatePolynomial::replace`).

  Measured on cold single-coordinate D186/D187 runs (eps = 1/160000, guard 0, order 80, `CPUQuota=1600%`,
  `MemoryMax=5e9`), with 1 worker against 16:
  - D186's part0 graph build fell from 324 s to 161 s (parametric rules from 222 s to 68 s), and the coordinate from
    1310 s to 933 s. Peak cgroup memory went from 0.92 GB to 1.19 GB.
  - D187's part0 build fell from 81 s to 42 s, and the coordinate from 1067 s to 844 s. Peak memory went from 0.51 GB
    to 0.87 GB; most of that comes from the up to four concurrent family builds that 16 workers already allowed.
  - Graph statistics (D186 part0: 190,855 rules, 14,799 guards, 125,549 coefficients) and values are bit-identical
    across 1 and 16 workers and to the previous release. Cold 16-worker D21 and D216 fits are also bit-identical to the
    previous release.
- An ordinary auxiliary-mass solve matched by complete boundary regions now evaluates its infinity Frobenius basis at
  the transport precision, as the physical endpoint already was. A near-resonant recurrence can cancel tens of digits,
  and that basis feeds both the transported start and the nearer-match check. Boundary region data, recursive children
  and the constraint tolerances keep the evaluation precision. Providers that check their constants at the basis
  precision (one-loop, cut and test providers) are unchanged.

  Measured on D186/D187 (guard 0, order 80, two workers, same-time reruns against the previous release):
  - First attempt (eps = +-1/160000): D187 kept no outer start (was 6) and needed no endpoint retry (was 2). Its
    transport time per coordinate fell from 227 s and 235 s to 129 s and 130 s, and its process time from 1598 s to
    1323 s. D186 also kept no outer start (was 2), and its time stayed within noise (1586 s to 1576 s). Peak RSS
    changed from 0.98 GB to 1.01 GB (D186) and from 0.70 GB to 0.70 GB (D187).
  - Second attempt (eps = 1/900000): D187 kept no outer start (was 3) and needed no retry (was 1). Its transport time
    fell from 365 s to 219 s, and its process time from 1488 s to 1254 s. D186 transport fell from 218 s to 194 s
    (1474 s to 1401 s). Peak RSS went from 1.08 GB to 1.09 GB and from 0.74 GB to 0.80 GB.
  - Values agree with the previous release to 92 (D186) and 77 (D187) digits at the second attempt. At the first
    attempt, both releases agree with second-attempt references to the same 58.6 digits on D186. On D187 they agree to
    55.0 digits (this release) and 51.4 digits (previous release), so the first-attempt differences are the previous
    release's own error. The two releases' references agree with each other to 97 (D186) and 76 (D187) digits.
- The nearer infinity match of an ordinary auxiliary-mass solve is sized from its tolerance and retreats outward on
  failure. An order-N infinity series truncates at about `ratio^-(N+1)` at `ratio` times the outer source radius. The
  first matching radius is therefore `ceil(10^((local_digits + 6) / N))` source radii, at least 8 as before. It is
  lowered if its reference point would leave the guard-dominated exterior prefix of the contour. If the check fails
  there, up to four further radii, each four times farther out, are checked against the same refined basis before the
  outer start is retained. Both bases are evaluated with at least the transport precision, so rounding never uses up the
  tolerance digits, and accepted values carry the transport precision. The tolerances are unchanged. The stage message
  reports `after N outward retreats`, or how many nearer points were checked before the outer start was retained.

  Measured on D186/D187 (guard 0, order 80, two workers):
  - At the second fit attempt (eps = 1/900000), outer starts retained fell from 3 to 0 on D186 (two matches after two
    retreats) and from 6 to 3 on D187. Transport time fell from 234 s to 200 s and from 471 s to 354 s. Peak RSS is
    unchanged (1.06 GB and 0.75 GB). Values agree with the previous release to 86 and 89 digits.
  - At the first attempt (eps = +-1/160000), the sized ratio is 8 and the retained counts (2 and 6) are unchanged.
  - The D187 families still retained (23, 24 and 35 masters) are limited by the infinity basis itself. Their
    original-precision basis agrees with the refined one to only 61-66 digits at every radius from 72 to 3e10,
    against 77 required. The outer start is no more accurate. Their transports later fail the endpoint divergence
    check and retry with 76 more arithmetic digits.
  - Cold 16-worker D21 and D216 fits are bit-identical to the previous release.
  - Tightening the compact-grid fit guard to the exact `ceil((w-1) log10(1/r))` was measured and not adopted. It saves
    5 working digits but pushed D187's 24-master family over its endpoint divergence tolerance (1.5e-61 against
    1e-61). That added two 76-digit retries per D187 run and raised its peak RSS from 0.70 GB to 0.91 GB.

- Shared symbolic-regulator reduction graphs are stored compactly and replayed by certified modular arithmetic.
  - A graph interns each integral once (its id is its sorted rank), stores rules as flat compressed rows and each distinct
    coefficient once. The table footprint counts exactly these arrays. Conversion back for an extension search is
    lossless.
  - A replay of at least 128 retained nodes over at most one remaining variable runs as a straight-line program over
    62-bit primes. It evaluates eight points at a time with batch inversion and propagates forward or backward, whichever
    touches fewer edges. Entries are reconstructed by Newton interpolation and rational function reconstruction checked at
    held-back points, then lifted by CRT and rational reconstruction that must stay unchanged for one more prime. Finished
    rows are pruned, and the result is verified against two independent primes at fresh points, zero entries included.
    Anything else declines to the exact Q(eta) replay, and the replay stage message gives the reason.
  - At most `min(workers, 4)` builds run concurrently (was 8), and `malloc_trim` runs after builds of 10,000 rules (was
    20,000).

  Measured on the same guard-0, order-80 D186/D187 runs as above (two cold coordinates eps = +-1/160000 in one
  process, two workers):
  - D186: replay time per coordinate fell from 98-100 s to 14-16 s. The largest table fell from 327 MB to 65 MB, and the
    part0 graph from 224 MB to 31 MB. Its replay (191k reachable nodes, 116 primes, entries up to 3592 bits) fell from
    50 s to 10 s. Coordinates took 1401 s and 246 s (was 1471 s and 328 s), and peak RSS fell from 1.52 GB to 0.96 GB.
  - D187: replay time per coordinate fell from 100-101 s to 9 s, and the largest table from 156 MB to 46 MB. The slowest
    family (8c07322c6b16) fell from 82 s to 1.0 s per coordinate. Coordinates took 1294 s and 368 s (was 1336 s and
    441 s), and peak RSS fell from 0.84 GB to 0.70 GB.
  - Values are bit-identical to the previous release on both coordinates. Cross-check runs re-ran every replay exactly:
    all 1,959 replays (166 of them modular) were atom-for-atom identical, with no modular declines.

- Sampled native reductions share one raw symbolic-regulator reduction graph per family across a fit. The first coordinate
  that needs a family runs the native search with eps kept symbolic and keeps its rules unflattened, together with its
  guards and searched integrals. The search's own frontier pruning and support proofs specialize every coefficient exactly
  on that coordinate's fiber (homogenized eps = p/q, factorized and cancelled; witness probes pin eps modulo each prime),
  so nothing is flattened over (eps, eta). Every coordinate replays the graph on its own exact fiber:
  - guards and coefficient denominators are checked first, and a vanishing one falls back to a fresh sampled reduction;
  - each distinct coefficient is specialized once;
  - an unsearched surviving leaf (a cancellation on the searching fiber only) extends the graph instead of becoming a
    master;
  - a request whose integrals lack rules searches them again together, as a sampled request does, which keeps
    derivative-closure rounds of recursive boundary families closing.

  Builds are single-flight per family, bounded by `min(workers, 8)`, and run outside the sample pool. Sibling recursive
  requests are visited from an eps-dependent rotation. The table has an LRU 4 GiB budget, and glibc `malloc_trim` runs
  after large builds. The disk `symbolic_cache` key gains a `symbolic-dag-v1` suffix. See
  `docs/native-reduction-graphs.md`.

  Measured at guard 0, order 80, two cold coordinates eps = +-1/160000 in one process:
  - D186: 1411-1471 s + 328 s, against 1106-1559 s for every cold sampled coordinate. The root graph has 190,887 rules,
    1.0 M terms and 14,799 guards, takes 334-350 s to build and 50 s to replay, and the whole table is 327 MB. The second
    coordinate replays 183 families in 98 s with no fallback or extension search.
  - D187: 1335 s + 441 s, against 1041-1083 s.
  - Values agree to 82 digits with the previous sampled guard-0 values (first coordinate), and to 81 and 82 digits with
    a fresh sampled run (second coordinate).
  - Peak RSS for one process is 1.49 GB (D186) and 0.84 GB (D187), against 0.86 GB and 0.42 GB for one cold sampled
    coordinate. `malloc_trim` after the root build returns 109 MB (876 MB -> 767 MB) and lowers the peak by 22 MB.
  - 16-worker cold fits verify 20 digits with coefficients bit-identical to the sampled path. D21 takes 4.3-5.0 s
    instead of 5.8-6.8 s; D216 does not use graphs and is unchanged.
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
- Bound identity-coordinate Taylor charts by the singular points of the connection alone, not by guard roots (roots of
  declared nonzero domains, `exclude_polynomials`). The connection is analytic at a guard root, so every solution of
  `y' = A y` is too, and the Taylor radius is set by the singular points. Guard roots still restrict `plan_path`, endpoint
  placement, the outer infinity start and mapped coordinates, so the contour and its homotopy class are unchanged; every
  chart keeps its tail, residual, enclosure and conditioning certificates with the same tolerances. Tests: a guard root
  inside a chart no longer shortens it, a singular point next to a guard root still bounds it, and clustered singular
  points bound it by the nearest. Measured on the merged fit design (one CPU, all 16 samples): D186 transport charts
  1426 s -> 1407 s and D187 first-precision flows 1346 s -> 1336 s; no flow needed more local precision retries, and the
  values agree with the sealed references to `1.3e-30` (D187) and `5.7e-30` (D186) of the largest coefficient.
- Leave room for the nearer infinity match. A candidate needs its reference point, eight times farther out than the
  matching point, within an eighth of the outer start, so an outer start inflated by declared nonzero domains to between 2
  and 64 matching radii fitted none and the whole exterior was transported (D186 `L4 m35 2949`: entrance at 320 outer
  source radii, 162 charts per flow). Such a start now moves out on the same ray to 512 matching radii
  (`infinity_match::matching_room`), where the sized match and one outward retreat fit. The outer start keeps its source
  defect check and every candidate its full-tolerance checks; without an accepted candidate the transport starts at the
  farther point. Merged fit design, one CPU, all 16 samples: transport charts at the first precision D187 1240 s -> 1143 s
  and D186 1347 s -> 1154 s, local precision retries unchanged (16 and 0), values unchanged against the sealed references.
- Infinity-match room: only the nearer candidates move. When no candidate fits from the outer start (at the sized or
  a lowered ratio) and it lies 2 to 512 matching radii out, the candidates are planned from 512 matching radii on the
  same ray; the outer start keeps its own source-defect check and path, and when no candidate is accepted the
  transport starts there exactly as before. The first version moved the outer start itself, so a flow whose candidates
  were all rejected was transported from the farther point, where the absolute part of the chart budget,
  `tolerance * max(1, |y_i|)`, is a larger relative error for a decaying component (from 4096 instead of 100, `y =
  (x+1)^-10` lost 16 more digits at order 126); it also moved starts that already had a lowered-ratio candidate.
  `infinity_match::matching_room` now takes the path and declines any start with a candidate. Tests: the room window
  for ratios 8, 16 and 22; an engine-level sunset flow whose outer start a nonzero condition puts at 256 source
  radii, where rejecting every moved candidate gives the unmoved values bit for bit and an accepted one agrees to the
  requested digits; guard roots never change identity charts of a coupled system; roots of every stored
  denominator are singular points; the absolute budget of a decaying component from farther starts; the order rule
  against exact solutions at 20, 30 and 60 digits and orders 126 to 240.
- First attempt sized for divergent endpoint buckets. Before its boundary data, an ordinary evaluation estimates
  from the endpoint basis (working precision, projection order only) and the reduction weights the factor sums
  `F_b = sum |w f|` of each divergent bucket and `F_0` of the finite part with unit constants
  (`frobenius::divergent_factor_digits`), and starts with `ceil(log10(F_b / F_0) + e - w)` arithmetic guard digits
  when that is positive (`transport_profile::divergent_bucket_guard`; `e` the endpoint check digits, `w` the working
  digits). This is the check's own model: constants accurate to `10^-w` of the largest leave `10^-w c F_b` in the
  bucket against a ceiling of `10^-e max(scale, 1)` with `scale ~ c F_0`. The options only grow, no tolerance or
  target changes, and nothing is learned from earlier runs. The estimate never decides how an evaluation fails: a
  flow without masters, on another epsilon sample or with invalid options is not estimated, and a failed estimate
  leaves the first attempt unsized.
  - Cause, D187 family `7cd9`: every sample failed its endpoint check at the first attempt, 0.5 to 9.2 digits above
    the `10^-51` ceiling, and was retried with 76 arithmetic guard digits. The residue is set by the accuracy of the
    boundary data and recursive children at the evaluation precision (73 digits), amplified by bucket weights of
    about `eps^-5` at `eps ~ 2e-7` (`F_b / F_0` of 31 to 39 digits). A tighter transport check (+10 digits), more
    transport arithmetic (+13, +26, +40 digits) and endpoint arithmetic at +87 bits left it unchanged, and the
    family's starts are outside the infinity-match room window.
  - Guards chosen: `7cd9` 11 to 18 digits (the transport precision is unchanged while `w` plus the guard stays within
    the transport digits); `b551` 0 to 4 (it passed without them, about 10 digits under its ceiling); every other D187
    family and every D186 family 0.
  - One CPU, one sample (D187 `25a2`, D186 `258c`), the two binaries run concurrently on idle cores: D187 user CPU
    3409 s -> 2960 s, wall 58:04 -> 50:30, local precision retries 16 -> 0, peak 411 -> 409 MB, `7cd9` transport
    306.7 s -> 124.4 s (traced runs); D186 3364 s -> 3476 s with values bit for bit unchanged. The estimate's own
    time is 83.9 s on D186; on D187, 143.3 s of its 185.7 s is the endpoint preparation, which the evaluation then
    reuses (its own lookup took 0.0 s in all 3350 evaluations), 40.0 s the basis at the working precision and 2.4 s
    the factor sums. D187 values agree with the unsized run to `3.9e-49` (scaled by `max(1, |c|)`).
  - Tests: factor digits against a constant and a regulated sector (`10^40/eta + 3` gives `40 - log10 3`, the
    largest over targets and buckets, none without a pole); the guard rule at 20 + 53 digits; the scaleless sector
    with no masters still evaluates to zero.
- Automatic Taylor order: three terms per transport check digit instead of two, `max(series_order, min(3 * check
  digits, 240))` (order 180 at 20 digits, 210 at 30). A chart limited by its tail now reaches about `10^(-1/3)` of its
  convergence radius instead of `10^(-1/2)`; tolerances, certificates and scratch digits are unchanged. Merged fit
  design, one CPU, all 16 samples, against two terms per digit: charts 71545 -> 59267 (D187) and 63809 -> 50719 (D186),
  transport charts at the first precision 1240 s -> 1027 s and 1347 s -> 1238 s, user CPU 3635 s -> 3318 s and 3463 s ->
  3300 s, peak memory and local precision retries (16 and 0) unchanged. The values agree with the sealed references to
  `2.2e-29` (D187) and `6.6e-28` (D186) of the largest coefficient, against `1.3e-30` and `5.7e-30` with two terms: the
  certified 60 transport digits are unchanged, but longer charts leave less accuracy beyond them for the endpoint
  projection. Four terms (order 240) agreed to `3e-31` and `1e-31` but took 1137 s and 1319 s.
  - On the fixed-width Taylor kernel with the fit comparison two digits beyond the request (check 63 digits, order 189
    against 126), one CPU, all 16 samples: transport 1648 s -> 1386 s (D187) and 1392 s -> 1217 s (D186), charts 71924
    -> 60002 and 63705 -> 50989, user CPU 4438 s -> 4226 s and 4256 s -> 3960 s, local precision retries unchanged (16
    and 0); together with the guard-root radii and the infinity-match room, transport 1720 s -> 1386 s and 1552 s ->
    1217 s. Paired 16-worker production fits of D186/D187 without and with the three transport changes: 3083 -> 2998
    and 3493 -> 3275 CPU-s, wall 435 -> 448 s and 546 -> 558 s (within the load noise of a shared machine), peak memory
    3.19 -> 3.03 and 3.08 -> 3.03 GB; values agree with the sealed references to `4.6e-29` and `1.6e-30`.

### Added
- A fit reports the numerical paths it took in one progress line (`path_ledger`, "numerical paths: ..."), next to the memory governor's line and also when the fit fails: fixed-width and MPFR Taylor recurrences and sums (and why MPFR), chart residuals by the recurrence certificate or the rational residual chart, predicted proposals and first trials, full, streamed, declined and retained Frobenius bases, fixed-width and MPFR stream lanes, outer (checked to digits + 8) and nearer (checked to the transport tolerance) infinity starts, the largest region plan and its routing candidates, refined boundary matches, pivots at rounding noise, Feynman-parameter integrals and their repetitions, evaluation precision retries and the fate of ambiguous endpoint buckets. The counters only observe.
- The record of an automatic Laurent fit (`LaurentExpansion::epsilon_fit`, `EpsilonFitRecord`): the requested `epsilon_fit` design, the proven pole bound (`-2` per loop, deepened by the weights' epsilon valuations), the first window of a narrow design, the design that was accepted and every grid batch in order (`FitAttempt`: stage, nodes, radii, working digits, outcome). The `rustflow` CLI writes it as `epsilon_fit` next to `fit_window`, Python returns it as a dict from `LaurentExpansion.epsilon_fit`. A receipt now shows whether the pole depth `n` of `narrow:n` was confirmed or corrected; no existing field or value changes. `docs/epsilon-reconstruction.md` and `docs/usage.md` describe the narrow design, what `n` means and what too small and too large a depth cost.
  - Tests: `fit_design::tests::the_record_names_the_request_and_every_batch` (an accepted pair, two rejected pairs and the wide design, a failed batch), `a_requested_depth_beyond_the_bound_fits_every_power`, `tests/epsilon_fit_depth.rs` (a three-loop bouquet with an `epsilon^-3` pole in `d = 4 - 2 epsilon` under `narrow:1`, `narrow:2`, `narrow:3` and `narrow:5`: the same 20-digit series as the wide design, the corrected window and the record), and `tests/cli.rs::graph_results_record_the_requested_epsilon_fit_and_what_it_did` (the CLI record for `narrow:2`, `narrow:1` and `wide`; depths outside 1..64 are refused).
- `FlowOptions::memory_budget`: the memory budget of a sampled fit's heavy phases as a request option (the CLI's `options.memory_budget`, bytes or a size string such as `"512M"` or `"off"`; Python's `memory_budget` keyword, in bytes). It wins over `RUSTFLOW_MEMORY_BUDGET`, which keeps working for requests without it and must still be a size when set; without either the budget is 512 MiB, as before. The fit's record names the budget used and its source (`EpsilonFitRecord::memory_budget`, `epsilon_fit.memory_budget`: `request`, `environment` or `default`). The option is left out of the options' debug form (a hand-written `Debug` that is the derived form of every other field), so archived sample keys are unchanged and samples stored under one budget are found under another. `parse_memory_budget` is the size grammar of both.
  - Tests: `options::tests::the_debug_form_is_the_derived_form_without_the_memory_budget` (the debug form equals a derived mirror of the other fields, `{:?}` and `{:#?}`, for any budget), `governor::tests::a_requested_budget_wins_over_the_variable`, the governor's value tests now also check the recorded budget, and `tests/cli.rs::a_card_sets_the_memory_budget_and_wins_over_the_variable` (default, variable alone, card alone, card over variable, the same coefficients under each; refused card values and a malformed variable under a card budget).
- `first_fit_batch(pole_bound, last, options)` and the CLI command `rustflow fit-plan INPUT.json` (`loops`, optional `weight_pole_depth` and `last_epsilon_power`, the graph's `options`): the first grid batch an automatic fit would evaluate, as `FitBatch` (stage, nodes, radii, working digits; JSON as an entry of `epsilon_fit.attempts` without its outcome) with `samples()`, the samples it evaluates at once. A driver can size a fit's sample workers from it instead of assuming 16: at 20 digits the default design evaluates 16 samples at four loops, 20 at five, and `narrow:4` 24 at five. The fit builds its first batch with the same code (`narrow_spec`, `pair_digits`, `pair_grids`, `pair_record` and `wide_grid` are shared by the planner, the narrow pairs and the wide attempts); no grid, digit or value changes. Measured on the five-loop D2948 and D2947 (pinned build, three alternating runs each, no fit lock, load 130 to 170): 16 workers on 16 CPUs took 21.1 to 22.0 s and 47.8 to 50.3 s, 20 workers on the same 16 CPUs 19.6 to 20.3 s and 46.6 to 47.3 s, with the same coefficients and similar peaks. Docs that assumed 16 samples (the governor's module notes, the wide design's grids) now give the batch sizes.
  - Tests: `fit_design::tests::the_planned_first_batch_is_the_one_the_fit_evaluates` (four to seven loops, `narrow:1`, `narrow:2`, `narrow:4` and `wide`: the plan equals the record's first attempt and the evaluated batch; 16, 20, 24 and 20 samples for the four production cases), `tests/cli.rs::fit_plan_prints_the_first_batch_a_graph_fit_evaluates` (the plan equals the first attempt of a graph fit for three designs; four- and five-loop batches, a weight pole depth; refused inputs).
- Tests and notes of the epsilon fit above four loops. `docs/epsilon-reconstruction.md` ("Above four loops") records that no design parameter is tied to four loops, that the narrow design's assumed singularity `1/10` is the measured one at five loops (D2947: `|c_k/c_(k+1)|` converges to 0.1003) and the one Gamma functions of `l d/2` put at five and six loops (`1/6` at four, `1/14` at seven and eight), that the compact wide grids' `10^-0.8` is optimistic at five loops but gives the same 20-digit radius, and that from six loops (bound `-12`) the first narrow pair is rejected because the union fit cannot show its deepest omitted powers harmless, so the fit falls back to the wide design's legacy grids (correct values, several times the cost). Eight spare union nodes would keep six loops narrow but change the four-loop grids, so the constants stay. A union node count sized from a model of the union check, with the nearest singularity taken from the loop count and dimension, was tried and dropped: the model is about two digits optimistic (six loops at 25 and 30 digits, seven and eight at 20, still rejected) and fails five-loop pairs in use (`narrow:1` at 19, 23 or 26 digits, pairs to `epsilon^2`), so no threshold keeps the four- and five-loop grids and accepts seven and eight loops at once. The `n` too small section gives the measured cost of `narrow:1` on D121 (32 samples instead of 16, 1.7 s instead of 1.3 s, coefficients equal to `10^-89`).
  - Test (superseded by the union-retry test below): `fit_design::tests::deeper_pole_bounds_keep_their_values_and_five_loops_keeps_one_pair` (poles to `epsilon^-2` with a triple pole of the regulator at `1/6`, `1/10`, `1/10` and `1/14` for four to seven loops).
- Union retry of a narrow pair (`NarrowPair::union_retry`, `epsilon::singularity_digits`). From six loops (bound `-12`) the first narrow pair is rejected even when its omitted powers vanish: the union fit's own truncation of its deepest omitted powers, leaked into the window on the second grid, exceeds a quarter tolerance, and the rejection names the proven bound as its relevant power. When the deepest relevant power flagged by the union fit is the bound itself, the grids agreed on the window and every omitted power the union fit estimated is at or below the zero tolerance (its truncation, not a pole, explains them), the next pair repeats the window on more nodes, after any affordable widened pair and before the smaller radius and the wide design. Its node count is the fewest, at least two more per grid, whose modelled union check (the union fit's truncation through the exact aliases of all its nodes, times the second grid's leak, against a quarter tolerance; its window coefficients against the tolerance) passes with two digits to spare after adding how far the rejected pair's measured excess exceeded the model; its radius is sized for the nearest Gamma-function regulator singularity of the loop count and dimension (`1/(2l)` for odd `l D0`, `1/l` for even, nearest over `l <= L`, never farther than `1/10`: `1/14` at seven and eight loops in `d = 3 - 2 epsilon`). `fit_sample_grids` takes the loop count for it. The acceptance is unchanged, and first pairs use neither the model nor the loop count, so every first batch and every fit accepted at its first pair is unchanged. The record marks the retry: `FitStage::Narrow::union_retry`, `"union_retry": true` in the CLI and Python record (absent on other batches). On a synthetic triple singularity at `R` in `d = 3 - 2 epsilon` (10 to 40 digits, test margins), six loops (`R = 1/10`) take 44 samples instead of 88, seven (`1/14`) 52 to 56 instead of 92, eight (`1/14`) 56 to 64 instead of 120, every power correct to the requested digits; the two low-digit cases that accepted a widened pair before (six loops at 15 digits, seven at 10) are unchanged, as are all four- and five-loop fits. A pole at the bound above the zero tolerance is never retried. `docs/epsilon-reconstruction.md` ("Above four loops") gives the rule and the table.
  - Tests: `fit_design::tests::deeper_pole_bounds_keep_their_values_and_retry_the_union_from_six_loops` (four to eight loops: one pair at four and five, a rejected pair and an accepted union retry of 12 + 12, 14 + 14 and 18 + 18 nodes at six, seven and eight, the record's `union_retry` only on the retry), `a_genuine_pole_at_the_bound_is_never_retried_away` (a unit and a `10^-30` pole at `epsilon^-12`: the wide design, every coefficient correct), `the_planned_first_batch_is_the_one_the_fit_evaluates` (now four to eight loops, and the first batches of three to eight loops at 20 digits pinned to the values planned before the retry), `epsilon::narrow::tests::the_assumed_singularity_is_the_nearest_gamma_pole_within_one_tenth`, `a_union_retry_takes_the_nodes_its_modelled_union_fit_needs`.
- Opt-in transport trace: with `RUSTFLOW_TRANSPORT_TRACE=<dir>` every certified Taylor transport writes JSON lines
  (`transport-<pid>-<n>.jsonl`, one file per thread). Each chart records its centre, distance to the waypoint, nearest
  singular point and nearest guard root, the pole cap and tail prediction of its first proposal, the root-test radius of
  its last retained power, every trial with its compacted rejection reason, the accepted step, order, bits, conditioning
  digits and lost digits, and the time spent in coefficient generation, the recurrence certificate or rational residual
  chart, the conditioning chart, tails, point defects, whole-segment enclosures, conditioning checks and recertification.
  Engine flows add a tag (family, masters, loops, eps, precision), a set-up record (singular points, guard roots, nominal
  and matched infinity start, path, endpoint, check digits and orders) and every local precision retry.
  `CompiledSystem::singular_points` and `guard_roots` split `poles` at the new `source_poles` count. Nothing the solver
  computes or decides reads the trace.
- A test that a leaf lost to a false zero in both finite-field images is never returned as a master. A coefficient
  that is nonzero exactly but divisible by both primes of the raw build's images vanishes in both, so the support pass
  drops the leaf behind it and the build never searches it. From an independent review:
  `native::raw_support::tests::a_leaf_lost_to_both_images_is_reported_uncovered_by_replays` builds the graph such a
  build leaves (coefficients `2147483647*1000000007`, times `eps+3`, and `x/(eps-5)`) and replays it exactly and
  modularly with four substitution settings: the target that reaches the lost leaf is reported `Uncovered` with that
  leaf, which the table then searches as a direct target, and a target that does not reach it still replays. Not
  covered: a false zero inside a real build driven through `reduce_shared`'s extension loop, which would need a test
  hook to force one.
- Chart measurements on real production transports: `ode::transport_capture` writes and reads self-contained snapshots of one certified transport (exact source rows with their numeric parameter values and nonzero domains, boundary data, waypoints and the options that select the chart and its checks; nothing in the solver writes them unless a measurement build adds an explicit call to `write`), and the ignored test `ode::chart_bench::chart_split_on_captured_transports` replays a directory of them (`RUSTFLOW_CHART_CAPTURES`, `RUSTFLOW_CHART_REPS`) and times each accepted chart piece by piece on the thread CPU clock: row set-up, the MPFR and the fixed-width recurrence, the recurrence certificate, the conditioning chart and one complete trial, plus the whole transport with either generator. `RUSTFLOW_CHART_ONLY=kernel` (or `fixed`) repeats only that recurrence, for a clean profile of the generator.
- `RUSTFLOW_DAG_DUMP=<directory>` records every request a shared symbolic-graph backend receives, one JSON line per
  request in `<directory>/<family label>.jsonl`: the family (Symbolica atoms in their exported binary form, hex
  encoded), the native search options, the regulator fiber and the targets, with a time stamp. Nothing reads the
  record back and no search or replay depends on it; a failed write is ignored. The ignored test
  `reduction::symbolic_dag::bench::bench_dumped_requests` (`RUSTFLOW_DAG_BENCH=<file>.jsonl`, optionally
  `RUSTFLOW_DAG_BENCH_WORKERS` (16), `RUSTFLOW_DAG_BENCH_ALL`, `RUSTFLOW_DAG_BENCH_LIMIT`) replays one family's
  distinct requests in time order through a fresh table whose idle helper pool stands in for the blocked sample
  workers, each fiber with its own session memo, and prints time-stamped progress: the builds of a production fit
  can be timed and compared without the fit.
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
