# Physical helpers for the Higgs+jet systems

Callers that keep their own boundary bank for the two canonical Higgs+jet
systems (48 planar and 61 nonplanar masters) need the same physical
conventions as the library: which root sheet a point lies on, which stored
points can reach a target along a straight path, which data a portable bank
was made for, and whether a target is a valid boundary point. `gg_hg` exposes
these rules; nothing here changes the results of the existing interfaces.

Coordinates are `s`, `t` and `b = mH^2 / mV^2` in units `mV^2 = 1`, with
`u = b - s - t`. The crossings of a physical point are `(s, u, b)`, `(s, t, b)`,
`(u, t, b)` and `(t, s, b)`, as in `HiggsJetFormFactors::crossings`.

## Root sheets

`PluginFamilyKind::physical_root_sheets(s, t, b)` returns the physical (`+i0`)
sheet of every registered root at an exact rational point, in the order of the
root generators, without loading a system:

- a root whose radicand is `threshold - x` is on the sheet opposite to the
  principal square root exactly when `x > threshold`, for `x` in `s`, `t`
  (thresholds 0 and 1) and `b`, `u` (thresholds 0, 1 and 4);
- every other root is principal; for a negative radicand the principal root
  is `+i sqrt(|R|)`;
- a point where a radicand vanishes has no sheet (`Error::Unsupported`).

For the planar family this concerns `root1^2 = 4 - b` and `root2^2 = -b`, for
the nonplanar family also `root3^2 = -u` and `root7^2 = -t`. The rule is the
one `HiggsJetFormFactors::evaluate` enforces on every boundary it projects,
which now calls the same function. The table is derived once from the
authenticated `integral-systems.json`. `HiggsJetIntegralSystem::physical_root_germ`
returns the same sheets as the `RootGerm` of a loaded system, ready for
`CachedPoint::with_root_germ` and the transport calls.

## Chambers

A straight real path cannot cross a zero of a radicand or a letter.
`HiggsJetChamber` records the signs of `s`, `t`, `u` and of every radicand that
is linear in the coordinates: `b` and `4 - b` for both families, and for the
nonplanar family also `s - b` (radicand of `root5`) and `4 - b + s` (radicand
of `root6`). `PluginFamilyKind::chamber`, `HiggsJetChamber::of` and
`HiggsJetIntegralSystem::chamber` classify a point; a point on one of these
surfaces has no chamber (`Error::Unsupported`).

Equal chambers are necessary for a straight transport, not sufficient: the
transport still tests every singular surface exactly, including the nonlinear
radicands `root4^2` and `root8^2` and the nonlinear letters. In the crossings
`(u, t, b)` and `(t, s, b)` of physical points the sign of `4 - b + s` changes
where `|u|` or `|t|` equals `4 mV^2 - mH^2`; two points on different sides
cannot be joined, so a bank needs sources on both sides.

`HiggsJetIntegralSystem::evaluate` admits only sources in the chamber of the
destination. Before this change its policy compared the signs of `s`, `t`, `u`,
`b` and `4 - b` only. Its results are unchanged: the checked straight-path
admission of `evaluate_to` already rejected a nonplanar source across
`4 - b + s = 0` or `s = b` before ranking, and the chamber now rejects such a
source before the MPFR distance scan and the exact path admission, at the cost
of a few exact sign tests. Measured in the crossing `(u, t, b)` with the W mass
ratio: target `(-1, -152)`, source A at distance 0.7 across `4 - b + s = 0`,
source B at distance 0.854 in the target's chamber (A and B agree with the
target in every sign of the old policy). `evaluate_to` with a policy that
admits every source and the new `evaluate` both started from B after one
attempt (36.2 s and 36.4 s, the checked transport itself).

## Fingerprints and registered roots

`PLANAR_MATHEMATICAL_FINGERPRINT`, `NONPLANAR_MATHEMATICAL_FINGERPRINT` and
`PluginFamilyKind::mathematical_fingerprint` are the pinned certificates that
`HiggsJetIntegralSystem::mathematical_fingerprint` computes for the
authenticated data of this build. A portable bank can be checked against them
without loading a system; a test keeps the constants equal to the computed
values.

`PluginFamilyKind::registered_roots` lists the roots as text (name and
radicand) without loading a system, `HiggsJetIntegralSystem::roots` as symbols
of the system's namespace with exact radicands. `gg_hg::data::get` returns the
authenticated text of any data file.

## Validating a target

`BoundaryIdentity::validate_point` is public. It performs the point check of
`CachedBoundary::validate` on a target before any transport: exact coordinates
of exactly the system variables, a root germ that names exactly the registered
roots and no branch point of them, and the identity's nonzero conditions.
Whether a path reaches the target is decided by the transport.

## Form factors

`HiggsJetFormFactors::from_systems(planar, nonplanar, namespace)` builds the
projector for two systems the caller has already loaded, so the projector no
longer has to load both systems again (`load` remains and does exactly that).
Both systems must be loaded in the projector's namespace.

The certified weights do not refer to the first nonplanar crossing `(s, u, b)`;
this is checked from the data when the projector is built and reported by
`uses_first_nonplanar_crossing`. `evaluate` then accepts the nonplanar
boundaries of the last three crossings alone, so the first nonplanar crossing
need not be transported at all. Four nonplanar boundaries are accepted as
before and give identical results.

## Tests

`tests/gg_hg_physical.rs` reproduces all 32 recorded germs of
`fixtures/gg-hg/full-systems.json` from the rule, checks the branch-point
errors, the fingerprints and registered roots against loaded systems, the
chambers of points on both sides of `4 - b + s = 0` and `s = b` together with
the kernel's refusal of straight paths between them, the target validation,
and the projector at the W point of the fixture with three and four nonplanar
boundaries against the exact projections of `projections.json`. A unit test in
`src/gg_hg/physical.rs` checks that every linear radicand of the data is a
chamber surface and every chamber surface beyond `s`, `t` and `u` a radicand.
