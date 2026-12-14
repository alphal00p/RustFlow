# A 109-master auxiliary-mass-flow system at 640 bits: where the kernel spends its time

`examples/s251_flow.rs` loads an external system `dY/deta = A(eta, e) Y` (109 masters, 2153
nonzero entries, numerator degree up to 66 and denominator degree up to 72 in `eta`, rational
in the regulator `e` with integers of up to 5338 bits) into an `AlgebraicKinematicSystem`.
`e` is a second variable with a zero derivative matrix that every path holds fixed, so one exact
preparation serves every value of the regulator.

## Measurements (one thread unless stated, EPYC host, release build)

| Stage | CPU s | Wall s | Notes |
| --- | ---: | ---: | --- |
| parse the system | 4.4 | 4.5 | 142 MB of exact rationals |
| `prepare_connection`, 8 workers | 34.5 | 25.1 | 62 irreducible factors, 96,582 numerator terms |
| `to_bytes` | 0.32 | 0.32 | 56.3 MB; `from_bytes` 0.31 s, kernel 0.003 s; bytes of the reloaded connection identical |
| one step of the reference route (eta from -426.6i to -286.5i), 30 + 10 digits | 128 | 129 | 3 charts + 3 rejected, 508 bits after one escalation |
| of which `Pullback` (`Segment::new_gaussian`) | | 104 | one segment |
| of which `KernelSeries` / `Recurrence` / checks | | 13.1 / 10.4 / 1.5 | 5 calls each |
| the same step, 16 + 4 digits | 114 | 117 | `Pullback` 102 s |
| the same step, 178 + 10 digits (641 bits), order 470 | > 568 | > 568 | stopped before the step completed |
| reference route A to its 20th node, 641 bits | > 891 | 900 | time limit, no checkpoint |

The reference implementation (row-LCM form, GMP fixed point) transports the whole route A, 89
steps, in 430 CPU s at 640 bits.

## Two costs

**1. The exact restriction of every segment (`Segment::new_gaussian`).** Every coordinate of
both ends shares one denominator `q`. The regulator point is a Gaussian dyadic rational with
numerators over `2^640` (`2^896` for the 896-bit profile), so `q` is about `2^700` and every
restricted polynomial is formed as `q^D p(x(l))`, with `D` the total degree, about 80: its integer
coefficients have about 56,000 bits before the conjugates of complex factors multiply the
numerators. This costs 100 s for every segment, whatever the precision of the transport,
and every monodromy loop has 18 segments.

**2. The dense recurrence above 508 bits.** A chart forms the series of all 2153 entries to the
Taylor order `K` and runs `(k + 1) Y_(k+1) = sum_l A_l Y_(k-l)`: `O(nnz K^2)` multiplications,
about `2 * 10^8` at `K = 470`, in MPFR numbers beyond 508 bits. The row form
`q_i(m) Y_i'(m) = sum_j p_ij(m) Y_j(m)` with polynomial `q_i`, `p_ij` costs
`O(K * sum deg)` instead (the reference counts 43,232 products per order, about
`2 * 10^7` at `K = 470`).

## Improvement 1: denominators per coordinate in the restriction (design)

Give every variable its own denominator and stop homogenizing by the total degree:

```rust,ignore
// segment.rs
struct GaussianLines {
    /// q_v of every variable: lcm of the denominators of its start and direction.
    scales: Vec<Integer>,
    monomials: Vec<GaussianLine>,
    /// Exponent of every variable in every tabulated monomial.
    exponents: Vec<Vec<u16>>,
}

impl GaussianLines {
    /// `S_p p(x(l))` with `S_p = prod_v q_v^(deg_v p)`, the degrees taken per variable.
    fn line(&self, connection: &ExactConnection, p: &Polynomial) -> (GaussianLine, Vec<u16>);
}

pub(crate) struct LineNumerator {
    pub(crate) coefficients: Vec<Integer>,
    pub(crate) imaginary: Vec<Integer>,
    /// Replaces `power`: the exact positive rational that multiplies the term,
    /// `prod_v q_v^(e_v)` with signed exponents.
    pub(crate) scale: Vec<i64>,
}
```

A constant coordinate (zero direction, here `e`) then contributes `q_e^(deg_e p)` with
`deg_e p <= 9`, not `q^D`, and a moving coordinate with a binary64 value contributes a 50-bit
denominator. Factors are normalized to one at every chart center, so their constants cancel;
only the numerators carry the scale, which `series.rs` (`term.constant * q^power`, line 601),
`prepared.rs` (line 411) read. The coefficients shrink
from about 56,000 to about 10,000 bits, and the restriction by an estimated factor of 20 to 50.

Tests to add (`segment_tests.rs`): restriction with one constant and one moving Gaussian
coordinate against the substituted rational function at 20 random points (exact); the same
connection restricted with per-variable and with common denominators gives the same entries
(exact rational comparison); a real segment is unchanged to the last bit (the existing
`new` path); and a negative control: a wrong exponent in `scale` is caught by the exact
comparison. Benchmark target: the step above in under 10 s of `Pullback`, with bit-identical
transported values.

## Improvement 2: row-form recurrence above 508 bits (design)

For charts in MPFR arithmetic, compute the solution's coefficients from the row form of every
row's common denominator (the exact data are already a product of shared irreducible factors),
and keep the entry series only for the error accounts, which are binary64. Target: under 5 s per
chart at 641 bits and order 470 for this system.

## Not in RustFlow: the regular part at the singular end point

`AlgebraicKernel` refuses a destination on a singular polynomial ("Singular end points are not
supported"). The reference extracts the value at `eta = 0` by four monodromy loops, a Vandermonde
projection onto the integer exponent class and one Taylor step of the regular part to the
singular point. The loops and the projection are ordinary transports and linear algebra
(`examples/s251_flow.rs`); the last step needs a kernel method that continues a solution known
to be regular at a singular end point:

```rust,ignore
impl AlgebraicKernel {
    /// The value at `destination`, a zero of singular polynomials, of the solution through
    /// `values` at `source`, which the caller asserts to be holomorphic at `destination`.
    /// One chart centered at `source` whose radius is the distance to the nearest *other*
    /// singular point; the series of the solution is summed to `order` terms and the call
    /// fails unless the last terms fall below the precision of `p`.
    pub fn regular_endpoint(&self, source: &Point, destination: &Point, values: &[ComplexFloat],
        p: Precision, order: usize, context: &RunContext) -> Result<RegularEndpoint>;
}
```

Its tests: `y' = (a/x) y + 1` style systems whose regular solution is known in closed form,
a solution with a nonzero singular component (must fail its tail test), and agreement with
the reference values at `eta = 0` within the precision.

## Symbolica

No missing Symbolica primitive was found: the exact preparation took 34 CPU s, and both costs
above are RustFlow's own integer and multiprecision arithmetic.

## Implemented, and what it measured

All three changes are in the library; the measurements are on the same host and system as above,
one thread, release build.

**Per-coordinate denominators** (`Segment::new_gaussian`). Every variable has its own denominator
`q_v` and a polynomial is scaled by `prod_v q_v^(deg_v p)`; numerators carry a vector of scale
exponents instead of one power of a common `q`. Real segments (`Segment::new`) keep one base and are
unchanged. The reference step at 30 + 10 digits: `Pullback` 104.1 s → 16.2 s, the whole step
128.0 → 35.8 CPU s, and the transported 109-vector is bit-identical to the one before the change
(109 of 109 components, same charts, rejections and error accounts). The target of 10 s is not
reached: the remaining cost is in the moving coordinate's powers and the conjugate products of complex
factors.

**Row-form recurrence** (`kernel/general/rows.rs`). Beyond 508 bits, for connections without roots,
every chart forms its solution series from `D_i(m) Y_i' = sum_j P_ij(m) Y_j` with 64 guard bits and
falls back to the dense recurrence when its sums cancel beyond them; `KernelDiagnostics` counts both.
A small system matches the closed form to 160 digits and the dense recurrence of the fixed-size
arithmetic to 110 digits. On this system the 641-bit step still does not finish in 300 s, nor a
520-bit step at order 120 in 150 s: above 508 bits the cost is dominated by something other than the
recurrence. Not yet located; the next step is a profile of one MPFR chart (`chart_series`, the error
accounts and the row-form construction).

**`AlgebraicKernel::regular_endpoint`**. One chart from the source with unit `destination - source`,
the row-form series summed at the destination, a geometric tail test and the differential defect against
the exact connection at the midpoint. It matches `y = k + sum (-1)^n x^(n+1)/(n+1-a)` at the regular
singular point `x = 0` to 170 digits, and refuses a solution with an `x^a` component and a source nearer
to another singular point than to the destination (`Error::Accuracy`). The tail bound continues the largest
coefficient of the series' last quarter and overestimates the remainder by up to the decay over that
quarter.

The routes A and B to `I0` at 640 and 896 bits were not run (the multiprecision charts above).
