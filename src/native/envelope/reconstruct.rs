//! Direct `target -> leaf` rules of an envelope by functional reconstruction
//! over prime fields (A1-FR), instead of the exact replay of its formation
//! ([`exact_pivots`]) where that is cheaper or does not fit in memory.
//!
//! The exact replay forms every structural pivot over rational functions of
//! the parameters (on five-loop boxes 10^5 rules of 10^6..10^8 terms, ε
//! degrees near 100) although the targets reduce onto a few dozen leaves with
//! low-degree coefficients. Here the formation that the modular elimination
//! recorded is compiled once ([`Program`]: the pivots' columns, their uses
//! and their source rows) and replayed at many parameter points modulo
//! 62-bit primes, eight points per pass in Montgomery arithmetic
//! ([`Sampler`]: one pass runs the formation level by level on the caller's
//! thread and helpers of the fit's shared bound, then expands every target
//! onto its leaves, as the steps of one gang of threads started once per
//! pass, [`Steps`] on [`on_gang`]). The [`Support`] is
//! the leaves each target reaches with a nonzero value at eight random points
//! (a discovery pass); a target reaching another leaf with a nonzero value at
//! any later point, the verification's included, declines. Each
//! `(target, leaf)` coefficient (a slot of the support) is then rebuilt from
//! its values:
//!
//! * per prime ([`reconstruct_slot`]): Thiele interpolation in the inner
//!   parameter at each value of the outer one, the denominator made monic;
//!   Thiele in the outer parameter for every coefficient of those numerators
//!   and denominators; one common denominator; the content removed; the
//!   leading denominator term made one. One parameter: Thiele in it alone.
//! * across primes ([`Lift`]): the images combined by the Chinese remainder
//!   theorem and lifted to rationals by Wang's rational reconstruction; a
//!   slot is accepted when the next prime's image agrees with the lift. A
//!   prime whose image has another shape is unlucky for that slot. Later
//!   primes sample only the targets of slots still open, on the grid those
//!   need, and form only the pivots their expansions need
//!   ([`Program::needed`]).
//!
//! Every slot is then checked at eight fresh points modulo two fresh primes
//! below 2^61 against the compiled replay: no denominator may vanish there
//! and every value must agree (a disagreement among lifts the verification
//! alone was to confirm reopens them for another prime). The lifts are then
//! checked against the modular elimination itself ([`check_modular`]: its
//! expansion of each target at the box's modular point, modulo [`P`]). The
//! rules are only the targets' (`target = sum c_l leaf_l`), canonical over
//! `Z[params]`; each strictly descends in the solvers' order (checked), and
//! each nonconstant denominator's irreducible factors are its guards, a
//! subset of the exact replay's.
//!
//! When it runs ([`exact_or_reconstructed`], `RUSTFLOW_ENVELOPE_RECONSTRUCT`
//! = `auto`, the default): on a box whose exact replay is expensive (at least
//! [`MIN_STRUCTURAL`] structural pivots or [`MIN_WORK`] formation work) with
//! one or two parameters. A probe samples one line in each parameter
//! (points that become the first prime's grid), which gives the Thiele
//! lengths; the reconstruction is taken when its estimate is within its
//! limit ([`Cost`]): the exact replay's estimate (formation work and the
//! insertion of its rules), plus the symbolic graph's replays of those rules
//! that it saves up to a cap, or a larger cap when the exact replay's
//! estimated memory exceeds what the process may hold. Every estimate is
//! structural, so runs decide alike; only the runtime safety nets (the
//! wall-clock budget of a taken reconstruction and the admission of its
//! workers and samples by the process's resident memory) are not, and they
//! fall back to the exact replay. `force` takes it on every box, `off`
//! never. Any failure (degrees beyond the caps, a failed lift, verification
//! or check, the memory bound, the time budget, a modular structure that is
//! not generic) declines it with a stage line, and the exact replay runs as
//! before; when that would not fit, the box declines instead.

use super::*;
use std::ops::Range;
use rug::ops::RemRounding;
use std::sync::atomic::AtomicBool;

/// Points per pass.
const LANES: usize = 8;
type Lane = [u64; LANES];

/// Extra points every Thiele fraction must reproduce.
const CHECK: usize = 2;

/// Boxes below both bounds go to the exact replay without a probe (`auto`):
/// it forms them in well under a second.
pub(super) const MIN_STRUCTURAL: usize = 5_000;
pub(super) const MIN_WORK: u64 = 5_000_000;

/// The longest Thiele fraction in either parameter.
const MAX_THIELE: usize = 160;
/// The most grid points of one prime.
const MAX_GRID: usize = 40_000;
/// The most sampling primes.
const MAX_PRIMES: usize = 8;
/// Slots whose lines the probe follows at most (spread evenly).
const PROBE_SLOTS: usize = 16_384;
/// The most targets a probe pass expands.
const PROBE_TARGETS: usize = 256;
/// The tail of open functions, at most this share of them, that the
/// fresh-prime verification confirms instead of another sampling prime, if
/// each lift has at least `TAIL_MARGIN` bits to spare.
const TAIL_SHARE: f64 = 0.05;
const TAIL_MARGIN: u32 = 24;

// The cost model of `auto` ([`Cost`]), in wall seconds on the fit's workers,
// calibrated on 16 workers (D0247, D2603 and D0434 part0, D0247's and
// D0471's costliest boundary children).

/// The share of the fit's workers either path keeps busy.
const EFFICIENCY: f64 = 0.7;
/// The exact replay: CPU seconds per unit of formation work, and wall
/// seconds per structural term of the insertion that follows it (D0247
/// part0: 16 s for 6.62 M terms).
const EXACT_CPU_PER_WORK: f64 = 16e-6;
const INSERT_PER_TERM: f64 = 2.5e-6;
/// The exact replay's peak bytes per structural term, and the share of the
/// memory ceiling beyond which it is taken not to fit.
const EXACT_BYTES_PER_TERM: f64 = 800.0;
const EXACT_MEMORY_SHARE: f64 = 0.85;
/// The exact rules' downstream cost: the symbolic graph replays every
/// structural rule onto the box's leaves once per ε sample (16 in the five-
/// loop fits), at this many seconds per structural term and leaf. Measured
/// on 16 workers it ranges from 4e-8 (D0247 part0, η degrees <= 2) through
/// 2.6e-7 (D0471's `f92f844431bd`) and 1.6e-6 (D0247's `f85c23c6b166`) to
/// 3e-6..1.5e-5 (D0247's `efdc98c98956`, 52 to 645 s a replay): the cost
/// follows the rules' η degrees, which only the exact replay knows. The
/// value counts the savings on rules of the latter kind; the cap on them
/// ([`SPECULATIVE_SECS`]) bounds what a box with cheap replays can lose. The
/// reconstructed rules are only the targets', a term per target and leaf.
const REPLAYS: f64 = 16.0;
const REPLAY_PER_TERM_LEAF: f64 = 1e-6;
/// A reconstruction pass of eight points: CPU seconds per pivot entry of its
/// formation and of its targets' expansion, and wall seconds per formation
/// depth (starting and joining a heavy depth's threads, and its imbalance).
/// Fitted to the probe passes of D0247 part0 (0.82 s a pass), D0471's three
/// `f92f844431bd` boxes (0.28 to 0.56 s, 26 to 30 depths) and D2603 part0
/// (4.2 s, priced 5.4 s) on 16 workers.
const FORM_CPU_PER_ENTRY: f64 = 4.4e-8;
const EXPAND_CPU_PER_ENTRY: f64 = 1.2e-7;
const PASS_PER_DEPTH: f64 = 9.5e-3;
/// The primes a reconstruction is priced at.
const PRIMES_ESTIMATE: usize = 2;
/// The reconstruction is taken when its estimate is at most the exact
/// replay's; up to this many seconds when the downstream replays it saves
/// make up the difference; and up to [`FORCED_SECS`] when the exact replay
/// would not fit (beyond it the box declines, Review E2b H2).
const SPECULATIVE_SECS: f64 = 600.0;
const FORCED_SECS: f64 = 1_800.0;
/// A taken reconstruction declines once it has run this many times its
/// estimate and this many seconds longer (`auto`).
const BUDGET_FACTOR: f64 = 3.0;
const BUDGET_SLACK_SECS: f64 = 60.0;

// ---------------------------------------------------------------------------
// The switch.

/// `RUSTFLOW_ENVELOPE_RECONSTRUCT`: `auto` (default), `force` or `off`.
pub(super) const MODE_VARIABLE: &str = "RUSTFLOW_ENVELOPE_RECONSTRUCT";

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Mode {
    Auto,
    Force,
    Off,
}

#[cfg(test)]
thread_local! {
    pub(super) static TEST_MODE: std::cell::Cell<Option<Mode>> = const { std::cell::Cell::new(None) };
    pub(super) static TEST_FAULT: std::cell::Cell<Option<Fault>> = const { std::cell::Cell::new(None) };
    /// The probe's target limit (`PROBE_TARGETS`) on this thread.
    pub(super) static TEST_PROBE_TARGETS: std::cell::Cell<Option<usize>> = const { std::cell::Cell::new(None) };
    /// The tail share (`TAIL_SHARE`) on this thread.
    pub(super) static TEST_TAIL_SHARE: std::cell::Cell<Option<f64>> = const { std::cell::Cell::new(None) };
    /// The exact replay counts as not fitting in memory on this thread.
    pub(super) static TEST_MEMORY_FORCED: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// Exact replays (`exact_pivots`) this thread's envelopes ran.
    pub(super) static EXACT_REPLAYS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// The formation's inline bound ([`INLINE_WORK`]) on this thread.
    pub(super) static TEST_INLINE_WORK: std::cell::Cell<Option<u64>> = const { std::cell::Cell::new(None) };
    /// A digest of every pass's lanes on this thread (the passes' leader).
    pub(super) static PASS_DIGEST: std::cell::Cell<u64> = const { std::cell::Cell::new(0) };
    /// The fit's workers a reconstruction on this thread takes.
    pub(super) static TEST_WORKERS: std::cell::Cell<Option<usize>> = const { std::cell::Cell::new(None) };
}

/// The fit's workers of `cx`, or the tests' count on this thread.
fn fit_workers<const N: usize>(cx: &Context<'_, N>) -> usize {
    #[cfg(test)]
    if let Some(workers) = TEST_WORKERS.with(|c| c.get()) {
        return workers;
    }
    cx.workers
}

/// The most targets a probe pass expands.
fn probe_target_limit() -> usize {
    #[cfg(test)]
    if let Some(n) = TEST_PROBE_TARGETS.with(|c| c.get()) {
        return n;
    }
    PROBE_TARGETS
}

/// The share of functions the verification may confirm alone.
fn tail_share() -> f64 {
    #[cfg(test)]
    if let Some(share) = TEST_TAIL_SHARE.with(|c| c.get()) {
        return share;
    }
    TAIL_SHARE
}

/// Faults the tests inject on the calling thread.
#[cfg_attr(not(test), allow(dead_code))]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Fault {
    /// One lifted coefficient confirmed by a prime is off by one before the
    /// first verification.
    Verify,
    /// One lifted coefficient confirmed by the verification alone (the
    /// tail) is off by one before the first verification.
    VerifyTail,
    /// The probe's Thiele lengths exceed the cap.
    Degree,
    /// The discovery misses one leaf of a target.
    Support,
    /// As `Support`, but only the verification's passes flag the target
    /// reaching it.
    SupportLate,
    /// The second sampling prime divides a route row's denominator.
    RoutePrime,
    /// Every point of the second sampling prime fails.
    Unlucky,
    /// The samples never fit in memory.
    Held,
    /// The modular elimination's values of the first target are off by one.
    Modular,
    /// The discovery finds every target zero at its points.
    Zero,
}

#[cfg(test)]
fn fault(f: Fault) -> bool {
    TEST_FAULT.with(|c| c.get()) == Some(f)
}

#[cfg(not(test))]
fn fault(_: Fault) -> bool {
    false
}

fn parse_mode(value: Option<&str>) -> Result<Mode> {
    match value.map(str::trim) {
        None | Some("") | Some("auto") => Ok(Mode::Auto),
        Some("force") => Ok(Mode::Force),
        Some("off") => Ok(Mode::Off),
        Some(other) => Err(crate::Error::InvalidInput(format!(
            "{MODE_VARIABLE}={other:?} is not one of auto, force or off"
        ))),
    }
}

fn mode() -> Result<Mode> {
    #[cfg(test)]
    if let Some(mode) = TEST_MODE.with(|c| c.get()) {
        return Ok(mode);
    }
    parse_mode(std::env::var(MODE_VARIABLE).ok().as_deref())
}

// ---------------------------------------------------------------------------
// Arithmetic modulo one prime.

/// Arithmetic modulo an odd prime `q < 2^62` in canonical form.
#[derive(Clone, Copy, Debug)]
struct Zp {
    q: u64,
}

impl Zp {
    #[inline]
    fn mul(self, a: u64, b: u64) -> u64 {
        ((a as u128 * b as u128) % self.q as u128) as u64
    }
    #[inline]
    fn add(self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.q { s - self.q } else { s }
    }
    #[inline]
    fn sub(self, a: u64, b: u64) -> u64 {
        if a >= b { a - b } else { a + self.q - b }
    }
    #[inline]
    fn neg(self, a: u64) -> u64 {
        if a == 0 { 0 } else { self.q - a }
    }
    fn pow(self, mut a: u64, mut e: u64) -> u64 {
        let mut r = 1 % self.q;
        while e > 0 {
            if e & 1 == 1 {
                r = self.mul(r, a);
            }
            a = self.mul(a, a);
            e >>= 1;
        }
        r
    }
    /// `1 / a` for `a != 0` (extended Euclid).
    fn inv(self, a: u64) -> u64 {
        debug_assert!(a != 0 && a < self.q);
        let (mut r0, mut r1) = (self.q as i128, a as i128);
        let (mut t0, mut t1) = (0i128, 1i128);
        while r1 != 0 {
            let k = r0 / r1;
            (r0, r1) = (r1, r0 - k * r1);
            (t0, t1) = (t1, t0 - k * t1);
        }
        debug_assert_eq!(r0, 1);
        t0.rem_euclid(self.q as i128) as u64
    }
    fn signed(self, v: i64) -> u64 {
        (v as i128).rem_euclid(self.q as i128) as u64
    }
    fn integer(self, value: &Integer) -> u64 {
        match value {
            Integer::Single(n) => self.signed(*n),
            Integer::Double(n) => n.get().rem_euclid(self.q as i128) as u64,
            Integer::Large(r) => r.mod_u64(self.q),
        }
    }
    fn big(self, value: &rug::Integer) -> u64 {
        let q = rug::Integer::from(self.q);
        value.clone().rem_euc(&q).to_u64().expect("a residue below q")
    }
}

/// Montgomery arithmetic modulo an odd prime `q < 2^62` (the lanes): values
/// are `a 2^64 mod q`.
#[derive(Clone, Copy, Debug)]
struct Mont {
    q: u64,
    ninv: u64,
    r2: u64,
    one: u64,
}

impl Mont {
    fn new(q: u64) -> Self {
        assert!(q % 2 == 1 && q < 1 << 62, "a Montgomery prime is odd and below 2^62");
        // q q = 1 mod 8; each Newton step doubles the correct low bits.
        let mut x: u64 = q;
        for _ in 0..6 {
            x = x.wrapping_mul(2u64.wrapping_sub(q.wrapping_mul(x)));
        }
        let r = ((1u128 << 64) % q as u128) as u64;
        let r2 = ((r as u128 * r as u128) % q as u128) as u64;
        Mont {
            q,
            ninv: x.wrapping_neg(),
            r2,
            one: r,
        }
    }
    #[inline(always)]
    fn redc(self, t: u128) -> u64 {
        let m = (t as u64).wrapping_mul(self.ninv);
        let u = ((t + m as u128 * self.q as u128) >> 64) as u64;
        if u >= self.q { u - self.q } else { u }
    }
    #[inline(always)]
    fn mul(self, a: u64, b: u64) -> u64 {
        self.redc(a as u128 * b as u128)
    }
    #[inline(always)]
    fn add(self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.q { s - self.q } else { s }
    }
    #[inline(always)]
    fn sub(self, a: u64, b: u64) -> u64 {
        if a >= b { a - b } else { a + self.q - b }
    }
    fn to(self, a: u64) -> u64 {
        self.mul(a % self.q, self.r2)
    }
    fn from(self, a: u64) -> u64 {
        self.redc(a as u128)
    }
    fn pow(self, mut a: u64, mut e: u64) -> u64 {
        let mut r = self.one;
        while e > 0 {
            if e & 1 == 1 {
                r = self.mul(r, a);
            }
            a = self.mul(a, a);
            e >>= 1;
        }
        r
    }
    fn inv(self, a: u64) -> u64 {
        self.pow(a, self.q - 2)
    }
}

/// Deterministic Miller-Rabin for 64-bit integers.
fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for p in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n.is_multiple_of(p) {
            return n == p;
        }
    }
    let z = Zp { q: n };
    let (mut d, mut s) = (n - 1, 0);
    while d % 2 == 0 {
        d /= 2;
        s += 1;
    }
    'bases: for a in [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        let a = a % n;
        if a == 0 {
            continue;
        }
        let mut x = z.pow(a, d);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = z.mul(x, x);
            if x == n - 1 {
                continue 'bases;
            }
        }
        return false;
    }
    true
}

/// The primes below `top`, largest first.
struct Primes {
    next: u64,
}

impl Primes {
    fn below(top: u64) -> Self {
        Primes { next: top - 1 }
    }
}

impl Iterator for Primes {
    type Item = u64;
    fn next(&mut self) -> Option<u64> {
        while self.next > 3 {
            let n = self.next;
            self.next -= 1;
            if is_prime(n) {
                return Some(n);
            }
        }
        None
    }
}

/// The sampling primes (just below 2^62) and the verification primes (just
/// below the envelope's own prime 2^61 - 1): disjoint, all fresh.
fn sampling_primes() -> Primes {
    Primes::below(1 << 62)
}
fn verification_primes() -> Primes {
    Primes::below(P)
}

/// xorshift64*: the points.
struct Draw(u64);

impl Draw {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }
    /// A value in `[1, q)` not in `taken`.
    fn fresh(&mut self, q: u64, taken: &[u64]) -> u64 {
        loop {
            let v = self.next() % q;
            if v != 0 && !taken.contains(&v) {
                return v;
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Dense univariate polynomials modulo a prime (lowest degree first, trimmed).

fn trim(mut a: Vec<u64>) -> Vec<u64> {
    while a.last() == Some(&0) {
        a.pop();
    }
    a
}

fn padd(z: Zp, a: &[u64], b: &[u64]) -> Vec<u64> {
    let n = a.len().max(b.len());
    trim((0..n).map(|i| z.add(*a.get(i).unwrap_or(&0), *b.get(i).unwrap_or(&0))).collect())
}

fn pmul(z: Zp, a: &[u64], b: &[u64]) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        if x == 0 {
            continue;
        }
        for (j, &y) in b.iter().enumerate() {
            out[i + j] = z.add(out[i + j], z.mul(x, y));
        }
    }
    trim(out)
}

fn pscale(z: Zp, a: &[u64], c: u64) -> Vec<u64> {
    trim(a.iter().map(|&x| z.mul(x, c)).collect())
}

/// `(quotient, remainder)` of `a / b`, `b` nonzero.
fn pdivmod(z: Zp, a: &[u64], b: &[u64]) -> (Vec<u64>, Vec<u64>) {
    let mut r = a.to_vec();
    let lead = z.inv(*b.last().expect("a nonzero divisor"));
    let mut quotient = vec![0u64; (a.len() + 1).saturating_sub(b.len())];
    while r.len() >= b.len() && !r.is_empty() {
        let c = z.mul(*r.last().expect("nonempty"), lead);
        let k = r.len() - b.len();
        quotient[k] = c;
        for (i, &y) in b.iter().enumerate() {
            r[k + i] = z.sub(r[k + i], z.mul(c, y));
        }
        r = trim(r);
    }
    (trim(quotient), r)
}

fn pmonic(z: Zp, a: &[u64]) -> Vec<u64> {
    match a.last() {
        Some(&lead) => pscale(z, a, z.inv(lead)),
        None => Vec::new(),
    }
}

/// The monic gcd (`[]` if both are zero).
fn pgcd(z: Zp, a: &[u64], b: &[u64]) -> Vec<u64> {
    let (mut a, mut b) = (a.to_vec(), b.to_vec());
    while !b.is_empty() {
        let (_, r) = pdivmod(z, &a, &b);
        a = b;
        b = r;
    }
    pmonic(z, &a)
}

fn pexact(z: Zp, a: &[u64], b: &[u64]) -> Vec<u64> {
    let (q, r) = pdivmod(z, a, b);
    debug_assert!(r.is_empty(), "an exact division");
    q
}

// ---------------------------------------------------------------------------
// Thiele interpolation.

/// A Thiele continued fraction `a_0 + (x - x_0) / (a_1 + (x - x_1) / ...)`
/// grown point by point: a point it already reproduces counts towards
/// [`CHECK`]; another adds a coefficient (a point where that would divide by
/// zero, which random points meet with probability ~1/q, is skipped).
#[derive(Clone, Debug, Default)]
struct Thiele {
    nodes: Vec<u64>,
    a: Vec<u64>,
    agreed: usize,
    skipped: usize,
}

impl Thiele {
    fn eval(&self, z: Zp, x: u64) -> Option<u64> {
        let mut v = *self.a.last()?;
        for j in (0..self.a.len() - 1).rev() {
            if v == 0 {
                return None;
            }
            v = z.add(self.a[j], z.mul(z.sub(x, self.nodes[j]), z.inv(v)));
        }
        Some(v)
    }

    fn push(&mut self, z: Zp, x: u64, y: u64) {
        if !self.a.is_empty() && self.eval(z, x) == Some(y) {
            self.agreed += 1;
            return;
        }
        let mut r = y;
        for j in 0..self.a.len() {
            let d = z.sub(r, self.a[j]);
            if d == 0 {
                self.skipped += 1;
                return;
            }
            r = z.mul(z.sub(x, self.nodes[j]), z.inv(d));
        }
        if !self.a.is_empty() && r == 0 {
            self.skipped += 1;
            return;
        }
        self.agreed = 0;
        self.nodes.push(x);
        self.a.push(r);
    }

    fn converged(&self) -> bool {
        self.agreed >= CHECK
    }

    /// Points it needs: its nodes and the checks.
    fn points(&self) -> usize {
        self.nodes.len() + CHECK
    }

    /// The fraction as `(numerator, denominator)` in lowest terms, the
    /// denominator monic; zero is `([], [1])`.
    fn rational(&self, z: Zp) -> (Vec<u64>, Vec<u64>) {
        let Some(&last) = self.a.last() else { return (Vec::new(), vec![1]) };
        let (mut p, mut d) = (trim(vec![last]), vec![1u64]);
        for j in (0..self.a.len() - 1).rev() {
            // a_j + (x - x_j) / (p / d) = (a_j p + (x - x_j) d) / p
            let next = padd(z, &pscale(z, &p, self.a[j]), &pmul(z, &[z.neg(self.nodes[j]), 1], &d));
            d = p;
            p = next;
        }
        if p.is_empty() {
            return (Vec::new(), vec![1]);
        }
        let g = pgcd(z, &p, &d);
        if g.len() > 1 {
            p = pexact(z, &p, &g);
            d = pexact(z, &d, &g);
        }
        let lead = z.inv(*d.last().expect("a nonzero denominator"));
        (pscale(z, &p, lead), pscale(z, &d, lead))
    }
}

/// Push `points` (abscissa and the values by slot), in order, onto every
/// unconverged line of `lines`, line `i` taking slot `probe[i]`, the lines
/// in chunks on up to `workers` threads ([`par_map`]): a push costs
/// O(length) modular inversions, and a probe follows up to [`PROBE_SLOTS`]
/// lines (E4: on one thread its passes took 4 to 7 s on D2603's formations
/// of about 9,000 rows, most of it here). Each line sees the pushes a
/// sequential loop gives it.
fn push_lines(
    lines: &mut [Thiele],
    probe: &[usize],
    points: &[(u64, &[u64])],
    z: Zp,
    workers: usize,
    check: &(dyn Fn() -> Result<()> + Sync),
) -> Result<()> {
    push_lines_observed(lines, probe, points, z, workers, check, &|_| {})
}

/// The lines [`push_lines`] pushes in one chunk.
const PUSH_CHUNK: usize = 128;

/// [`push_lines`], calling `taken(c)` on the thread that takes chunk `c`
/// before it pushes that chunk's lines (the test of the threads observes
/// it).
fn push_lines_observed(
    lines: &mut [Thiele],
    probe: &[usize],
    points: &[(u64, &[u64])],
    z: Zp,
    workers: usize,
    check: &(dyn Fn() -> Result<()> + Sync),
    taken: &(dyn Fn(usize) + Sync),
) -> Result<()> {
    const CHUNK: usize = PUSH_CHUNK;
    let n = lines.len().min(probe.len());
    if n == 0 || points.is_empty() {
        return Ok(());
    }
    let shared = Shared::new(&mut lines[..n]);
    par_map(workers, n.div_ceil(CHUNK), check, &|c| {
        taken(c);
        let range = c * CHUNK..((c + 1) * CHUNK).min(n);
        // SAFETY: each chunk of lines is pushed by the one thread that
        // took its index.
        let chunk = unsafe { shared.range_mut(range.clone()) };
        for (line, &s) in chunk.iter_mut().zip(&probe[range]) {
            for &(x, values) in points {
                if !line.converged() {
                    line.push(z, x, values[s]);
                }
            }
        }
    })?;
    Ok(())
}

/// Thiele through `points` in order: the fraction, if it converged.
fn thiele(z: Zp, points: impl IntoIterator<Item = (u64, u64)>) -> Option<Thiele> {
    let mut t = Thiele::default();
    for (x, y) in points {
        t.push(z, x, y);
        if t.converged() {
            return Some(t);
        }
    }
    None
}

// ---------------------------------------------------------------------------
// One slot's image modulo one prime.

/// A coefficient's image modulo one prime in normal form: its numerator and
/// denominator terms `(side, exponents by parameter, value)` (side 0 the
/// numerator), sorted, the denominator's leading term (highest inner degree,
/// then highest outer degree) one; and the grid it needed, in outer and
/// inner points.
#[derive(Clone, Debug, PartialEq, Eq)]
struct Image {
    terms: Vec<(u8, [u16; 2], u64)>,
    outer_points: usize,
    inner_points: usize,
}

impl Image {
    fn zero() -> Self {
        Image {
            terms: vec![(1, [0, 0], 1)],
            outer_points: CHECK + 1,
            inner_points: CHECK + 1,
        }
    }
    fn shape(&self) -> impl Iterator<Item = (u8, [u16; 2])> + '_ {
        self.terms.iter().map(|(s, e, _)| (*s, *e))
    }
}

/// Why a slot has no image modulo a prime yet.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Need {
    /// More values of the outer parameter.
    Outer,
    /// More values of the inner parameter.
    Inner,
}

/// A prime's grid: the values of each parameter (one value, unused, for the
/// second of a single parameter), and the slot values at the grid points
/// sampled so far, keyed by their value indices.
struct Grid {
    z: Zp,
    values: [Vec<u64>; 2],
    samples: HashMap<[u16; 2], Vec<u64>>,
    /// Points whose replay failed (a lead vanished there).
    failed: HashSet<[u16; 2]>,
}

impl Grid {
    fn new(q: u64, univariate: bool) -> Self {
        Grid {
            z: Zp { q },
            values: [Vec::new(), if univariate { vec![0] } else { Vec::new() }],
            samples: HashMap::new(),
            failed: HashSet::new(),
        }
    }

    /// The value of `slot` at outer index `i` and inner index `j`.
    fn value(&self, outer: usize, i: usize, j: usize, slot: usize) -> Option<u64> {
        let mut key = [0u16; 2];
        key[outer] = i as u16;
        key[1 - outer] = j as u16;
        self.samples.get(&key).map(|v| v[slot])
    }

    /// Grid keys not sampled nor failed.
    fn missing(&self) -> Vec<[u16; 2]> {
        let mut out = Vec::new();
        for i in 0..self.values[0].len() {
            for j in 0..self.values[1].len() {
                let key = [i as u16, j as u16];
                if !self.samples.contains_key(&key) && !self.failed.contains(&key) {
                    out.push(key);
                }
            }
        }
        out
    }

    /// The point of `key`.
    fn point(&self, key: [u16; 2]) -> [u64; 2] {
        [self.values[0][usize::from(key[0])], self.values[1][usize::from(key[1])]]
    }

    /// Grow parameter `p` to `count` distinct values.
    fn grow(&mut self, p: usize, count: usize, draw: &mut Draw) {
        while self.values[p].len() < count {
            let v = draw.fresh(self.z.q, &self.values[p]);
            self.values[p].push(v);
        }
    }

    /// Bytes one point's samples hold.
    fn point_bytes(slots: usize) -> usize {
        slots * 8 + 64
    }
}

/// The image of `slot` from `grid` (one parameter when `univariate`), or
/// what it lacks; `outer` is the outer parameter's index.
fn reconstruct_slot(grid: &Grid, slot: usize, univariate: bool, outer: usize) -> std::result::Result<Image, Need> {
    let z = grid.z;
    let inner = 1 - outer;
    let (xs, ys) = (&grid.values[outer], &grid.values[inner]);
    let at = |e_outer: usize, e_inner: usize| -> [u16; 2] {
        let mut e = [0u16; 2];
        e[outer] = e_outer as u16;
        if !univariate {
            e[inner] = e_inner as u16;
        }
        e
    };
    if univariate {
        let t = thiele(z, (0..xs.len()).filter_map(|i| Some((xs[i], grid.value(outer, i, 0, slot)?))))
            .ok_or(Need::Outer)?;
        let (n, d) = t.rational(z);
        let mut terms: Vec<(u8, [u16; 2], u64)> = Vec::new();
        for (k, &c) in n.iter().enumerate() {
            if c != 0 {
                terms.push((0, at(k, 0), c));
            }
        }
        for (k, &c) in d.iter().enumerate() {
            if c != 0 {
                terms.push((1, at(k, 0), c));
            }
        }
        terms.sort_unstable();
        return Ok(Image {
            terms,
            outer_points: t.points(),
            inner_points: 1,
        });
    }
    // Inner fractions at every outer value.
    let mut rows: Vec<Option<(Vec<u64>, Vec<u64>)>> = Vec::with_capacity(xs.len());
    let mut inner_points = 0usize;
    let mut inner_short = false;
    for i in 0..xs.len() {
        let t = thiele(z, (0..ys.len()).filter_map(|j| Some((ys[j], grid.value(outer, i, j, slot)?))));
        match t {
            Some(t) => {
                inner_points = inner_points.max(t.points());
                rows.push(Some(t.rational(z)));
            }
            None => {
                // Every inner value present yet no convergence: too few.
                if (0..ys.len()).all(|j| grid.value(outer, i, j, slot).is_some()) {
                    inner_short = true;
                }
                rows.push(None);
            }
        }
    }
    if inner_short {
        return Err(Need::Inner);
    }
    // The generic shape: the most terms in each (special outer values only
    // lose degree or cancel).
    let shape = rows
        .iter()
        .flatten()
        .fold((0usize, 0usize), |(n, d), (rn, rd)| (n.max(rn.len()), d.max(rd.len())));
    if shape.1 == 0 {
        return Err(Need::Outer);
    }
    let used: Vec<usize> = (0..rows.len())
        .filter(|&i| rows[i].as_ref().is_some_and(|(n, d)| n.len() == shape.0 && d.len() == shape.1))
        .collect();
    if shape.0 == 0 {
        // Zero at every outer value with a fraction.
        return if used.len() > CHECK { Ok(Image::zero()) } else { Err(Need::Outer) };
    }
    // Every coefficient but the denominator's (monic) leading one, as a
    // fraction in the outer parameter.
    let mut fractions: Vec<(Vec<u64>, Vec<u64>)> = Vec::with_capacity(shape.0 + shape.1 - 1);
    let mut outer_points = 0usize;
    for k in 0..shape.0 + shape.1 - 1 {
        let column = |i: usize| -> u64 {
            let (n, d) = rows[i].as_ref().expect("a used row");
            if k < shape.0 { n[k] } else { d[k - shape.0] }
        };
        let t = thiele(z, used.iter().map(|&i| (xs[i], column(i)))).ok_or(Need::Outer)?;
        outer_points = outer_points.max(t.points());
        fractions.push(t.rational(z));
    }
    // One denominator in the outer parameter.
    let mut lcm = vec![1u64];
    for (_, d) in &fractions {
        let g = pgcd(z, &lcm, d);
        lcm = pmonic(z, &pmul(z, &lcm, &pexact(z, d, &g)));
    }
    let mut polys: Vec<Vec<u64>> = fractions.iter().map(|(n, d)| pmul(z, n, &pexact(z, &lcm, d))).collect();
    polys.push(lcm);
    // The content in the outer parameter.
    let mut content: Vec<u64> = Vec::new();
    for p in &polys {
        if !p.is_empty() {
            content = if content.is_empty() { pmonic(z, p) } else { pgcd(z, &content, p) };
        }
    }
    if content.len() > 1 {
        for p in &mut polys {
            if !p.is_empty() {
                *p = pexact(z, p, &content);
            }
        }
    }
    let top = polys.last().expect("the leading denominator coefficient");
    let scale = z.inv(*top.last().expect("a nonzero leading coefficient"));
    let mut terms = Vec::new();
    for (k, p) in polys.iter().enumerate() {
        let (side, e_inner) = if k < shape.0 { (0u8, k) } else { (1u8, k - shape.0) };
        for (e_outer, &c) in p.iter().enumerate() {
            if c != 0 {
                terms.push((side, at(e_outer, e_inner), z.mul(c, scale)));
            }
        }
    }
    terms.sort_unstable();
    Ok(Image {
        terms,
        outer_points: outer_points + (xs.len() - used.len()),
        inner_points,
    })
}

// ---------------------------------------------------------------------------
// Across primes.

/// `r / s` with `r = a s mod m`, `|r|, s <= sqrt(m / 2)`, `gcd(r, s) = 1`
/// (Wang), if there is one.
fn wang(a: &rug::Integer, m: &rug::Integer) -> Option<rug::Rational> {
    let bound = rug::Integer::from(m >> 1u32).sqrt();
    let (mut r0, mut r1) = (m.clone(), a.clone().rem_euc(m));
    let (mut s0, mut s1) = (rug::Integer::new(), rug::Integer::from(1));
    while r1 > bound {
        let (k, r): (rug::Integer, rug::Integer) = r0.div_rem_floor_ref(&r1).into();
        r0 = std::mem::replace(&mut r1, r);
        let s = rug::Integer::from(&s0 - &k * &s1);
        s0 = std::mem::replace(&mut s1, s);
    }
    if s1 == 0 || s1.clone().abs() > bound || rug::Integer::from(r1.gcd_ref(&s1)) != 1 {
        return None;
    }
    if s1 < 0 {
        r1 = -r1;
        s1 = -s1;
    }
    Some(rug::Rational::from((r1, s1)))
}

/// `x = a mod m`, `x = b mod q` in `[0, m q)`.
fn crt(a: &rug::Integer, m: &rug::Integer, b: u64, q: u64) -> rug::Integer {
    let z = Zp { q };
    let t = z.mul(z.sub(b, z.big(a)), z.inv(z.big(m)));
    a + rug::Integer::from(m * t)
}

/// `r mod q`, if its denominator is not divisible by `q`.
fn rational_mod(z: Zp, r: &rug::Rational) -> Option<u64> {
    let d = z.big(r.denom());
    (d != 0).then(|| z.mul(z.big(r.numer()), z.inv(d)))
}

/// One slot lifted over the primes so far.
#[derive(Default)]
struct Lift {
    shape: Vec<(u8, [u16; 2])>,
    residues: Vec<rug::Integer>,
    modulus: rug::Integer,
    candidate: Option<Vec<rug::Rational>>,
    done: bool,
    primes: usize,
    /// The grid its last image needed.
    outer_points: usize,
    inner_points: usize,
}

impl Lift {
    fn restart(&mut self, image: &Image, q: u64) {
        self.shape = image.shape().collect();
        self.residues = image.terms.iter().map(|t| rug::Integer::from(t.2)).collect();
        self.modulus = rug::Integer::from(q);
        self.primes = 1;
        self.lift();
    }

    fn lift(&mut self) {
        self.candidate = self.residues.iter().map(|r| wang(r, &self.modulus)).collect();
    }

    /// The bits the modulus has to spare over the candidate: its size less
    /// one and the largest numerator and denominator sizes together. Wang's
    /// bound leaves residues that look random a margin near zero.
    fn margin(&self) -> Option<u32> {
        let need = self
            .candidate
            .as_ref()?
            .iter()
            .map(|r| r.numer().significant_bits() + r.denom().significant_bits())
            .max()
            .unwrap_or(0);
        self.modulus.significant_bits().checked_sub(1 + need)
    }

    /// Take `image` modulo `q`: accept the lift if it agrees, else combine.
    fn feed(&mut self, image: &Image, q: u64) {
        self.outer_points = image.outer_points;
        self.inner_points = image.inner_points;
        if self.shape.is_empty() {
            self.restart(image, q);
            return;
        }
        if !image.shape().eq(self.shape.iter().copied()) {
            // An unlucky prime has a smaller image: fewer terms, or the same
            // number of lower degree (a vanishing leading coefficient).
            let new_terms = image.terms.len();
            let bigger = new_terms > self.shape.len()
                || (new_terms == self.shape.len() && image.shape().gt(self.shape.iter().copied()));
            if bigger {
                self.restart(image, q);
            }
            return;
        }
        let z = Zp { q };
        if let Some(candidate) = &self.candidate
            && candidate
                .iter()
                .zip(&image.terms)
                .all(|(r, t)| rational_mod(z, r) == Some(t.2))
        {
            self.done = true;
            self.primes += 1;
            return;
        }
        for (r, t) in self.residues.iter_mut().zip(&image.terms) {
            *r = crt(r, &self.modulus, t.2, q);
        }
        self.modulus *= q;
        self.primes += 1;
        self.lift();
    }
}

/// A reconstructed slot over `Z`: numerator and denominator terms by
/// exponents, integer coefficients without a common factor.
#[derive(Clone, Debug)]
struct Lifted {
    numerator: Vec<([u16; 2], rug::Integer)>,
    denominator: Vec<([u16; 2], rug::Integer)>,
}

impl Lifted {
    fn new(shape: &[(u8, [u16; 2])], values: &[rug::Rational]) -> Self {
        let mut lcm = rug::Integer::from(1);
        for v in values {
            lcm.lcm_mut(v.denom());
        }
        let mut gcd = rug::Integer::new();
        let ints: Vec<rug::Integer> = values
            .iter()
            .map(|v| {
                let i: rug::Integer = v.numer() * rug::Integer::from(&lcm / v.denom());
                gcd.gcd_mut(&i);
                i
            })
            .collect();
        let mut out = Lifted {
            numerator: Vec::new(),
            denominator: Vec::new(),
        };
        for ((side, e), i) in shape.iter().zip(ints) {
            let i = if gcd > 1 { i / &gcd } else { i };
            if *side == 0 {
                out.numerator.push((*e, i));
            } else {
                out.denominator.push((*e, i));
            }
        }
        out
    }

    fn is_zero(&self) -> bool {
        self.numerator.is_empty()
    }

    /// Its value at `point` modulo `z.q`, if the denominator does not vanish.
    fn eval(&self, z: Zp, point: &[u64; 2]) -> Option<u64> {
        let side = |terms: &[([u16; 2], rug::Integer)]| {
            terms.iter().fold(0u64, |acc, (e, c)| {
                let mut v = z.big(c);
                for p in 0..2 {
                    if e[p] > 0 {
                        v = z.mul(v, z.pow(point[p], u64::from(e[p])));
                    }
                }
                z.add(acc, v)
            })
        };
        let d = side(&self.denominator);
        (d != 0).then(|| z.mul(side(&self.numerator), z.inv(d)))
    }

    fn bits(&self) -> u64 {
        self.numerator
            .iter()
            .chain(&self.denominator)
            .map(|(_, c)| u64::from(c.significant_bits()))
            .max()
            .unwrap_or(0)
    }
}

// ---------------------------------------------------------------------------
// Scoped workers.

/// A lifted integer as a coefficient of the exact polynomials.
fn symbolica_integer(value: &rug::Integer) -> Integer {
    value.to_i64().map_or_else(|| value.to_string().parse().expect("a decimal integer"), Integer::from)
}

/// No helpers to start: a call on its caller's thread alone.
struct Alone;

impl TopUp for Alone {
    fn top_up(&self) -> usize {
        0
    }
    fn started(&self) -> usize {
        0
    }
}

/// `body` on the calling thread and on up to `threads - 1` helper threads of
/// the process-wide envelope bound ([`with_helpers`]: the threads every
/// envelope replay and insertion of the fit share, so that concurrent calls
/// do not oversubscribe the fit's workers), returning once every one has:
/// the only place this module starts threads (Review E2b M2, L6). `workers`
/// is the call's admitted worker count, which caps `threads` and the call's
/// share of the bound at `workers - 1` helpers: every thread holds at most
/// one lane accumulator ([`Sampler::take`]), and only `workers` of them are
/// admitted. As many helpers as are free start at once, more as threads come
/// free (`body` calls [`TopUp::top_up`] while work remains), and each body
/// returns as soon as its queue is empty, so a helper never parks. A
/// helper's panic is resumed here. Returns the helpers started.
fn on_threads(threads: usize, workers: usize, body: &(dyn Fn(&dyn TopUp) + Sync)) -> usize {
    let ((), started) = on_gang(threads, workers, body, |top| body(top));
    started
}

/// [`on_threads`] with the calling thread's own body: `main` on the calling
/// thread, `helper` on each helper; `main`'s result and the helpers started.
/// The helpers must end once `main` has returned or unwound
/// ([`with_helpers`]).
fn on_gang<R>(
    threads: usize,
    workers: usize,
    helper: &(dyn Fn(&dyn TopUp) + Sync),
    main: impl FnOnce(&dyn TopUp) -> R,
) -> (R, usize) {
    let threads = threads.min(workers.max(1));
    if threads <= 1 {
        return (main(&Alone), 0);
    }
    with_helpers(threads - 1, workers, "envelope-fp", &|_, top| helper(top), main)
}

/// How long a thread waiting in [`Steps`] spins before it sleeps on a
/// condition variable: a step's wake-up then costs a futex call.
const SPIN: Duration = Duration::from_micros(50);

/// The steps of one pass on one gang of threads (E6.2): its formation
/// depths and its targets' expansion, in order, on the calling thread (the
/// leader) and on helpers of the shared bound started once for the whole
/// pass ([`on_gang`]), instead of a `std::thread::scope` per depth (Diag E6:
/// about 9.5 ms a depth on the loaded host, most of an `efdc` or `f92f` pass
/// of 30 to 66 depths, against about 0.05 s of CPU). Step `s` has `items[s]`
/// items and takes at most `threads[s]` threads (`threads[s] - 1` helper
/// seats); the leader opens a step once every item of the one before is
/// done, so a step reads what the steps before it wrote. Helpers wait
/// between steps (spinning for [`SPIN`], then asleep) and end with the
/// pass: they are never parked across anything but the pass's own steps.
/// Cancellation or an error (`Flags::stop`) and a helper's panic stop the
/// steps; the leader ends them as it returns or unwinds.
struct Steps<'s> {
    items: &'s [usize],
    threads: &'s [usize],
    chunks: Vec<usize>,
    next: Vec<AtomicUsize>,
    done: Vec<AtomicUsize>,
    seats: Vec<AtomicUsize>,
    /// Steps opened so far.
    opened: AtomicUsize,
    /// No step opens any more.
    ended: AtomicBool,
    /// A helper panicked.
    poisoned: AtomicBool,
    lock: Mutex<()>,
    /// Helpers sleep here until a step with seats opens or the steps end.
    wake: std::sync::Condvar,
    /// The leader sleeps here until a step's last item is done.
    finished: std::sync::Condvar,
}

impl<'s> Steps<'s> {
    fn new(items: &'s [usize], threads: &'s [usize]) -> Self {
        let n = items.len();
        Steps {
            items,
            threads,
            chunks: items
                .iter()
                .zip(threads)
                .map(|(&n, &t)| if t <= 1 { 256 } else { (n / (t * 16)).max(1) })
                .collect(),
            next: (0..n).map(|_| AtomicUsize::new(0)).collect(),
            done: (0..n).map(|_| AtomicUsize::new(0)).collect(),
            seats: threads.iter().map(|&t| AtomicUsize::new(t.saturating_sub(1))).collect(),
            opened: AtomicUsize::new(0),
            ended: AtomicBool::new(false),
            poisoned: AtomicBool::new(false),
            lock: Mutex::new(()),
            wake: std::sync::Condvar::new(),
            finished: std::sync::Condvar::new(),
        }
    }

    /// Wait until `ready`: spin for [`SPIN`], then sleep on `cv` (`ready`
    /// is checked under the lock its notifiers take, so no wake-up is lost).
    fn wait(&self, ready: &dyn Fn() -> bool, cv: &std::sync::Condvar) {
        let started = Instant::now();
        let mut spins = 0u32;
        while !ready() {
            spins = spins.wrapping_add(1);
            if spins % 64 != 0 || started.elapsed() < SPIN {
                std::hint::spin_loop();
                continue;
            }
            let mut guard = self.lock.lock().unwrap_or_else(|p| p.into_inner());
            while !ready() {
                guard = cv.wait(guard).unwrap_or_else(|p| p.into_inner());
            }
            return;
        }
    }

    fn notify(&self, cv: &std::sync::Condvar) {
        let _guard = self.lock.lock().unwrap_or_else(|p| p.into_inner());
        cv.notify_all();
    }

    fn stopped(&self, flags: &Flags) -> bool {
        flags.stop.load(Atomic::Acquire) || self.poisoned.load(Atomic::Acquire) || self.ended.load(Atomic::Acquire)
    }

    /// Take one of step `s`'s helper seats.
    fn seat(&self, s: usize) -> bool {
        self.seats[s].fetch_update(Atomic::AcqRel, Atomic::Acquire, |left| left.checked_sub(1)).is_ok()
    }

    /// Items of step `s` until none is left or the steps stop, a chunk at a
    /// time, checking for cancellation before each (`acc` taken from the
    /// sampler at the first chunk).
    fn work<const N: usize>(
        &self,
        s: usize,
        acc: &mut Option<LaneAcc>,
        top: &dyn TopUp,
        flags: &Flags,
        sampler: &Sampler<'_, N>,
        f: &(dyn Fn(&mut LaneAcc, usize, usize) + Sync),
    ) {
        let (n, chunk) = (self.items[s], self.chunks[s]);
        while !self.stopped(flags) {
            let start = self.next[s].fetch_add(chunk, Atomic::Relaxed);
            if start >= n {
                break;
            }
            if start + chunk < n && self.threads[s] > 1 {
                top.top_up();
            }
            if let Err(error) = (sampler.check)() {
                flags.fail(error);
                self.notify(&self.finished);
                break;
            }
            let end = (start + chunk).min(n);
            let acc = acc.get_or_insert_with(|| sampler.take());
            for i in start..end {
                f(acc, s, i);
            }
            if self.done[s].fetch_add(end - start, Atomic::AcqRel) + (end - start) == n {
                self.notify(&self.finished);
            }
        }
        // Stopped by whatever set the flag: the leader stops waiting for the
        // step's items left undone.
        if flags.stop.load(Atomic::Acquire) {
            self.notify(&self.finished);
        }
    }
}

/// Ends a [`Steps`] when its leader returns or unwinds.
struct EndSteps<'a, 's>(&'a Steps<'s>);

impl Drop for EndSteps<'_, '_> {
    fn drop(&mut self) {
        self.0.ended.store(true, Atomic::Release);
        self.0.notify(&self.0.wake);
        self.0.notify(&self.0.finished);
    }
}

/// Stops a [`Steps`] when a helper unwinds, so that its leader stops
/// waiting for the helper's items (the panic then resumes in the leader's
/// [`with_helpers`]).
struct PoisonSteps<'a, 's>(&'a Steps<'s>);

impl Drop for PoisonSteps<'_, '_> {
    fn drop(&mut self) {
        if std::thread::panicking() {
            self.0.poisoned.store(true, Atomic::Release);
            self.0.notify(&self.0.finished);
        }
    }
}

/// `f(i)` for `i in 0..n` on up to `workers` threads ([`on_threads`]),
/// checking `check` (cancellation) before every chunk; the results in order.
fn par_map<T: Send>(
    workers: usize,
    n: usize,
    check: &(dyn Fn() -> Result<()> + Sync),
    f: &(dyn Fn(usize) -> T + Sync),
) -> Result<Vec<T>> {
    let threads = workers.clamp(1, n.max(1));
    let chunk = if threads == 1 { 64 } else { (n / (threads * 8)).clamp(1, 1024) };
    let next = AtomicUsize::new(0);
    let stop = AtomicBool::new(false);
    let failed: Mutex<Option<crate::Error>> = Mutex::new(None);
    let parts: Mutex<Vec<Vec<(usize, T)>>> = Mutex::new(Vec::new());
    on_threads(threads, workers, &|top| {
        let mut out = Vec::new();
        while !stop.load(Atomic::Acquire) {
            let start = next.fetch_add(chunk, Atomic::Relaxed);
            if start >= n {
                break;
            }
            if start + chunk < n {
                top.top_up();
            }
            if let Err(error) = check() {
                stop.store(true, Atomic::Release);
                failed.lock().unwrap_or_else(|p| p.into_inner()).get_or_insert(error);
                break;
            }
            for i in start..(start + chunk).min(n) {
                out.push((i, f(i)));
            }
        }
        parts.lock().unwrap_or_else(|p| p.into_inner()).push(out);
    });
    if let Some(error) = failed.into_inner().unwrap_or_else(|p| p.into_inner()) {
        return Err(error);
    }
    let mut slots: Vec<Option<T>> = (0..n).map(|_| None).collect();
    for (i, t) in parts.into_inner().unwrap_or_else(|p| p.into_inner()).into_iter().flatten() {
        slots[i] = Some(t);
    }
    Ok(slots.into_iter().map(|s| s.expect("every item ran")).collect())
}

/// A buffer whose disjoint ranges several threads write (see the SAFETY
/// notes where it is used).
struct Shared<T> {
    ptr: *mut T,
    len: usize,
}

// SAFETY: a `Shared` only hands out ranges of a buffer that outlives it; its
// users never let two threads touch one range unless both only read.
unsafe impl<T: Send> Send for Shared<T> {}
unsafe impl<T: Send + Sync> Sync for Shared<T> {}

impl<T> Shared<T> {
    fn new(buffer: &mut [T]) -> Self {
        Shared {
            ptr: buffer.as_mut_ptr(),
            len: buffer.len(),
        }
    }
    /// SAFETY: no other thread reads or writes `range` while this lives.
    #[allow(clippy::mut_from_ref)]
    unsafe fn range_mut(&self, range: Range<usize>) -> &mut [T] {
        assert!(range.start <= range.end && range.end <= self.len);
        unsafe { std::slice::from_raw_parts_mut(self.ptr.add(range.start), range.len()) }
    }
    /// SAFETY: no thread writes `range` while this lives.
    unsafe fn range(&self, range: Range<usize>) -> &[T] {
        assert!(range.start <= range.end && range.end <= self.len);
        unsafe { std::slice::from_raw_parts(self.ptr.add(range.start), range.len()) }
    }
}

// ---------------------------------------------------------------------------
// The compiled formation.

/// The source of a formed pivot's row.
#[derive(Clone, Copy)]
enum Source {
    Seed { seed: u32, template: u16 },
    /// A symmetry route row, by index into [`Program::route_rows`].
    Route(u32),
}

/// The formation of a final box, compiled once: by position (modular row
/// order) each pivot's lead, the positions its formation subtracts (in that
/// order), its modular columns (lead first), its source row with the column
/// of every term, and the positions by formation depth.
struct Program {
    leads: Vec<u32>,
    uses_start: Vec<usize>,
    uses: Vec<u32>,
    starts: Vec<usize>,
    cols: Vec<u32>,
    /// Positions by depth (heaviest first) and each depth's work.
    levels: Vec<Vec<u32>>,
    level_work: Vec<u64>,
    /// By column: its position, or `u32::MAX`.
    position: Vec<u32>,
    sources: Vec<Source>,
    /// By position (seed rows): the row's terms as (term of the template,
    /// column), `u32::MAX` for a term without a modular column.
    terms_start: Vec<usize>,
    terms: Vec<(u32, u32)>,
    /// The leads of the route rows, and the rows once [`Program::routes`]
    /// built them.
    route_leads: Vec<u32>,
    route_rows: Vec<Vec<(u32, Exact)>>,
    /// Pivot entries a replay meets (the formations and their own).
    work: u64,
}

impl Program {
    /// The formation's structure, without its exact route rows: cheap next
    /// to them ([`Program::routes`]), so the cheap declines come first
    /// (Review E2b M3).
    fn new<const N: usize>(
        cx: &Context<'_, N>,
        state: &IncrementalEnvelope<N>,
        formation: &BTreeMap<u32, Vec<u32>>,
    ) -> std::result::Result<Self, String> {
        let mut leads: Vec<u32> = formation.keys().copied().collect();
        leads.sort_unstable_by_key(|&lead| state.row_of_pivot[lead as usize]);
        let mut position = vec![u32::MAX; state.unknowns()];
        for (k, &lead) in leads.iter().enumerate() {
            position[lead as usize] = k as u32;
        }
        let length = |lead: u32| state.table.get(lead).map_or(0, |(c, _)| c.len());
        let (mut uses_start, mut uses) = (Vec::with_capacity(leads.len() + 1), Vec::new());
        let (mut starts, mut cols) = (Vec::with_capacity(leads.len() + 1), Vec::new());
        let (mut terms_start, mut terms) = (Vec::with_capacity(leads.len() + 1), Vec::new());
        let mut depth = vec![0u32; leads.len()];
        let mut row_work = vec![0u64; leads.len()];
        let mut sources = Vec::with_capacity(leads.len());
        let mut route_leads = Vec::new();
        let mut work = 0u64;
        for (k, &lead) in leads.iter().enumerate() {
            uses_start.push(uses.len());
            let mut d = 0u32;
            let mut w = length(lead) as u64;
            for used in &formation[&lead] {
                let u = position[*used as usize];
                if u == u32::MAX || u as usize >= k {
                    return Err("a formation uses a pivot formed after it".into());
                }
                d = d.max(depth[u as usize] + 1);
                w += length(*used) as u64;
                uses.push(u);
            }
            depth[k] = d;
            row_work[k] = w;
            work += w;
            starts.push(cols.len());
            let (columns, _) = state.table.get(lead).expect("every formed lead has a pivot");
            cols.extend_from_slice(columns);
            terms_start.push(terms.len());
            let (seed, template) = state.origin[lead as usize];
            if template == ROUTE {
                sources.push(Source::Route(route_leads.len() as u32));
                route_leads.push(lead);
            } else {
                sources.push(Source::Seed { seed, template });
                let at = &state.seeds[seed as usize];
                for (ti, term) in cx.rows.templates[usize::from(template)].iter().enumerate() {
                    let mut powers = [0i16; N];
                    for axis in 0..N {
                        powers[axis] = term.fixed[axis].unwrap_or(at[axis] + term.offsets[axis]);
                    }
                    if cx.rows.zero.contains(&powers.map(|n| n > 0)) {
                        continue;
                    }
                    terms.push((ti as u32, state.ids.get(&powers).copied().unwrap_or(u32::MAX)));
                }
            }
        }
        uses_start.push(uses.len());
        starts.push(cols.len());
        terms_start.push(terms.len());
        let mut levels: Vec<Vec<u32>> = vec![Vec::new(); depth.iter().max().map_or(0, |d| *d as usize + 1)];
        for (k, &d) in depth.iter().enumerate() {
            levels[d as usize].push(k as u32);
        }
        let mut level_work = Vec::with_capacity(levels.len());
        for level in &mut levels {
            level.sort_unstable_by_key(|&k| std::cmp::Reverse(row_work[k as usize]));
            level_work.push(level.iter().map(|&k| row_work[k as usize]).sum());
        }
        Ok(Program {
            leads,
            uses_start,
            uses,
            starts,
            cols,
            levels,
            level_work,
            position,
            sources,
            terms_start,
            terms,
            route_leads,
            route_rows: Vec::new(),
            work,
        })
    }

    /// Build the exact route rows (the symmetry transports again) on
    /// `workers` threads, checking for cancellation; `Err` when one has a
    /// parameter-dependent denominator or does not transport.
    fn routes<const N: usize>(
        &mut self,
        cx: &Context<'_, N>,
        state: &IncrementalEnvelope<N>,
        exact: &ExactRows<'_, N>,
        workers: usize,
    ) -> Result<std::result::Result<(), String>> {
        (cx.check)()?;
        // Only these parts of the context are shared with the workers.
        let (routes, zero, leads) = (cx.routes, &cx.rows.zero, &self.route_leads);
        let rows = par_map(workers, leads.len(), cx.check, &|i| {
            let (seed, _) = state.origin[leads[i] as usize];
            let routes = routes.expect("route rows come from routes");
            exact.route_row(&state.ids, zero, routes, &state.orders, &state.routes[seed as usize].key())
        })?;
        let mut route_rows = Vec::with_capacity(rows.len());
        for row in rows {
            match row {
                Ok(row) => {
                    // The lanes evaluate route coefficients as polynomials
                    // over a constant denominator.
                    if row.iter().any(|(_, c)| c.as_rational().denominators.iter().any(|(b, _)| !b.is_constant())) {
                        return Ok(Err("a route row has a parameter-dependent denominator".into()));
                    }
                    route_rows.push(row);
                }
                Err(reason) => return Ok(Err(reason)),
            }
        }
        self.route_rows = route_rows;
        Ok(Ok(()))
    }
}

impl Program {
    /// The positions the expansions of the targets at `columns` need: their
    /// pivots, the pivots their tails reach and, recursively, every pivot
    /// those pivots' formations use.
    fn needed(&self, columns: impl IntoIterator<Item = u32>) -> Vec<bool> {
        let mut need = vec![false; self.leads.len()];
        let mut stack: Vec<u32> = columns
            .into_iter()
            .map(|c| self.position[c as usize])
            .filter(|&k| k != u32::MAX)
            .collect();
        while let Some(k) = stack.pop() {
            let k = k as usize;
            if std::mem::replace(&mut need[k], true) {
                continue;
            }
            stack.extend(self.uses[self.uses_start[k]..self.uses_start[k + 1]].iter().filter(|&&u| !need[u as usize]));
            for &c in &self.cols[self.starts[k] + 1..self.starts[k + 1]] {
                let u = self.position[c as usize];
                if u != u32::MAX && !need[u as usize] {
                    stack.push(u);
                }
            }
        }
        need
    }
}

/// The `(target, leaf)` coefficients a reconstruction rebuilds: by target
/// (with a pivot), the leaves its expansion reached with a nonzero value at
/// the discovery points, in column order. A target that reaches another leaf
/// with a nonzero value at a later point (verification included) declines
/// the reconstruction.
struct Support {
    targets: Vec<u32>,
    start: Vec<usize>,
    leaves: Vec<u32>,
    /// Distinct leaves.
    distinct: usize,
}

impl Support {
    /// The targets with a formed pivot (by column, once each), without
    /// leaves yet: known before the program is built (Review E2b M3).
    fn targets_of<const N: usize>(
        state: &IncrementalEnvelope<N>,
        formation: &BTreeMap<u32, Vec<u32>>,
        targets: &[[i16; N]],
    ) -> Self {
        let mut seen = HashSet::new();
        let mut out = Support {
            targets: Vec::new(),
            start: vec![0],
            leaves: Vec::new(),
            distinct: 0,
        };
        for target in targets {
            let Some(&c) = state.ids.get(target) else { continue };
            if !formation.contains_key(&c) || !seen.insert(c) {
                continue;
            }
            out.targets.push(c);
            out.start.push(0);
        }
        out
    }

    /// The targets `picks` (indices into these targets), without leaves.
    fn subset(&self, picks: &[usize]) -> Self {
        Support {
            targets: picks.iter().map(|&t| self.targets[t]).collect(),
            start: vec![0; picks.len() + 1],
            leaves: Vec::new(),
            distinct: 0,
        }
    }

    /// The leaves of target `t`.
    fn leaves_of(&self, t: usize) -> &[u32] {
        &self.leaves[self.start[t]..self.start[t + 1]]
    }

    /// These targets with `leaves[t]` (in column order) each.
    fn with_leaves(targets: Vec<u32>, leaves: Vec<Vec<u32>>) -> Self {
        let mut out = Support {
            targets,
            start: vec![0],
            leaves: Vec::new(),
            distinct: 0,
        };
        let mut distinct = HashSet::new();
        for list in leaves {
            distinct.extend(list.iter().copied());
            out.leaves.extend(list);
            out.start.push(out.leaves.len());
        }
        out.distinct = distinct.len();
        out
    }

    fn slots(&self) -> usize {
        self.leaves.len()
    }

    /// The target index of every slot.
    fn owners(&self) -> Vec<u32> {
        let mut out = Vec::with_capacity(self.slots());
        for t in 0..self.targets.len() {
            out.extend(std::iter::repeat_n(t as u32, self.start[t + 1] - self.start[t]));
        }
        out
    }
}

/// A monomial of a source term or route coefficient modulo one prime: its
/// coefficient (Montgomery form) and exponents of the seed's indices (by
/// axis) and of the parameters.
struct MonoQ {
    coefficient: u64,
    index: Vec<(u8, u16)>,
    params: Vec<(u8, u16)>,
}

/// The source rows and route rows of a program modulo one prime.
struct PrimeData {
    m: Mont,
    z: Zp,
    /// By template and term: its monomials.
    templates: Vec<Vec<Vec<MonoQ>>>,
    /// By route row: (column, monomials).
    routes: Vec<Vec<(u32, Vec<MonoQ>)>>,
    max_index: u16,
    max_param: Vec<u16>,
}

impl PrimeData {
    /// None when `q` is unlucky: it divides a route coefficient's
    /// denominator.
    fn new<const N: usize>(
        sources: &SourceSystem<N>,
        indices: &[usize; N],
        positions: &[usize],
        program: &Program,
        q: u64,
    ) -> Option<Self> {
        let (m, z) = (Mont::new(q), Zp { q });
        let mut max_index = 0u16;
        let mut max_param = vec![0u16; positions.len()];
        let templates = sources
            .rows()
            .iter()
            .map(|row| {
                row.iter()
                    .map(|term| {
                        (&term.coefficient)
                            .into_iter()
                            .map(|mono| {
                                let (mut index, mut params) = (Vec::new(), Vec::new());
                                for (v, &e) in mono.exponents.iter().enumerate() {
                                    if e == 0 {
                                        continue;
                                    }
                                    if let Some(axis) = indices.iter().position(|&i| i == v) {
                                        max_index = max_index.max(e);
                                        index.push((axis as u8, e));
                                    } else {
                                        let p = positions.iter().position(|&x| x == v).expect("a parameter");
                                        max_param[p] = max_param[p].max(e);
                                        params.push((p as u8, e));
                                    }
                                }
                                MonoQ {
                                    coefficient: m.to(z.integer(mono.coefficient)),
                                    index,
                                    params,
                                }
                            })
                            .collect()
                    })
                    .collect()
            })
            .collect();
        let mut routes = Vec::with_capacity(program.route_rows.len());
        for row in &program.route_rows {
            let mut entries = Vec::with_capacity(row.len());
            for (column, c) in row {
                let r = c.as_rational();
                let mut den = z.integer(&r.denom_coeff);
                for (base, power) in &r.denominators {
                    if !base.is_constant() {
                        return None;
                    }
                    den = z.mul(den, z.pow(z.integer(&base.get_constant()), *power as u64));
                }
                if den == 0 {
                    return None;
                }
                let scale = z.mul(z.integer(&r.numer_coeff), z.inv(den));
                let monomials = (&r.numerator)
                    .into_iter()
                    .map(|mono| {
                        let params: Vec<(u8, u16)> = mono
                            .exponents
                            .iter()
                            .enumerate()
                            .filter(|(_, e)| **e > 0)
                            .map(|(p, e)| (p as u8, *e))
                            .collect();
                        for &(p, e) in &params {
                            max_param[p as usize] = max_param[p as usize].max(e);
                        }
                        MonoQ {
                            coefficient: m.to(z.mul(z.integer(mono.coefficient), scale)),
                            index: Vec::new(),
                            params,
                        }
                    })
                    .collect();
                entries.push((*column, monomials));
            }
            routes.push(entries);
        }
        Some(PrimeData {
            m,
            z,
            templates,
            routes,
            max_index,
            max_param,
        })
    }
}

// ---------------------------------------------------------------------------
// The replay at eight points per pass.

/// A lane accumulator: values by column and the marks of the touched ones;
/// and the seed's index powers of the row it forms.
struct LaneAcc {
    vals: Vec<Lane>,
    marks: Accumulator,
    index: Vec<u64>,
}

impl LaneAcc {
    fn new(unknowns: usize) -> Self {
        LaneAcc {
            vals: vec![[0; LANES]; unknowns],
            marks: Accumulator::new(unknowns),
            index: Vec::new(),
        }
    }
    fn bytes(unknowns: usize) -> usize {
        unknowns * (std::mem::size_of::<Lane>() + 9)
    }
}

/// What a pass saw besides its values.
#[derive(Default)]
struct Flags {
    /// Lanes whose replay failed (a lead vanished).
    bad: std::sync::atomic::AtomicU8,
    /// Lanes where a row kept a column outside its modular pivot.
    violation: std::sync::atomic::AtomicU8,
    /// Lanes where a source term without a modular column was nonzero.
    ghost: std::sync::atomic::AtomicU8,
    /// A target reached a leaf outside its support.
    off_support: AtomicBool,
    stop: AtomicBool,
    error: Mutex<Option<crate::Error>>,
}

impl Flags {
    fn fail(&self, error: crate::Error) {
        self.stop.store(true, Atomic::Release);
        let mut slot = self.error.lock().unwrap_or_else(|p| p.into_inner());
        slot.get_or_insert(error);
    }
}

/// One pass: the slot values of each point (none where its replay failed),
/// and why the modular structure is not generic, if it is not.
struct Pass {
    lanes: Vec<Option<Vec<u64>>>,
    nongeneric: Option<&'static str>,
    /// Its formation and its expansion.
    form_secs: f64,
    expand_secs: f64,
}

/// What a discovery pass found: by target, the leaves it reaches with a
/// nonzero value and the pivot entries its expansion met.
struct Discovered {
    leaves: Vec<Vec<u32>>,
    work: Vec<u64>,
}

/// The pivots' values of the current pass (by entry of the program) and
/// its slot values.
struct Buffers {
    values: Vec<Lane>,
    out: Vec<Lane>,
}

/// Replays a program at eight points per pass on one gang of scoped worker
/// threads ([`Steps`]): the formation depth by depth (the rows of one depth
/// in parallel), then the targets' expansions in parallel.
struct Sampler<'a, const N: usize> {
    program: &'a Program,
    support: &'a Support,
    seeds: &'a [[i16; N]],
    unknowns: usize,
    workers: usize,
    n_params: usize,
    check: &'a (dyn Fn() -> Result<()> + Sync),
    accs: Mutex<Vec<LaneAcc>>,
    /// The most helpers one parallel step of its passes started.
    helpers: &'a AtomicUsize,
}

/// A depth with less work than this is formed on the calling thread.
const INLINE_WORK: u64 = 200_000;

/// [`INLINE_WORK`], or the tests' bound on this thread.
fn inline_work() -> u64 {
    #[cfg(test)]
    if let Some(work) = TEST_INLINE_WORK.with(|c| c.get()) {
        return work;
    }
    INLINE_WORK
}

impl<'a, const N: usize> Sampler<'a, N> {
    fn take(&self) -> LaneAcc {
        self.accs
            .lock()
            .unwrap_or_else(|p| p.into_inner())
            .pop()
            .unwrap_or_else(|| LaneAcc::new(self.unknowns))
    }
    fn put(&self, acc: LaneAcc) {
        self.accs.lock().unwrap_or_else(|p| p.into_inner()).push(acc);
    }

    /// `f(acc, i)` for `i in 0..n` on up to `threads` threads: one step
    /// ([`Sampler::steps`]).
    #[cfg(test)]
    fn run(&self, n: usize, threads: usize, flags: &Flags, f: &(dyn Fn(&mut LaneAcc, usize) + Sync)) {
        self.steps(&[n], &[threads], flags, &|acc, _, i| f(acc, i));
    }

    /// `f(acc, s, i)` for every item `i < items[s]` of every step `s`, in
    /// order, step `s` on at most `threads[s]` threads (within the admitted
    /// workers), every item of a step done before the next step starts
    /// ([`Steps`]: one gang of threads for all of them), checking for
    /// cancellation before every chunk, until `flags` stop. Each thread holds
    /// at most one lane accumulator. Returns when each step that opened did.
    fn steps(
        &self,
        items: &[usize],
        threads: &[usize],
        flags: &Flags,
        f: &(dyn Fn(&mut LaneAcc, usize, usize) + Sync),
    ) -> Vec<Instant> {
        let workers = self.workers.max(1);
        let threads: Vec<usize> = threads.iter().zip(items).map(|(&t, &n)| t.clamp(1, n.max(1)).min(workers)).collect();
        let steps = Steps::new(items, &threads);
        let most = threads.iter().copied().max().unwrap_or(1);
        let helper = |top: &dyn TopUp| {
            let _poison = PoisonSteps(&steps);
            let mut acc = None;
            let mut from = steps.opened.load(Atomic::Acquire).saturating_sub(1);
            // The last step this helper found no seat in, if it worked none
            // after it.
            let mut seatless = None;
            while let Some(next) = (from..items.len()).find(|&s| threads[s] > 1) {
                steps.wait(
                    &|| steps.opened.load(Atomic::Acquire) > next || steps.ended.load(Atomic::Acquire),
                    &steps.wake,
                );
                let opened = steps.opened.load(Atomic::Acquire);
                if opened <= next {
                    seatless = None;
                    break;
                }
                // The steps before the current one are done.
                let s = opened - 1;
                if threads[s] > 1 && steps.seat(s) {
                    steps.work(s, &mut acc, top, flags, self, f);
                    seatless = None;
                } else {
                    seatless = Some(s);
                }
                from = s + 1;
            }
            // No seat in the last step with seats: stay until it is done, so
            // that a top-up while it runs finds this helper alive rather than
            // replacing it with one that finds no seat either.
            if let Some(s) = seatless {
                steps.wait(&|| steps.done[s].load(Atomic::Acquire) >= items[s] || steps.stopped(flags), &steps.finished);
            }
            if let Some(acc) = acc {
                self.put(acc);
            }
        };
        let (opened_at, started) = on_gang(most, workers, &helper, |top| {
            let end = EndSteps(&steps);
            let mut opened_at = Vec::with_capacity(items.len());
            let mut acc = None;
            for s in 0..items.len() {
                if flags.stop.load(Atomic::Acquire) || steps.poisoned.load(Atomic::Acquire) {
                    break;
                }
                steps.opened.store(s + 1, Atomic::Release);
                opened_at.push(Instant::now());
                if threads[s] > 1 {
                    steps.notify(&steps.wake);
                    top.top_up();
                }
                steps.work(s, &mut acc, top, flags, self, f);
                steps.wait(
                    &|| {
                        steps.done[s].load(Atomic::Acquire) >= items[s]
                            || flags.stop.load(Atomic::Acquire)
                            || steps.poisoned.load(Atomic::Acquire)
                    },
                    &steps.finished,
                );
            }
            drop(end);
            if let Some(acc) = acc {
                self.put(acc);
            }
            opened_at
        });
        self.helpers.fetch_max(started, Atomic::AcqRel);
        opened_at
    }

    /// The formation's steps: by depth, its rows and the threads it takes
    /// (the calling thread alone below [`INLINE_WORK`]).
    fn formation_steps(&self) -> (Vec<usize>, Vec<usize>) {
        let program = self.program;
        let items = program.levels.iter().map(Vec::len).collect();
        let threads = program
            .level_work
            .iter()
            .map(|&work| {
                if work < inline_work() {
                    1
                } else {
                    self.workers.min(work.div_ceil((inline_work() / 2).max(1)) as usize)
                }
            })
            .collect();
        (items, threads)
    }

    /// The parameter powers by lane at `points` (at most [`LANES`],
    /// parameters by index, canonical modulo the prime), Montgomery form.
    fn powers(&self, pd: &PrimeData, points: &[[u64; 2]]) -> Vec<Vec<Lane>> {
        assert!(!points.is_empty() && points.len() <= LANES);
        let m = pd.m;
        (0..self.n_params)
            .map(|p| {
                let base: Lane = std::array::from_fn(|lane| m.to(points[lane.min(points.len() - 1)][p]));
                let mut table = vec![[m.one; LANES]];
                for e in 1..=usize::from(pd.max_param[p]) {
                    let previous = table[e - 1];
                    table.push(std::array::from_fn(|lane| m.mul(previous[lane], base[lane])));
                }
                table
            })
            .collect()
    }

    /// The lanes of `points` whose formation did not fail.
    fn good(flags: &Flags, points: usize) -> u8 {
        !flags.bad.load(Atomic::Acquire) & (((1u16 << points) - 1) as u8)
    }

    /// Why the formation at the `good` lanes is not the generic one.
    fn nongeneric(flags: &Flags, good: u8) -> Option<&'static str> {
        if flags.violation.load(Atomic::Acquire) & good != 0 {
            Some("a pivot row keeps a column outside its modular pivot at a sampled point")
        } else if flags.ghost.load(Atomic::Acquire) & good != 0 {
            Some("a source term without a modular column is nonzero at a sampled point")
        } else if flags.off_support.load(Atomic::Acquire) {
            Some("a target reaches a leaf outside its support")
        } else {
            None
        }
    }

    /// Replay at `points`, forming the positions `needed` (all if none) and
    /// expanding the targets of `expand` (all if none): the formation's
    /// depths, then the expansion, as the steps of one gang
    /// ([`Sampler::steps`]). A target reaching a leaf outside its support
    /// makes the pass not generic unless `lenient` (a test fault, so that
    /// only the verification catches it).
    #[allow(clippy::too_many_arguments)]
    fn pass(
        &self,
        pd: &PrimeData,
        buffers: &mut Buffers,
        points: &[[u64; 2]],
        expand: Option<&[bool]>,
        needed: Option<&[bool]>,
        lenient: bool,
    ) -> Result<Pass> {
        let started = Instant::now();
        let flags = Flags::default();
        let pw = self.powers(pd, points);
        let (mut items, mut threads) = self.formation_steps();
        let depths = items.len();
        let support = self.support;
        items.push(support.targets.len());
        threads.push(self.workers);
        buffers.out.fill([0; LANES]);
        let opened = {
            let values = Shared::new(&mut buffers.values);
            let out = Shared::new(&mut buffers.out);
            let program = self.program;
            self.steps(&items, &threads, &flags, &|acc, s, i| {
                if s < depths {
                    let k = program.levels[s][i] as usize;
                    if needed.is_none_or(|n| n[k]) {
                        self.form(pd, &pw, k, acc, &values, &flags);
                    }
                    return;
                }
                let t = i;
                if expand.is_some_and(|e| !e[t]) {
                    return;
                }
                // Every depth is done: the failed lanes are final.
                let good = Self::good(&flags, points.len());
                let range = support.start[t]..support.start[t + 1];
                let leaves = &support.leaves[range.clone()];
                // SAFETY: only target `t` writes its slots.
                let slots = unsafe { out.range_mut(range) };
                let mut cursor = 0usize;
                self.walk(pd, t, acc, &values, &mut |c, value| {
                    while cursor < leaves.len() && (leaves[cursor] as usize) < c {
                        cursor += 1;
                    }
                    if cursor < leaves.len() && leaves[cursor] as usize == c {
                        slots[cursor] = value.map(|v| pd.m.from(v));
                    } else if !lenient && (0..LANES).any(|lane| good & (1 << lane) != 0 && value[lane] != 0) {
                        flags.off_support.store(true, Atomic::Release);
                    }
                });
            })
        };
        if let Some(error) = flags.error.lock().unwrap_or_else(|p| p.into_inner()).take() {
            return Err(error);
        }
        let form_secs = opened.get(depths).map_or_else(|| started.elapsed(), |at| at.duration_since(started)).as_secs_f64();
        let good = Self::good(&flags, points.len());
        let nongeneric = Self::nongeneric(&flags, good);
        let lanes = (0..points.len())
            .map(|lane| (good & (1 << lane) != 0).then(|| buffers.out.iter().map(|v| v[lane]).collect()))
            .collect();
        #[cfg(test)]
        PASS_DIGEST.with(|d| {
            let mut digest = d.get();
            for lane in &lanes {
                let lane: &Option<Vec<u64>> = lane;
                for &v in lane.iter().flatten() {
                    digest = (digest ^ v).wrapping_mul(0x0100_0000_01b3);
                }
                digest = digest.rotate_left(7) ^ u64::from(lane.is_none());
            }
            d.set(digest);
        });
        Ok(Pass {
            lanes,
            nongeneric,
            form_secs,
            expand_secs: started.elapsed().as_secs_f64() - form_secs,
        })
    }

    /// The leaves each target reaches with a nonzero value at a good lane of
    /// `points` (by column), and the pivot entries its expansion met, or why
    /// the formation is not generic there; forming the positions `needed`
    /// (all if none). One gang, as [`Sampler::pass`].
    fn discover(
        &self,
        pd: &PrimeData,
        values: &mut [Lane],
        points: &[[u64; 2]],
        needed: Option<&[bool]>,
    ) -> Result<std::result::Result<Discovered, &'static str>> {
        let flags = Flags::default();
        let pw = self.powers(pd, points);
        let (mut items, mut threads) = self.formation_steps();
        let depths = items.len();
        let n = self.support.targets.len();
        items.push(n);
        threads.push(self.workers);
        let mut found: Vec<Vec<u32>> = vec![Vec::new(); n];
        let mut work = vec![0u64; n];
        {
            let values = Shared::new(values);
            let out = Shared::new(&mut found);
            let met = Shared::new(&mut work);
            let program = self.program;
            self.steps(&items, &threads, &flags, &|acc, s, i| {
                if s < depths {
                    let k = program.levels[s][i] as usize;
                    if needed.is_none_or(|n| n[k]) {
                        self.form(pd, &pw, k, acc, &values, &flags);
                    }
                    return;
                }
                let t = i;
                let good = Self::good(&flags, points.len());
                if good == 0 {
                    return;
                }
                // SAFETY: only target `t` writes its list and its work.
                let leaves = unsafe { &mut out.range_mut(t..t + 1)[0] };
                let entries = self.walk(pd, t, acc, &values, &mut |c, value| {
                    if (0..LANES).any(|lane| good & (1 << lane) != 0 && value[lane] != 0) {
                        leaves.push(c as u32);
                    }
                });
                unsafe { met.range_mut(t..t + 1)[0] = entries };
            });
        }
        if let Some(error) = flags.error.lock().unwrap_or_else(|p| p.into_inner()).take() {
            return Err(error);
        }
        let good = Self::good(&flags, points.len());
        if good == 0 {
            return Ok(Err("the discovery pass failed at every point"));
        }
        Ok(match Self::nongeneric(&flags, good) {
            Some(reason) => Err(reason),
            None => Ok(Discovered { leaves: found, work }),
        })
    }

    /// Form the pivot of position `k` at the lanes' points.
    #[allow(clippy::too_many_arguments)]
    fn form(&self, pd: &PrimeData, pw: &[Vec<Lane>], k: usize, acc: &mut LaneAcc, values: &Shared<Lane>, flags: &Flags) {
        let program = self.program;
        let m = pd.m;
        let zero = [0u64; LANES];
        match program.sources[k] {
            Source::Seed { seed, template } => {
                let seed = &self.seeds[seed as usize];
                let width = usize::from(pd.max_index) + 1;
                acc.index.clear();
                for &n in seed {
                    let v = m.to(pd.z.signed(i64::from(n)));
                    let mut power = m.one;
                    acc.index.push(power);
                    for _ in 1..width {
                        power = m.mul(power, v);
                        acc.index.push(power);
                    }
                }
                let mut ghost = 0u8;
                for &(ti, column) in &program.terms[program.terms_start[k]..program.terms_start[k + 1]] {
                    let mut sum = zero;
                    for mono in &pd.templates[usize::from(template)][ti as usize] {
                        let mut fixed = mono.coefficient;
                        for &(axis, e) in &mono.index {
                            fixed = m.mul(fixed, acc.index[usize::from(axis) * width + usize::from(e)]);
                        }
                        add_monomial(m, &mut sum, fixed, &mono.params, pw);
                    }
                    if sum == zero {
                        continue;
                    }
                    if column == u32::MAX {
                        for (lane, v) in sum.iter().enumerate() {
                            if *v != 0 {
                                ghost |= 1 << lane;
                            }
                        }
                        continue;
                    }
                    let slot = &mut acc.vals[column as usize];
                    for lane in 0..LANES {
                        slot[lane] = m.add(slot[lane], sum[lane]);
                    }
                    acc.marks.mark(column as usize);
                }
                if ghost != 0 {
                    flags.ghost.fetch_or(ghost, Atomic::AcqRel);
                }
            }
            Source::Route(r) => {
                for (column, monomials) in &pd.routes[r as usize] {
                    let mut sum = zero;
                    for mono in monomials {
                        add_monomial(m, &mut sum, mono.coefficient, &mono.params, pw);
                    }
                    if sum == zero {
                        continue;
                    }
                    let slot = &mut acc.vals[*column as usize];
                    for lane in 0..LANES {
                        slot[lane] = m.add(slot[lane], sum[lane]);
                    }
                    acc.marks.mark(*column as usize);
                }
            }
        }
        for &u in &program.uses[program.uses_start[k]..program.uses_start[k + 1]] {
            let (s, e) = (program.starts[u as usize], program.starts[u as usize + 1]);
            let head = program.cols[s] as usize;
            let factor = std::mem::replace(&mut acc.vals[head], zero);
            if factor == zero {
                continue;
            }
            // SAFETY: position `u` is of a smaller depth: formed (written) by
            // an earlier step, every item of which was done before this one
            // opened ([`Steps`]), and nothing writes it at this depth.
            let pivot = unsafe { values.range(s + 1..e) };
            for (&c, p) in program.cols[s + 1..e].iter().zip(pivot) {
                let slot = &mut acc.vals[c as usize];
                for lane in 0..LANES {
                    slot[lane] = m.sub(slot[lane], m.mul(factor[lane], p[lane]));
                }
                acc.marks.mark(c as usize);
            }
        }
        let (s, e) = (program.starts[k], program.starts[k + 1]);
        // SAFETY: only position `k` writes its own entries; other rows of
        // this depth never use it (a use is always of a smaller depth).
        let own = unsafe { values.range_mut(s..e) };
        for (&c, v) in program.cols[s..e].iter().zip(own.iter_mut()) {
            *v = std::mem::replace(&mut acc.vals[c as usize], zero);
        }
        let mut violation = 0u8;
        let mut column = acc.marks.next(0);
        while let Some(c) = column {
            let v = std::mem::replace(&mut acc.vals[c], zero);
            for (lane, x) in v.iter().enumerate() {
                if *x != 0 {
                    violation |= 1 << lane;
                }
            }
            acc.marks.unmark(c);
            column = acc.marks.next(c + 1);
        }
        if violation != 0 {
            flags.violation.fetch_or(violation, Atomic::AcqRel);
        }
        // Monic: one inversion for all lanes; a lane whose lead vanishes
        // fails (its pivot becomes zero).
        let lead = own[0];
        let (mut prefix, mut running, mut bad) = ([m.one; LANES], m.one, 0u8);
        for lane in 0..LANES {
            if lead[lane] == 0 {
                bad |= 1 << lane;
                continue;
            }
            prefix[lane] = running;
            running = m.mul(running, lead[lane]);
        }
        let mut inverse = m.inv(running);
        let mut inverses = zero;
        for lane in (0..LANES).rev() {
            if lead[lane] == 0 {
                continue;
            }
            inverses[lane] = m.mul(inverse, prefix[lane]);
            inverse = m.mul(inverse, lead[lane]);
        }
        for v in own.iter_mut() {
            for lane in 0..LANES {
                v[lane] = m.mul(v[lane], inverses[lane]);
            }
        }
        if bad != 0 {
            flags.bad.fetch_or(bad, Atomic::AcqRel);
        }
    }

    /// Target `t` expanded through the pivots' tails: `leaf(column, values)`
    /// (Montgomery form) for every leaf it reaches with a nonzero value at
    /// some lane, in column order. Returns the pivot entries it met (its
    /// work, structural at generic points).
    fn walk(
        &self,
        pd: &PrimeData,
        t: usize,
        acc: &mut LaneAcc,
        values: &Shared<Lane>,
        leaf: &mut dyn FnMut(usize, Lane),
    ) -> u64 {
        let (program, m) = (self.program, pd.m);
        let zero = [0u64; LANES];
        let first = self.support.targets[t] as usize;
        acc.vals[first] = [m.one; LANES];
        acc.marks.mark(first);
        let mut column = Some(first);
        let mut met = 0u64;
        while let Some(c) = column {
            let value = std::mem::replace(&mut acc.vals[c], zero);
            acc.marks.unmark(c);
            if value != zero {
                let k = program.position[c];
                if k == u32::MAX {
                    leaf(c, value);
                } else {
                    let (s, e) = (program.starts[k as usize], program.starts[k as usize + 1]);
                    met += (e - s - 1) as u64;
                    // SAFETY: every depth's step is done before the targets'
                    // step opens ([`Steps`]); no thread writes the pivots'
                    // values while targets expand.
                    let pivot = unsafe { values.range(s + 1..e) };
                    for (&child, p) in program.cols[s + 1..e].iter().zip(pivot) {
                        let slot = &mut acc.vals[child as usize];
                        for lane in 0..LANES {
                            slot[lane] = m.sub(slot[lane], m.mul(value[lane], p[lane]));
                        }
                        acc.marks.mark(child as usize);
                    }
                }
            }
            column = acc.marks.next(c + 1);
        }
        met
    }
}

/// `sum += fixed * prod_p pw[p][e]` by lane.
#[inline]
fn add_monomial(m: Mont, sum: &mut Lane, fixed: u64, params: &[(u8, u16)], pw: &[Vec<Lane>]) {
    match params {
        [] => {
            for v in sum.iter_mut() {
                *v = m.add(*v, fixed);
            }
        }
        [(p, e), rest @ ..] => {
            let mut lane_part = pw[usize::from(*p)][usize::from(*e)];
            for &(p, e) in rest {
                let factor = &pw[usize::from(p)][usize::from(e)];
                for lane in 0..LANES {
                    lane_part[lane] = m.mul(lane_part[lane], factor[lane]);
                }
            }
            for lane in 0..LANES {
                sum[lane] = m.add(sum[lane], m.mul(fixed, lane_part[lane]));
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Memory.

fn rss_bytes() -> usize {
    std::fs::read_to_string("/proc/self/statm")
        .ok()
        .and_then(|s| s.split_whitespace().nth(1).and_then(|v| v.parse::<usize>().ok()))
        .map_or(0, |pages| pages * 4096)
}

/// The tightest `memory.max` of this process's cgroup (v2) and its parents.
fn cgroup_limit() -> Option<usize> {
    let text = std::fs::read_to_string("/proc/self/cgroup").ok()?;
    let path = text.lines().find_map(|l| l.strip_prefix("0::"))?;
    let root = std::path::Path::new("/sys/fs/cgroup");
    let mut dir = root.join(path.trim().trim_start_matches('/'));
    let mut best: Option<usize> = None;
    loop {
        if let Ok(v) = std::fs::read_to_string(dir.join("memory.max"))
            && let Ok(n) = v.trim().parse::<usize>()
        {
            best = Some(best.map_or(n, |b| b.min(n)));
        }
        if dir == root || !dir.pop() || !dir.starts_with(root) {
            break;
        }
    }
    best
}

fn mem_total() -> Option<usize> {
    let text = std::fs::read_to_string("/proc/meminfo").ok()?;
    let line = text.lines().find(|l| l.starts_with("MemTotal:"))?;
    line.split_whitespace().nth(1)?.parse::<usize>().ok().map(|kb| kb * 1024)
}

/// What this process may hold: the fit's explicit memory budget (0: none),
/// its cgroup's limit and the machine's memory, whichever is least.
fn memory_ceiling(budget: usize) -> usize {
    let mut ceiling = if budget > 0 { budget } else { usize::MAX };
    for limit in [cgroup_limit(), mem_total()].into_iter().flatten() {
        ceiling = ceiling.min(limit);
    }
    ceiling
}

fn gb(bytes: f64) -> f64 {
    bytes / 1e9
}

// ---------------------------------------------------------------------------
// The cost model (`auto`).

/// The estimates `auto` decides by, in wall seconds on the fit's workers.
/// Every input is structural (the formation work, the structural pivots,
/// terms and state bytes by length, the targets' expansion work at the
/// discovery points, the support, the probed Thiele lengths, the fit's
/// workers and the memory ceiling it is configured with) and never a timing
/// nor the process's current memory, so that repeated runs decide alike and
/// keep the same guards (Review E2b M1). The runtime safety nets are not:
/// the wall-clock budget of a taken reconstruction (`3F + 60 s`, [`Budget`])
/// and the admission of its workers and samples by the process's resident
/// memory ([`Held`]) can decline a reconstruction the estimates took, and
/// the exact replay then runs (Review E2b-r2 L2).
#[derive(Clone, Copy, Debug)]
struct Cost {
    /// [`EFFICIENCY`] of the workers a reconstruction may admit by its
    /// structural memory ([`structural_workers`]), which price its passes
    /// (Review E2b-r2 L3). The workers it admits by the process's resident
    /// memory, and the helpers free in the fit's shared bound
    /// ([`on_threads`]), may be fewer: its passes then run longer than
    /// priced, by at most this many workers over those, and the wall-clock
    /// budget bounds the overrun.
    pass_cores: f64,
    /// The exact replay of the structural pivots (on [`EFFICIENCY`] of the
    /// fit's workers) and the insertion of their rules.
    exact_build: f64,
    structural_terms: f64,
    /// The exact replay's estimated peak (the modular state and the
    /// structural terms), and whether it exceeds [`EXACT_MEMORY_SHARE`] of
    /// the memory ceiling.
    exact_bytes: f64,
    memory_forced: bool,
}

impl Cost {
    /// The exact replay runs on `workers` (the fit's), the passes on
    /// `pass_workers` ([`structural_workers`]).
    fn new(workers: usize, pass_workers: usize, work: u64, structural_terms: usize, state_bytes: usize, ceiling: usize) -> Self {
        let cores = |workers: usize| (workers.max(1) as f64 * EFFICIENCY).max(1.0);
        let exact_build = work as f64 * EXACT_CPU_PER_WORK / cores(workers) + structural_terms as f64 * INSERT_PER_TERM;
        let exact_bytes = state_bytes as f64 + structural_terms as f64 * EXACT_BYTES_PER_TERM;
        Cost {
            pass_cores: cores(pass_workers.min(workers)),
            exact_build,
            structural_terms: structural_terms as f64,
            exact_bytes,
            memory_forced: exact_bytes > EXACT_MEMORY_SHARE * ceiling as f64 || test_memory_forced(),
        }
    }

    /// The downstream replays the reconstruction saves: the symbolic graph
    /// replays the exact rules (`structural_terms`, onto at most `leaves`
    /// leaves each) at every ε sample, the reconstructed ones (`slots`
    /// terms) instead.
    fn downstream(&self, leaves: usize, slots: f64) -> f64 {
        REPLAYS * REPLAY_PER_TERM_LEAF * (self.structural_terms * leaves as f64 - slots).max(0.0)
    }

    /// The most the reconstruction may be estimated to take: the exact
    /// replay's estimate and the downstream replays it saves, those at most
    /// [`SPECULATIVE_SECS`]; [`FORCED_SECS`] when the exact replay would not
    /// fit (Review E2b H2). A box whose exact replay alone exceeds the cap
    /// still has its downstream savings counted up to the cap (Review
    /// E2b-r2 M1: `max(X, min(X + R, cap))` gave such a box none).
    fn limit(&self, leaves: usize, slots: f64) -> f64 {
        if self.memory_forced {
            FORCED_SECS
        } else {
            self.exact_build + self.downstream(leaves, slots).min(SPECULATIVE_SECS)
        }
    }

    /// What [`Cost::limit`] is, for the stage lines.
    fn limit_reason(&self, leaves: usize, slots: f64) -> String {
        let limit = self.limit(leaves, slots);
        let downstream = self.downstream(leaves, slots);
        if self.memory_forced {
            format!("{limit:.0} s, the cap when the exact replay would not fit")
        } else if downstream <= 0.0 {
            format!("{limit:.0} s, the exact replay's")
        } else if downstream >= SPECULATIVE_SECS {
            format!("{limit:.0} s, the exact replay's and the cap for its downstream savings")
        } else {
            format!("{limit:.0} s, the exact replay's and its downstream replays'")
        }
    }

    /// A pass meeting `form` pivot entries in its formation and `expand` in
    /// its targets' expansion (eight points) over `depths` formation depths.
    fn pass(&self, form: f64, expand: f64, depths: usize) -> f64 {
        (form * FORM_CPU_PER_ENTRY + expand * EXPAND_CPU_PER_ENTRY) / self.pass_cores + depths as f64 * PASS_PER_DEPTH
    }
}

/// The most workers, at most `workers`, whose lane accumulators
/// (`per_worker` bytes each) fit beside the reconstruction's `fixed` bytes
/// within `room`: a structural bound (the process's resident memory lowers
/// the workers it admits further, [`reconstruct`]), at least one.
fn structural_workers(workers: usize, fixed: usize, per_worker: usize, room: usize) -> usize {
    let free = room.saturating_sub(fixed);
    workers.min(free / per_worker.max(1)).max(1)
}

/// The points a reconstruction whose probed Thiele lengths are `lengths`
/// samples: [`PRIMES_ESTIMATE`] primes' grids ([`grid_size`]) and the
/// verification's.
fn points_for(lengths: [usize; 2], univariate: bool) -> usize {
    let outer = usize::from(!univariate && lengths[1] > lengths[0]);
    let (no, ni) = grid_size(lengths[outer], lengths[1 - outer], univariate);
    PRIMES_ESTIMATE * no * ni + 2 * LANES
}

#[cfg(test)]
fn test_memory_forced() -> bool {
    TEST_MEMORY_FORCED.with(|c| c.get())
}

#[cfg(not(test))]
fn test_memory_forced() -> bool {
    false
}

// ---------------------------------------------------------------------------
// The reconstruction of one box.

/// What [`reconstruct`] did.
enum Attempt {
    /// The targets' rules (as `exact_pivots` gives its pivots).
    Rules(Replayed),
    /// Not tried: a small box (`auto`).
    Skipped,
    Declined(String),
}

/// Fails on an invalid `RUSTFLOW_ENVELOPE_RECONSTRUCT`: every envelope call
/// checks it as it starts, whether or not a box reaches the replay (Review
/// E2b L4).
pub(super) fn check_switch() -> Result<()> {
    mode().map(|_| ())
}

/// The targets' rules by reconstruction ([`reconstruct`]) where it is taken,
/// otherwise the exact replay of the structural pivots ([`exact_pivots`]);
/// a declined reconstruction says why in a stage line. When the exact
/// replay would not fit in memory, a declined reconstruction declines the
/// box instead (Review E2b H2): the envelope then declines, or its dot
/// check stands.
pub(super) fn exact_or_reconstructed<const N: usize>(
    cx: &Context<'_, N>,
    state: &IncrementalEnvelope<N>,
    formation: &BTreeMap<u32, Vec<u32>>,
    structural: &[bool],
    targets: &[[i16; N]],
    memory_budget: usize,
) -> Result<std::result::Result<Replayed, String>> {
    let mode = mode()?;
    if mode != Mode::Off {
        let mut too_large = None;
        match reconstruct(cx, state, formation, structural, targets, memory_budget, mode, &mut too_large)? {
            Attempt::Rules(replayed) => return Ok(Ok(replayed)),
            Attempt::Declined(reason) => {
                if let Some(size) = too_large {
                    (cx.stage)(format!(
                        "envelope: target rules by F_p reconstruction declined: {reason}; the exact replay would not fit ({size}), so the box declines"
                    ))?;
                    return Ok(Err(format!(
                        "the F_p reconstruction declined ({reason}) and the exact replay would not fit ({size})"
                    )));
                }
                (cx.stage)(format!(
                    "envelope: target rules by F_p reconstruction declined: {reason}; the exact replay forms the structural pivots"
                ))?;
            }
            Attempt::Skipped => {}
        }
    }
    #[cfg(test)]
    EXACT_REPLAYS.with(|c| c.set(c.get() + 1));
    exact_pivots(cx, state, formation, structural, true)
}

/// Where the time went, for the stage line.
#[derive(Default)]
struct Timing {
    passes: usize,
    points: usize,
    pass_secs: f64,
    form_secs: f64,
    expand_secs: f64,
    reconstruct_secs: f64,
}

impl Timing {
    fn add(&mut self, pass: &Pass) {
        self.passes += 1;
        self.pass_secs += pass.form_secs + pass.expand_secs;
        self.form_secs += pass.form_secs;
        self.expand_secs += pass.expand_secs;
    }
}

/// The memory of a reconstruction: `base` (the process at its start, the
/// buffers and the workers' accumulators) and the current grid's samples,
/// admitted through the governor as the grid grows, within `room`.
struct Held<'a> {
    govern: Govern<'a>,
    base: usize,
    room: usize,
    grid: usize,
    reservations: Vec<Option<crate::governor::Reservation>>,
}

impl Held<'_> {
    fn admit(&mut self, bytes: usize) -> Result<std::result::Result<(), String>> {
        if self.base + self.grid + bytes > self.room || fault(Fault::Held) {
            return Ok(Err(format!(
                "its samples would take {:.1} GB, beyond the memory ceiling",
                gb((self.grid + bytes) as f64)
            )));
        }
        self.reservations.push((self.govern)(bytes)?);
        self.grid += bytes;
        Ok(Ok(()))
    }

    /// The grid went.
    fn release(&mut self) {
        self.reservations.clear();
        self.grid = 0;
    }
}

/// The wall-clock bound of a taken reconstruction (`auto`): a safety net
/// for an estimate the probe got badly wrong, checked before every pass
/// (Review E2b L2). None without a bound (`force`).
struct Budget {
    started: Instant,
    secs: Option<f64>,
}

impl Budget {
    fn over(&self) -> Option<String> {
        let secs = self.secs?;
        let elapsed = self.started.elapsed().as_secs_f64();
        (elapsed > secs).then(|| format!("over its time budget of {secs:.0} s after {elapsed:.0} s"))
    }
}

/// Sample `keys` of `grid` modulo `pd`, eight points per pass, expanding
/// `expand` (`lenient`: see [`Sampler::pass`]); `Err` when the modular
/// structure is not generic, the samples would not fit, or the time budget
/// is spent.
#[allow(clippy::too_many_arguments)]
fn sample<const N: usize>(
    sampler: &Sampler<'_, N>,
    pd: &PrimeData,
    buffers: &mut Buffers,
    grid: &mut Grid,
    keys: &[[u16; 2]],
    expand: Option<&[bool]>,
    needed: Option<&[bool]>,
    lenient: bool,
    held: &mut Held<'_>,
    timing: &mut Timing,
    budget: &Budget,
) -> Result<std::result::Result<(), String>> {
    for chunk in keys.chunks(LANES) {
        if let Some(reason) = budget.over() {
            return Ok(Err(reason));
        }
        if let Err(reason) = held.admit(chunk.len() * Grid::point_bytes(sampler.support.slots()))? {
            return Ok(Err(reason));
        }
        let points: Vec<[u64; 2]> = chunk.iter().map(|&k| grid.point(k)).collect();
        let pass = sampler.pass(pd, buffers, &points, expand, needed, lenient)?;
        timing.points += chunk.len();
        timing.add(&pass);
        if let Some(reason) = pass.nongeneric {
            return Ok(Err(reason.into()));
        }
        for (&key, lane) in chunk.iter().zip(pass.lanes) {
            match lane {
                Some(values) => {
                    grid.samples.insert(key, values);
                }
                None => {
                    grid.failed.insert(key);
                }
            }
        }
    }
    Ok(Ok(()))
}

/// Points of the outer and inner parameter a prime's grid gets for Thiele
/// lengths (points) `outer` and `inner`: a margin for special values.
fn grid_size(outer: usize, inner: usize, univariate: bool) -> (usize, usize) {
    (outer + 2, if univariate { 1 } else { inner + 1 })
}

/// What one prime's grid gave ([`fill`]).
enum Filled {
    /// The image of every open slot, in their order.
    Images(Vec<Image>),
    /// More of its points failed than were sampled: an unlucky prime.
    Unlucky,
}

/// Samples the given keys of a grid ([`fill`]).
type SampleKeys<'a> = dyn FnMut(&mut Grid, &[[u16; 2]]) -> Result<std::result::Result<(), String>> + 'a;

/// Fill one prime's grid until every `open` slot has an image: sample its
/// missing points (`sample`), reconstruct, grow the inner parameter by two
/// values or the outer one by an eighth (at least two) on a need, up to
/// [`MAX_GRID`] points and [`MAX_THIELE`] + 8 values in either parameter.
#[allow(clippy::too_many_arguments)]
fn fill(
    grid: &mut Grid,
    open: &[usize],
    univariate: bool,
    outer: usize,
    draw: &mut Draw,
    workers: usize,
    check: &(dyn Fn() -> Result<()> + Sync),
    reconstruct_secs: &mut f64,
    sample: &mut SampleKeys<'_>,
) -> Result<std::result::Result<Filled, String>> {
    // One parameter is the outer one: the grid's second holds one unused
    // value.
    debug_assert!(!univariate || outer == 0, "a single parameter is the outer one");
    loop {
        check()?;
        let keys = grid.missing();
        if let Err(reason) = sample(grid, &keys)? {
            return Ok(Err(reason));
        }
        if grid.failed.len() > grid.samples.len() {
            return Ok(Ok(Filled::Unlucky));
        }
        let t = Instant::now();
        let filled: &Grid = grid;
        let images = par_map(workers, open.len(), check, &|i| reconstruct_slot(filled, open[i], univariate, outer))?;
        *reconstruct_secs += t.elapsed().as_secs_f64();
        let need_outer = images.contains(&Err(Need::Outer));
        let need_inner = images.contains(&Err(Need::Inner));
        if !need_outer && !need_inner {
            return Ok(Ok(Filled::Images(
                images.into_iter().map(|image| image.expect("no slot needs more points")).collect(),
            )));
        }
        if need_inner {
            let n = grid.values[1 - outer].len();
            grid.grow(1 - outer, n + 2, draw);
        }
        if need_outer {
            let n = grid.values[outer].len();
            grid.grow(outer, n + (n / 8).max(2), draw);
        }
        let total = grid.values[0].len() * grid.values[1].len();
        if total > MAX_GRID || grid.values.iter().any(|v| v.len() > MAX_THIELE + 8) {
            return Ok(Err(format!(
                "a grid of {} x {} points modulo {} does not reconstruct every function",
                grid.values[0].len(),
                grid.values[1].len(),
                grid.z.q
            )));
        }
    }
}

/// A program's data modulo `q`, or none when `q` divides a route row's
/// denominator (or, a test fault, `q` is the second sampling prime).
fn prime_data<const N: usize>(
    sources: &SourceSystem<N>,
    indices: &[usize; N],
    positions: &[usize],
    program: &Program,
    q: u64,
) -> Option<PrimeData> {
    if fault(Fault::RoutePrime) && sampling_primes().nth(1) == Some(q) {
        return None;
    }
    PrimeData::new(sources, indices, positions, program, q)
}

/// Every lifted coefficient at the box's modular point (modulo [`P`])
/// against the modular elimination's own expansion of its target
/// (`IncrementalEnvelope::expand`, the leaves of the envelope), bit for bit:
/// a check independent of the compiled replay the lifts were sampled from
/// and verified against (Review E2b H1). A nonzero lift must be onto a leaf
/// that expansion reaches, and the expansion may reach no leaf outside the
/// support. Returns the values compared; `perturb` (a test fault) changes
/// one modular value. `expand` is the modular expansion of a target column
/// onto its leaves (an `IncrementalEnvelope`'s, over `unknowns` columns) and
/// `name` a column's integral, for the reasons. Each thread reuses one
/// accumulator (Review E2b-r2 L5).
#[allow(clippy::too_many_arguments)]
fn check_modular(
    unknowns: usize,
    expand: &(dyn Fn(&mut Accumulator, u32) -> Vec<(u32, u64)> + Sync),
    name: &(dyn Fn(u32) -> String + Sync),
    support: &Support,
    lifted: &[Lifted],
    point: [u64; 2],
    workers: usize,
    check: &(dyn Fn() -> Result<()> + Sync),
    perturb: bool,
) -> Result<std::result::Result<usize, String>> {
    let z = Zp { q: P };
    let n = support.targets.len();
    let per = n.div_ceil(workers.max(1) * 4).max(1);
    let accumulators = Accumulators::new(unknowns);
    let compare = |acc: &mut Accumulator, chunk: usize| -> std::result::Result<usize, String> {
        let mut compared = 0usize;
        for t in chunk * per..((chunk + 1) * per).min(n) {
            let target = support.targets[t];
            let mut modular: HashMap<u32, u64> = expand(acc, target).into_iter().collect();
            if perturb && t == 0 {
                for v in modular.values_mut() {
                    *v = z.add(*v, 1);
                }
            }
            let key = name(target);
            let range = support.start[t]..support.start[t + 1];
            for ((s, &leaf), l) in range.clone().zip(&support.leaves[range.clone()]).zip(&lifted[range]) {
                let want = modular.remove(&leaf);
                let Some(got) = l.eval(z, &point) else {
                    return Err(format!(
                        "the denominator of function {s} (target {key}, leaf {}) vanishes at the modular point",
                        name(leaf)
                    ));
                };
                if got != want.unwrap_or(0) {
                    return Err(format!(
                        "function {s} (target {key}, leaf {}) differs from the modular elimination at its point",
                        name(leaf)
                    ));
                }
                if want.is_none() && !l.is_zero() {
                    return Err(format!(
                        "function {s} is a nonzero term of {key} onto {}, which the modular elimination does not reach",
                        name(leaf)
                    ));
                }
                compared += 1;
            }
            if let Some((&leaf, _)) = modular.iter().find(|(_, v)| **v != 0) {
                return Err(format!("{key} reaches {} at the modular point, outside its support", name(leaf)));
            }
        }
        Ok(compared)
    };
    let results = par_map(workers, n.div_ceil(per), check, &|chunk| {
        // Every expansion runs to its end before any comparison, which
        // leaves the accumulator clean for the next chunk.
        let mut acc = accumulators.take();
        let result = compare(&mut acc, chunk);
        accumulators.put(acc);
        result
    })?;
    let mut total = 0;
    for result in results {
        match result {
            Ok(compared) => total += compared,
            Err(reason) => return Ok(Err(reason)),
        }
    }
    Ok(Ok(total))
}

/// Rules by target column: the row (its lead first) and its guards.
type Pivots = BTreeMap<u32, (Vec<(u32, Coefficient)>, Vec<u32>)>;

/// The pivots, rule terms and zero coefficients of `support`'s targets
/// from their `coefficients` (by slot, none where zero): each target's row
/// `target - sum c leaf`, its lead first (a target without a nonzero
/// coefficient is `target = 0`), with the guards of its coefficients'
/// denominators. `Err` names the first term that does not descend
/// (`descends(target, leaf)`).
fn rules_of(
    support: &Support,
    coefficients: &[Option<Coefficient>],
    one: &Coefficient,
    guards_of: &HashMap<&CoefficientPolynomial, Vec<u32>>,
    descends: &dyn Fn(u32, u32) -> std::result::Result<(), String>,
) -> std::result::Result<(Pivots, usize, usize), String> {
    let mut pivots = BTreeMap::new();
    let (mut terms, mut zero) = (0usize, 0usize);
    for (t, &target) in support.targets.iter().enumerate() {
        let mut row = vec![(target, one.clone())];
        let mut ids = Vec::new();
        let range = support.start[t]..support.start[t + 1];
        for (c, &leaf) in coefficients[range.clone()].iter().zip(&support.leaves[range]) {
            let Some(c) = c else {
                zero += 1;
                continue;
            };
            descends(target, leaf)?;
            if let Some(g) = guards_of.get(&c.denominator) {
                ids.extend_from_slice(g);
            }
            row.push((leaf, -c.clone()));
        }
        ids.sort_unstable();
        ids.dedup();
        terms += row.len() - 1;
        pivots.insert(target, (row, ids));
    }
    Ok((pivots, terms, zero))
}

/// Reconstruct the targets' rules of a final box (module notes), or say why
/// not; `too_large` says how large the exact replay would be when it would
/// not fit in memory.
#[allow(clippy::too_many_lines, clippy::too_many_arguments)]
fn reconstruct<const N: usize>(
    cx: &Context<'_, N>,
    state: &IncrementalEnvelope<N>,
    formation: &BTreeMap<u32, Vec<u32>>,
    structural: &[bool],
    targets: &[[i16; N]],
    memory_budget: usize,
    mode: Mode,
    too_large: &mut Option<String>,
) -> Result<Attempt> {
    let started = Instant::now();
    let length = |lead: u32| state.table.get(lead).map_or(0, |(c, _)| c.len());
    let mut structural_pivots = 0usize;
    let mut structural_terms = 0usize;
    for (c, &s) in structural.iter().enumerate() {
        if s && state.table.has(c as u32) {
            structural_pivots += 1;
            structural_terms += length(c as u32).saturating_sub(1);
        }
    }
    let work: u64 = formation
        .iter()
        .map(|(lead, used)| used.iter().map(|&u| length(u) as u64).sum::<u64>() + length(*lead) as u64)
        .sum();
    if mode == Mode::Auto && structural_pivots < MIN_STRUCTURAL && work < MIN_WORK {
        return Ok(Attempt::Skipped);
    }
    // ---- The cheap declines, before anything is built (Review E2b M3).
    // Memory: the pivots' values and the program's maps, one accumulator
    // per worker; the slots' buffers once the support is known.
    let ceiling = memory_ceiling(memory_budget);
    let unknowns = state.unknowns();
    let cols: usize = formation.keys().map(|&lead| length(lead)).sum();
    let source_terms: usize = formation
        .keys()
        .map(|&lead| match state.origin[lead as usize] {
            (_, ROUTE) => 0,
            (_, template) => cx.rows.templates[usize::from(template)].len(),
        })
        .sum();
    let fixed = cols * (std::mem::size_of::<Lane>() + 4) + source_terms * 8;
    let per_worker = LaneAcc::bytes(unknowns);
    let room = (0.9 * ceiling as f64) as usize;
    let fit = fit_workers(cx);
    let cost = Cost::new(
        fit,
        structural_workers(fit, fixed, per_worker, room),
        work,
        structural_terms,
        state.structural_bytes(),
        ceiling,
    );
    if cost.memory_forced {
        *too_large = Some(format!(
            "an estimated {:.1} GB against a {:.1} GB ceiling",
            gb(cost.exact_bytes),
            gb(ceiling as f64)
        ));
    }
    let exact = ExactRows::new(cx.sources, &state.parameters);
    let n_params = exact.positions.len();
    if n_params == 0 || n_params > 2 {
        return Ok(Attempt::Declined(format!("{n_params} parameters (one or two are reconstructed)")));
    }
    let univariate = n_params == 1;
    let pre = Support::targets_of(state, formation, targets);
    if pre.targets.is_empty() {
        return Ok(Attempt::Declined("no target has a pivot".into()));
    }
    let names: Vec<String> = exact
        .positions
        .iter()
        .map(|&v| format!("{}", cx.sources.coefficient_variables()[v]))
        .collect();
    // The workers admitted beside the process's resident memory: a runtime
    // safety net, at most the structural workers the passes are priced at.
    let rss = rss_bytes();
    let mut workers = fit.max(1);
    while workers > 1 && rss + fixed + workers * per_worker > room {
        workers -= 1;
    }
    if rss + fixed + workers * per_worker > room {
        return Ok(Attempt::Declined(format!(
            "its {:.1} GB would exceed the memory ceiling of {:.1} GB",
            gb((fixed + per_worker) as f64),
            gb(ceiling as f64)
        )));
    }
    // ---- The compiled formation and its exact route rows.
    (cx.check)()?;
    let mut program = match Program::new(cx, state, formation) {
        Ok(program) => program,
        Err(reason) => return Ok(Attempt::Declined(reason)),
    };
    if let Err(reason) = program.routes(cx, state, &exact, workers)? {
        return Ok(Attempt::Declined(reason));
    }
    let program = program;
    let _admitted = (cx.govern)(fixed + workers * per_worker)?;
    let helpers = AtomicUsize::new(0);
    let mut timing = Timing::default();
    let indices = cx.rows.indices;
    let mut primes = sampling_primes();
    let mut draw = Draw(0x5eed_a1f2_9b3c_4d5e);
    let mut skipped_primes = 0usize;
    // The first prime: lucky for its routes.
    let mut first = None;
    for _ in 0..MAX_PRIMES {
        let q = primes.next().expect("primes below 2^62");
        if let Some(pd) = prime_data(cx.sources, &indices, &exact.positions, &program, q) {
            first = Some((q, pd));
            break;
        }
        skipped_primes += 1;
    }
    let Some((q1, pd1)) = first else {
        return Ok(Attempt::Declined("every sampling prime divides a route denominator".into()));
    };
    // ---- The probe's targets: at most PROBE_TARGETS, evenly spread. A
    // pass's expansion grows with the targets (1,135 of them on D2603), so the
    // probe discovers and expands only these. Its passes still form every
    // pivot: a depth's wall time follows its heaviest rows, which the probe's
    // targets need as well (forming only their pivots on D2603 saved nothing),
    // and a full pass is priced from them.
    let n_targets = pre.targets.len();
    let limit = probe_target_limit().max(1);
    let probe_targets: Vec<usize> = if n_targets <= limit {
        (0..n_targets).collect()
    } else {
        (0..limit).map(|i| i * n_targets / limit).collect()
    };
    let partial = probe_targets.len() < n_targets;
    let probe_pre = pre.subset(&probe_targets);
    let probe_needed = partial.then(|| program.needed(probe_pre.targets.iter().copied()));
    // ---- The support: the leaves each target reaches with a nonzero value
    // at eight random points, the probe's targets first (the others once the
    // probe takes the reconstruction).
    (cx.check)()?;
    let discovery_started = Instant::now();
    let mut values = vec![[0; LANES]; program.cols.len()];
    let points: Vec<[u64; 2]> = (0..LANES)
        .map(|_| {
            let mut point = [0u64; 2];
            for x in point.iter_mut().take(n_params) {
                *x = draw.fresh(q1, &[]);
            }
            point
        })
        .collect();
    let discovering = Sampler {
        program: &program,
        support: &probe_pre,
        seeds: &state.seeds,
        unknowns,
        workers,
        n_params,
        check: cx.check,
        accs: Mutex::new(Vec::new()),
        helpers: &helpers,
    };
    let found = match discovering.discover(&pd1, &mut values, &points, probe_needed.as_deref())? {
        Ok(found) => found,
        Err(reason) => return Ok(Attempt::Declined(format!("discovery: {reason}"))),
    };
    let accs = discovering.accs.into_inner().unwrap_or_else(|p| p.into_inner());
    // A missed leaf (tests): from the support the primes sample; with
    // `SupportLate` only the verification flags the target that reaches it.
    let lenient = fault(Fault::SupportLate);
    let miss_leaf = fault(Fault::Support) || lenient;
    let miss = |found: &mut Vec<Vec<u32>>| {
        if miss_leaf && let Some(leaves) = found.iter_mut().find(|l| !l.is_empty()) {
            leaves.remove(0);
        }
    };
    let Discovered {
        leaves: mut found,
        work: probe_work,
    } = found;
    if !partial {
        miss(&mut found);
    }
    if fault(Fault::Zero) {
        found.iter_mut().for_each(Vec::clear);
    }
    let probe_support = Support::with_leaves(probe_pre.targets, found);
    let probe_slots = probe_support.slots();
    if probe_slots == 0 {
        return Ok(Attempt::Declined(format!(
            "every {}target is zero at the discovery points",
            if partial { "probed " } else { "" }
        )));
    }
    let discovery_secs = discovery_started.elapsed().as_secs_f64();
    // ---- The deterministic estimates (Review E2b M1): a full pass forms
    // every pivot and expands every target (the probe's targets' expansion
    // work scaled to all); the exact replay's limit counts its downstream
    // replays onto the probe's leaves.
    let expand_scale = n_targets as f64 / probe_targets.len().max(1) as f64;
    let expand_entries = probe_work.iter().sum::<u64>() as f64 * expand_scale;
    let pass_secs = cost.pass(program.work as f64, expand_entries, program.levels.len());
    let slots_estimate = probe_slots as f64 * expand_scale;
    let leaves = probe_support.distinct;
    let downstream = cost.downstream(leaves, slots_estimate);
    let limit_secs = cost.limit(leaves, slots_estimate);
    // The slots' pass buffer and the probe's fractions.
    let extra = probe_slots * std::mem::size_of::<Lane>() + probe_slots.min(PROBE_SLOTS) * 2 * 64 * 16;
    if rss + fixed + workers * per_worker + extra > room {
        return Ok(Attempt::Declined(format!(
            "its {probe_slots} functions would exceed the memory ceiling of {:.1} GB",
            gb(ceiling as f64)
        )));
    }
    let _admitted_slots = (cx.govern)(extra)?;
    let mut held = Held {
        govern: cx.govern,
        base: rss + fixed + workers * per_worker + extra,
        room,
        grid: 0,
        reservations: Vec::new(),
    };
    (cx.stage)(format!(
        "envelope: reconstructing target rules over F_p: {n_targets} targets{} onto {leaves} leaves ({probe_slots} target-leaf functions nonzero at 8 points, {discovery_secs:.1} s) in {n_params} parameters ({}); formation {} rows over {} depths, {} work, a pass {expand_entries:.0} expansion entries besides, estimated {pass_secs:.2} s; the exact replay would form {structural_pivots} structural pivots ({structural_terms} terms), estimated {:.0} s and {downstream:.0} s of downstream replays, {:.1} GB of a {:.1} GB ceiling{}; {workers} workers",
        if partial { format!(", the probe's {} of them", probe_targets.len()) } else { String::new() },
        names.join(", "),
        program.leads.len(),
        program.levels.len(),
        program.work,
        cost.exact_build,
        gb(cost.exact_bytes),
        gb(ceiling as f64),
        if cost.memory_forced { " (it would not fit)" } else { "" },
    ))?;
    let prober = Sampler {
        program: &program,
        support: &probe_support,
        seeds: &state.seeds,
        unknowns,
        workers,
        n_params,
        check: cx.check,
        accs: Mutex::new(accs),
        helpers: &helpers,
    };
    let mut buffers = Buffers {
        values,
        out: vec![[0; LANES]; probe_slots],
    };
    // ---- The probe: one line in each parameter through the grid's corner,
    // over the probe's targets.
    let probe: Vec<usize> = if probe_slots <= PROBE_SLOTS {
        (0..probe_slots).collect()
    } else {
        (0..PROBE_SLOTS).map(|i| i * probe_slots / PROBE_SLOTS).collect()
    };
    let mut grid = Grid::new(q1, univariate);
    for p in 0..n_params {
        grid.grow(p, 1, &mut draw);
    }
    let mut lines: Vec<Vec<Thiele>> = (0..n_params).map(|_| vec![Thiele::default(); probe.len()]).collect();
    let mut converged = [false, univariate];
    let mut lengths = [0usize, if univariate { 1 } else { 0 }];
    let estimate = |lengths: [usize; 2]| points_for(lengths, univariate).div_ceil(LANES) as f64 * pass_secs;
    let unbounded = Budget {
        started,
        secs: None,
    };
    let mut corner = true;
    let mut probe_passes = 0usize;
    let probe_started = Instant::now();
    while !(converged[0] && converged[1]) {
        (cx.check)()?;
        let mut keys = Vec::new();
        if corner {
            keys.push([0u16, 0]);
            corner = false;
        }
        while keys.len() < LANES {
            let before = keys.len();
            for p in 0..n_params {
                if !converged[p] && keys.len() < LANES {
                    let i = grid.values[p].len();
                    grid.grow(p, i + 1, &mut draw);
                    let mut key = [0u16; 2];
                    key[p] = i as u16;
                    keys.push(key);
                }
            }
            if keys.len() == before {
                break;
            }
        }
        if let Err(reason) = sample(
            &prober, &pd1, &mut buffers, &mut grid, &keys, None, None, lenient, &mut held, &mut timing, &unbounded,
        )? {
            return Ok(Attempt::Declined(reason));
        }
        probe_passes += 1;
        if probe_passes == 1 && grid.samples.is_empty() {
            return Ok(Attempt::Declined("the first probe pass failed at every point".into()));
        }
        // Each line takes the pass's points on it in order, the lines on
        // the workers ([`push_lines`]).
        for p in 0..n_params {
            let on_line: Vec<(u64, &[u64])> = keys
                .iter()
                .filter(|key| univariate || key[1 - p] == 0)
                .filter_map(|key| {
                    let values = grid.samples.get(key)?;
                    Some((grid.values[p][usize::from(key[p])], values.as_slice()))
                })
                .collect();
            push_lines(&mut lines[p], &probe, &on_line, grid.z, workers, cx.check)?;
        }
        for p in 0..n_params {
            converged[p] = lines[p].iter().all(Thiele::converged);
            lengths[p] = lines[p].iter().map(Thiele::points).max().unwrap_or(0);
        }
        if fault(Fault::Degree) || lengths.iter().any(|&l| l > MAX_THIELE) {
            return Ok(Attempt::Declined(format!(
                "Thiele lengths {lengths:?} beyond {MAX_THIELE} in {}",
                names.join(", ")
            )));
        }
        let bound = estimate(lengths);
        if mode != Mode::Force && bound > limit_secs {
            return Ok(Attempt::Declined(format!(
                "after {probe_passes} probe passes ({:.1} s) its Thiele lengths are at least {lengths:?} in {}, an estimated reconstruction of at least {bound:.0} s beyond its limit of {}",
                probe_started.elapsed().as_secs_f64(),
                names.join(", "),
                cost.limit_reason(leaves, slots_estimate)
            )));
        }
    }
    let fr_points = points_for(lengths, univariate);
    let fr_secs = estimate(lengths);
    let outer = usize::from(!univariate && lengths[1] > lengths[0]);
    let probe_secs = probe_started.elapsed().as_secs_f64();
    let taken = mode == Mode::Force || fr_secs <= limit_secs;
    (cx.stage)(format!(
        "envelope: F_p reconstruction probe: Thiele lengths {} in {} after {probe_passes} passes over {} of {n_targets} targets ({probe_secs:.1} s; measured formation {:.2} s and expansion {:.2} s a pass); about {fr_points} points, estimated {fr_secs:.0} s against a limit of {}: {}",
        if univariate { format!("{}", lengths[0]) } else { format!("{}/{}", lengths[0], lengths[1]) },
        names.join("/"),
        probe_targets.len(),
        timing.form_secs / probe_passes.max(1) as f64,
        timing.expand_secs / probe_passes.max(1) as f64,
        cost.limit_reason(leaves, slots_estimate),
        match (mode, taken) {
            (Mode::Force, _) => "forced",
            (_, true) => "taken",
            (_, false) => "declined",
        },
    ))?;
    if !taken {
        return Ok(Attempt::Declined(format!(
            "its estimate of {fr_secs:.0} s exceeds its limit of {}",
            cost.limit_reason(leaves, slots_estimate)
        )));
    }
    // A safety net for an estimate the probe got badly wrong.
    let budget = Budget {
        started,
        secs: (mode != Mode::Force).then_some(BUDGET_FACTOR * fr_secs + BUDGET_SLACK_SECS),
    };
    let accs = prober.accs.into_inner().unwrap_or_else(|p| p.into_inner());
    // ---- The other targets' support.
    let (support, _admitted_rest, accs) = if partial {
        // Only the probe's targets were sampled at its points: the first
        // prime samples every target again (a failed point stays failed).
        grid.samples.clear();
        held.release();
        (cx.check)()?;
        let rest_started = Instant::now();
        let mut probed = vec![false; n_targets];
        for &t in &probe_targets {
            probed[t] = true;
        }
        let rest: Vec<usize> = (0..n_targets).filter(|&t| !probed[t]).collect();
        let rest_pre = pre.subset(&rest);
        let rest_needed = program.needed(rest_pre.targets.iter().copied());
        let discovering = Sampler {
            program: &program,
            support: &rest_pre,
            seeds: &state.seeds,
            unknowns,
            workers,
            n_params,
            check: cx.check,
            accs: Mutex::new(accs),
            helpers: &helpers,
        };
        let found_rest = match discovering.discover(&pd1, &mut buffers.values, &points, Some(&rest_needed))? {
            Ok(found) => found.leaves,
            Err(reason) => return Ok(Attempt::Declined(format!("discovery: {reason}"))),
        };
        let accs = discovering.accs.into_inner().unwrap_or_else(|p| p.into_inner());
        let (mut from_probe, mut from_rest) = (0..probe_targets.len(), found_rest.into_iter());
        let mut found: Vec<Vec<u32>> = (0..n_targets)
            .map(|t| {
                if probed[t] {
                    probe_support.leaves_of(from_probe.next().expect("a probed target")).to_vec()
                } else {
                    from_rest.next().expect("another target")
                }
            })
            .collect();
        miss(&mut found);
        let support = Support::with_leaves(pre.targets, found);
        let more = support.slots().saturating_sub(probe_slots) * std::mem::size_of::<Lane>();
        if held.base + more > room {
            return Ok(Attempt::Declined(format!(
                "its {} functions would exceed the memory ceiling of {:.1} GB",
                support.slots(),
                gb(ceiling as f64)
            )));
        }
        let admitted = (cx.govern)(more)?;
        held.base += more;
        buffers.out = vec![[0; LANES]; support.slots()];
        (cx.stage)(format!(
            "envelope: F_p reconstruction support: {n_targets} targets onto {} leaves, {} target-leaf functions nonzero at 8 points ({:.1} s for the other {} targets)",
            support.distinct,
            support.slots(),
            rest_started.elapsed().as_secs_f64(),
            rest.len()
        ))?;
        (support, Some(admitted), accs)
    } else {
        (probe_support, None, accs)
    };
    let slots = support.slots();
    let sampler = Sampler {
        program: &program,
        support: &support,
        seeds: &state.seeds,
        unknowns,
        workers,
        n_params,
        check: cx.check,
        accs: Mutex::new(accs),
        helpers: &helpers,
    };
    // ---- The primes, and the verification of their lifts at fresh points
    // modulo fresh primes. A wrong lift that the verification alone was to
    // confirm (the tail) gets another prime (Review E2b L6); any other
    // failure declines.
    let owners = support.owners();
    let mut lifts: Vec<Lift> = (0..slots).map(|_| Lift::default()).collect();
    let mut open: Vec<usize> = (0..slots).collect();
    // Slots confirmed by the verification alone, and slots it reopened
    // (confirmed by a prime from then on).
    let mut tail = vec![false; slots];
    let mut reopened_slot = vec![false; slots];
    let mut used_primes = Vec::new();
    let mut prime_grids = Vec::new();
    let mut first = Some((pd1, grid));
    let mut tries = 0usize;
    let mut by_verification = 0usize;
    let mut reopened = 0usize;
    let mut verification = verification_primes();
    let mut verify_secs = 0.0f64;
    let mut round = 0usize;
    let (lifted, checked) = loop {
        while !open.is_empty() {
            tries += 1;
            if tries > MAX_PRIMES {
                return Ok(Attempt::Declined(format!(
                    "{} functions still open after {MAX_PRIMES} primes",
                    open.len()
                )));
            }
            let (pd, mut grid, sizes) = match first.take() {
                Some((pd, grid)) => {
                    let sizes = grid_size(lengths[outer], lengths[1 - outer], univariate);
                    (pd, grid, sizes)
                }
                None => {
                    let q = primes.next().expect("primes below 2^62");
                    let Some(pd) = prime_data(cx.sources, &indices, &exact.positions, &program, q) else {
                        skipped_primes += 1;
                        continue;
                    };
                    held.release();
                    let (o, i) = open.iter().fold((0, 0), |(o, i), &s| {
                        (o.max(lifts[s].outer_points), i.max(lifts[s].inner_points))
                    });
                    (pd, Grid::new(q, univariate), grid_size(o, i, univariate))
                }
            };
            let q = pd.z.q;
            let mut size = [0usize; 2];
            size[outer] = sizes.0;
            size[1 - outer] = sizes.1;
            for (p, &n) in size.iter().enumerate().take(n_params) {
                grid.grow(p, n.max(grid.values[p].len()), &mut draw);
            }
            let mut expand = vec![false; support.targets.len()];
            for &s in &open {
                expand[owners[s] as usize] = true;
            }
            let expand = (open.len() < slots).then_some(expand);
            // The formation the open targets need (all of it for every target).
            let needed = expand.as_ref().map(|e| {
                program.needed(e.iter().zip(&support.targets).filter(|(open, _)| **open).map(|(_, &c)| c))
            });
            let share = needed.as_ref().map_or(1.0, |n| n.iter().filter(|x| **x).count() as f64 / n.len().max(1) as f64);
            // An unlucky prime (a test fault): every point of the second
            // sampling prime fails.
            let unlucky = fault(Fault::Unlucky) && sampling_primes().nth(1) == Some(q);
            let mut reconstruct_secs = 0.0;
            let filled = fill(
                &mut grid,
                &open,
                univariate,
                outer,
                &mut draw,
                workers,
                cx.check,
                &mut reconstruct_secs,
                &mut |grid, keys| {
                    let sampled = sample(
                        &sampler,
                        &pd,
                        &mut buffers,
                        grid,
                        keys,
                        expand.as_deref(),
                        needed.as_deref(),
                        lenient,
                        &mut held,
                        &mut timing,
                        &budget,
                    )?;
                    if unlucky {
                        let keys: Vec<[u16; 2]> = grid.samples.keys().copied().collect();
                        for key in keys {
                            grid.samples.remove(&key);
                            grid.failed.insert(key);
                        }
                    }
                    Ok(sampled)
                },
            )?;
            timing.reconstruct_secs += reconstruct_secs;
            let images = match filled {
                Err(reason) => return Ok(Attempt::Declined(reason)),
                Ok(Filled::Unlucky) => {
                    // Most of its points failed.
                    skipped_primes += 1;
                    continue;
                }
                Ok(Filled::Images(images)) => images,
            };
            for (&s, image) in open.iter().zip(&images) {
                lifts[s].feed(image, q);
            }
            used_primes.push(q);
            prime_grids.push(if share < 1.0 {
                format!("{}x{} forming {:.0}% of the rows", grid.values[0].len(), grid.values[1].len(), 100.0 * share)
            } else {
                format!("{}x{}", grid.values[0].len(), grid.values[1].len())
            });
            open.retain(|&s| !lifts[s].done);
            // A small tail of lifts with bits to spare: the verification at
            // fresh points modulo fresh primes confirms them rather than a
            // whole prime (not a lift it reopened).
            if !open.is_empty() && open.len() as f64 <= tail_share() * slots as f64 {
                let before = open.len();
                open.retain(|&s| {
                    let confirmed = !reopened_slot[s] && lifts[s].margin().is_some_and(|m| m >= TAIL_MARGIN);
                    tail[s] |= confirmed;
                    !confirmed
                });
                by_verification += before - open.len();
            }
        }
        let mut lifted: Vec<Lifted> = lifts
            .iter()
            .map(|l| Lifted::new(&l.shape, l.candidate.as_ref().expect("an accepted lift has a candidate")))
            .collect();
        // A wrong lift (tests), in the first round only: one confirmed by a
        // prime (`Verify`) or by the verification alone (`VerifyTail`).
        if round == 0 {
            for (wrong, in_tail) in [(fault(Fault::Verify), false), (fault(Fault::VerifyTail), true)] {
                if wrong
                    && let Some(s) = (0..slots).find(|&s| !lifted[s].is_zero() && tail[s] == in_tail)
                {
                    lifted[s].numerator[0].1 += 1;
                }
            }
        }
        let verify_started = Instant::now();
        let mut failed = vec![false; slots];
        let mut failures = Vec::new();
        let mut first_failure = None;
        let mut checked = 0usize;
        let mut verified_primes = 0usize;
        while verified_primes < 2 {
            let q = verification.next().expect("primes below 2^61");
            let Some(pd) = prime_data(cx.sources, &indices, &exact.positions, &program, q) else { continue };
            let z = Zp { q };
            let mut taken = [Vec::new(), Vec::new()];
            let points: Vec<[u64; 2]> = (0..LANES)
                .map(|_| {
                    let mut point = [0u64; 2];
                    for p in 0..n_params {
                        point[p] = draw.fresh(q, &taken[p]);
                        taken[p].push(point[p]);
                    }
                    point
                })
                .collect();
            let pass = sampler.pass(&pd, &mut buffers, &points, None, None, false)?;
            timing.points += LANES;
            timing.add(&pass);
            if let Some(reason) = pass.nongeneric {
                return Ok(Attempt::Declined(format!("verification: {reason}")));
            }
            let mut good = 0usize;
            for (point, lane) in points.iter().zip(&pass.lanes) {
                let Some(values) = lane else { continue };
                good += 1;
                for (s, l) in lifted.iter().enumerate() {
                    let reason = match l.eval(z, point) {
                        Some(v) if v == values[s] => {
                            checked += 1;
                            continue;
                        }
                        None => format!("the denominator of function {s} vanishes at a fresh point modulo {q}"),
                        Some(_) => format!(
                            "function {s} (target {:?}, leaf {:?}) differs from the replay at a fresh point modulo {q}",
                            state.keys[support.targets[owners[s] as usize] as usize],
                            state.keys[support.leaves[s] as usize]
                        ),
                    };
                    if !std::mem::replace(&mut failed[s], true) {
                        failures.push(s);
                    }
                    first_failure.get_or_insert(reason);
                }
            }
            if good < LANES - 2 {
                return Ok(Attempt::Declined(format!("verification: {} of {LANES} fresh points failed", LANES - good)));
            }
            verified_primes += 1;
        }
        verify_secs += verify_started.elapsed().as_secs_f64();
        let Some(reason) = first_failure else { break (lifted, checked) };
        if failures.iter().all(|&s| tail[s]) && tries < MAX_PRIMES {
            for &s in &failures {
                tail[s] = false;
                reopened_slot[s] = true;
            }
            by_verification -= failures.len();
            reopened += failures.len();
            open = failures;
            round += 1;
            continue;
        }
        return Ok(Attempt::Declined(format!("verification: {reason}")));
    };
    // ---- The independent check against the modular elimination (H1).
    // The passes are over: their lane accumulators (`unknowns` x 73 bytes
    // each, one per admitted worker) and buffers go before the check takes
    // its own accumulators (`unknowns` x 9 bytes each, at most one per
    // worker), so the check stays within the bytes admitted for the passes
    // (Review E4 L3).
    drop(sampler);
    drop(buffers);
    let modular_started = Instant::now();
    let point = [exact.point[0], exact.point.get(1).copied().unwrap_or(0)];
    let modular = match check_modular(
        unknowns,
        &|acc, target| state.expand(acc, target),
        &|column| format!("{:?}", state.keys[column as usize]),
        &support,
        &lifted,
        point,
        workers,
        cx.check,
        fault(Fault::Modular),
    )? {
        Ok(compared) => compared,
        Err(reason) => return Ok(Attempt::Declined(format!("the modular elimination: {reason}"))),
    };
    let modular_secs = modular_started.elapsed().as_secs_f64();
    // ---- The rules: canonical coefficients, guards, strict descent.
    let assemble_started = Instant::now();
    let one = <Coefficient as FromNumeratorAndDenominator<IntegerRing, IntegerRing, u16>>::from_num_den(
        exact.one.clone(),
        exact.one.clone(),
        &Z,
        false,
    );
    let coefficients: Vec<Option<Coefficient>> = par_map(workers, slots, cx.check, &|s| {
        let l = &lifted[s];
        if l.is_zero() {
            return None;
        }
        let poly = |terms: &[([u16; 2], rug::Integer)]| {
            let mut out = exact.zero_poly.clone();
            for (e, c) in terms {
                out.append_monomial(symbolica_integer(c), &e[..n_params]);
            }
            out
        };
        Some(<Coefficient as FromNumeratorAndDenominator<IntegerRing, IntegerRing, u16>>::from_num_den(
            poly(&l.numerator),
            poly(&l.denominator),
            &Z,
            true,
        ))
    })?;
    // Guards: the irreducible factors of every nonconstant denominator.
    let mut seen: HashSet<&CoefficientPolynomial> = HashSet::new();
    let denominators: Vec<&CoefficientPolynomial> = coefficients
        .iter()
        .flatten()
        .map(|c| &c.denominator)
        .filter(|d| !d.is_constant() && seen.insert(d))
        .collect();
    let factored = par_map(workers, denominators.len(), cx.check, &|i| denominators[i].factor())?;
    let mut guard_table = GuardTable::default();
    let mut guards_of: HashMap<&CoefficientPolynomial, Vec<u32>> = HashMap::new();
    for (den, factors) in denominators.iter().zip(factored) {
        let ids: Vec<u32> = factors
            .into_iter()
            .filter(|(f, _)| !f.is_constant())
            .map(|(f, _)| guard_table.intern(f))
            .collect();
        guards_of.insert(*den, ids);
    }
    let descends = |target: u32, leaf: u32| -> std::result::Result<(), String> {
        let (key, leaf_key) = (state.keys[target as usize], state.keys[leaf as usize]);
        let lhs = NativeIntegral::numeric(key).map_err(|_| format!("target {key:?} is not a concrete integral"))?;
        let rhs = NativeIntegral::numeric(leaf_key).map_err(|_| format!("leaf {leaf_key:?} is not a concrete integral"))?;
        if leaf <= target || compare(&state.orders, false, &(key, lhs), &(leaf_key, rhs)) != Ordering::Less {
            return Err(format!("the rule of {key:?} does not descend to {leaf_key:?}"));
        }
        Ok(())
    };
    let (pivots, terms, zero_slots) = match rules_of(&support, &coefficients, &one, &guards_of, &descends) {
        Ok(rules) => rules,
        Err(reason) => return Ok(Attempt::Declined(reason)),
    };
    let assemble_secs = assemble_started.elapsed().as_secs_f64();
    let max_bits = lifted.iter().map(Lifted::bits).max().unwrap_or(0);
    let (max_num, max_den) = lifted.iter().fold(([0u16; 2], [0u16; 2]), |(n, d), l| {
        let fold = |acc: [u16; 2], terms: &[([u16; 2], rug::Integer)]| {
            terms.iter().fold(acc, |a, (e, _)| [a[0].max(e[0]), a[1].max(e[1])])
        };
        (fold(n, &l.numerator), fold(d, &l.denominator))
    });
    let mut by_primes: BTreeMap<usize, usize> = BTreeMap::new();
    for l in &lifts {
        *by_primes.entry(l.primes).or_default() += 1;
    }
    (cx.stage)(format!(
        "envelope: {} target rules ({terms} terms; {zero_slots} of {slots} functions zero) by F_p reconstruction in {:.1} s: degrees in {} numerator <= {:?}, denominator <= {:?}, coefficients <= {max_bits} bits; {} primes ({}; functions by primes {:?}, {by_verification} confirmed by the verification alone, {reopened} reopened by it; {skipped_primes} primes skipped), {} points in {} passes ({:.1} s of passes, probe {probe_secs:.1} s), reconstruction {:.1} s; {checked} values verified at 2 x {LANES} fresh points modulo fresh primes ({verify_secs:.1} s); {modular} values equal to the modular elimination's ({modular_secs:.1} s); {} guard factors; assembly {assemble_secs:.1} s",
        pivots.len(),
        started.elapsed().as_secs_f64(),
        names.join("/"),
        &max_num[..n_params],
        &max_den[..n_params],
        used_primes.len(),
        prime_grids.join(", "),
        by_primes,
        timing.points,
        timing.passes,
        timing.pass_secs,
        timing.reconstruct_secs,
        guard_table.bases.len(),
    ))?;
    Ok(Attempt::Rules(Replayed {
        pivots,
        guard_bases: guard_table.bases,
        rows: program.leads.len(),
        depths: program.levels.len(),
        helpers: helpers.load(Atomic::Acquire),
        reconstructed: Some(format!("{} primes, {} points", used_primes.len(), timing.points)),
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reduction::ReductionBackend as _;

    fn q1() -> u64 {
        sampling_primes().next().unwrap()
    }

    // ---- Arithmetic and primes.

    #[test]
    fn montgomery_lanes_match_plain_arithmetic() {
        for q in sampling_primes().take(3).chain([1_000_000_007, 3]) {
            let (m, z) = (Mont::new(q), Zp { q });
            let mut draw = Draw(7);
            for _ in 0..2000 {
                let (a, b) = (draw.fresh(q, &[]), draw.fresh(q, &[]));
                let (ma, mb) = (m.to(a), m.to(b));
                assert_eq!(m.from(ma), a);
                assert_eq!(m.from(m.mul(ma, mb)), z.mul(a, b));
                assert_eq!(m.from(m.add(ma, mb)), z.add(a, b));
                assert_eq!(m.from(m.sub(ma, mb)), z.sub(a, b));
                assert_eq!(m.from(m.pow(ma, 13)), z.pow(a, 13));
                if a != 0 {
                    assert_eq!(m.from(m.mul(m.inv(ma), ma)), 1);
                    assert_eq!(z.mul(z.inv(a), a), 1);
                }
            }
        }
    }

    #[test]
    fn sampling_and_verification_primes_are_distinct_large_primes() {
        let sampling: Vec<u64> = sampling_primes().take(12).collect();
        let verification: Vec<u64> = verification_primes().take(12).collect();
        for w in sampling.windows(2).chain(verification.windows(2)) {
            assert!(w[0] > w[1]);
        }
        for &q in &sampling {
            assert!(is_prime(q) && q < 1 << 62 && q > 1 << 61, "{q}");
        }
        for &q in &verification {
            assert!(is_prime(q) && q < (1 << 61) - 1 && q > 1 << 60, "{q}");
            assert!(!sampling.contains(&q));
        }
        assert!(!is_prime((1 << 61) + 1) && is_prime((1 << 61) - 1));
    }

    #[test]
    fn the_switch_takes_auto_force_or_off_and_rejects_anything_else() {
        assert_eq!(parse_mode(None).unwrap(), Mode::Auto);
        assert_eq!(parse_mode(Some("")).unwrap(), Mode::Auto);
        assert_eq!(parse_mode(Some(" auto ")).unwrap(), Mode::Auto);
        assert_eq!(parse_mode(Some("force")).unwrap(), Mode::Force);
        assert_eq!(parse_mode(Some("off")).unwrap(), Mode::Off);
        for bad in ["on", "1", "Force", "exact"] {
            let error = parse_mode(Some(bad)).unwrap_err().to_string();
            assert!(error.contains(MODE_VARIABLE), "{error}");
        }
    }

    // ---- Thiele.

    /// `n(x) / d(x)` modulo `q`, `None` at a pole.
    fn ratio(z: Zp, n: &[u64], d: &[u64], x: u64) -> Option<u64> {
        let eval = |p: &[u64]| p.iter().rev().fold(0, |acc, &c| z.add(z.mul(acc, x), c));
        let den = eval(d);
        (den != 0).then(|| z.mul(eval(n), z.inv(den)))
    }

    fn univariate(z: Zp, n: &[u64], d: &[u64], xs: impl IntoIterator<Item = u64>) -> Thiele {
        thiele(z, xs.into_iter().filter_map(|x| Some((x, ratio(z, n, d, x)?)))).expect("converges")
    }

    #[test]
    fn thiele_reconstructs_zero_constants_and_polynomials() {
        let z = Zp { q: q1() };
        assert_eq!(univariate(z, &[], &[1], 1..).rational(z), (vec![], vec![1]));
        assert_eq!(univariate(z, &[42], &[1], 1..).rational(z), (vec![42], vec![1]));
        // A polynomial of degree d takes 2d nodes.
        let t = univariate(z, &[1, 0, 0, 5], &[1], 1..);
        assert_eq!(t.rational(z), (vec![1, 0, 0, 5], vec![1]));
        assert_eq!(t.points(), 6 + CHECK);
    }

    #[test]
    fn thiele_handles_a_vanishing_constant_term_and_a_non_monic_denominator() {
        let z = Zp { q: q1() };
        // 3x / (5x^2 + 7): monic denominator x^2 + 7/5.
        let (n, d) = univariate(z, &[0, 3], &[7, 0, 5], 1..).rational(z);
        let fifth = z.inv(5);
        assert_eq!(n, vec![0, z.mul(3, fifth)]);
        assert_eq!(d, vec![z.mul(7, fifth), 0, 1]);
        // x^2 / (x^2 + x): the common factor x goes.
        let (n, d) = univariate(z, &[0, 0, 1], &[0, 1, 1], 1..).rational(z);
        assert_eq!((n, d), (vec![0, 1], vec![1, 1]));
    }

    /// The probe's lines pushed on four threads take exactly the pushes of
    /// the sequential loop, and more than one thread pushed them (Review E4
    /// L7: on a private helper count, `HELPER_POOL`, so that no other test
    /// holds its helpers; the first chunk's thread waits, at most a minute,
    /// until another thread takes a chunk, so the check does not depend on
    /// the host's load).
    #[test]
    fn the_probes_lines_on_several_threads_take_the_sequential_pushes() {
        static COUNT: AtomicUsize = AtomicUsize::new(0);
        super::super::HELPER_POOL.set(Some((&COUNT, 8)));
        let z = Zp { q: q1() };
        let mut draw = Draw(11);
        // Rational functions of degrees 0 to 5 over 3 to 4, by slot: 6
        // chunks of probed lines.
        let slots = 12 * PUSH_CHUNK;
        let coefficients: Vec<(Vec<u64>, Vec<u64>)> = (0..slots)
            .map(|s| {
                let num = (0..=s % 6).map(|_| draw.fresh(z.q, &[])).collect();
                let den = (0..=3 + s % 2).map(|_| draw.fresh(z.q, &[])).collect();
                (num, den)
            })
            .collect();
        let eval = |c: &[u64], x: u64| c.iter().rev().fold(0, |acc, &a| z.add(z.mul(acc, x), a));
        let probe: Vec<usize> = (0..slots).step_by(2).collect();
        let mut sequential = vec![Thiele::default(); probe.len()];
        let mut parallel = vec![Thiele::default(); probe.len()];
        for _pass in 0..3 {
            let xs: Vec<u64> = (0..LANES).map(|_| draw.fresh(z.q, &[])).collect();
            let values: Vec<Vec<u64>> = xs
                .iter()
                .map(|&x| {
                    coefficients
                        .iter()
                        .map(|(n, d)| z.mul(eval(n, x), z.inv(eval(d, x))))
                        .collect()
                })
                .collect();
            let points: Vec<(u64, &[u64])> = xs.iter().zip(&values).map(|(&x, v)| (x, v.as_slice())).collect();
            for &(x, values) in &points {
                for (line, &s) in sequential.iter_mut().zip(&probe) {
                    if !line.converged() {
                        line.push(z, x, values[s]);
                    }
                }
            }
            let threads: Mutex<HashSet<std::thread::ThreadId>> = Mutex::new(HashSet::new());
            let taken = |_: usize| {
                let me = std::thread::current().id();
                let first = {
                    let mut seen = threads.lock().unwrap();
                    seen.insert(me);
                    seen.len() == 1
                };
                if first {
                    let deadline = Instant::now() + Duration::from_secs(60);
                    while threads.lock().unwrap().len() < 2 && Instant::now() < deadline {
                        std::thread::sleep(Duration::from_millis(1));
                    }
                }
            };
            push_lines_observed(&mut parallel, &probe, &points, z, 4, &|| Ok(()), &taken).unwrap();
            let threads = threads.into_inner().unwrap().len();
            assert!(threads > 1, "the lines were pushed on {threads} thread");
            assert_eq!(COUNT.load(Atomic::Acquire), 0, "every helper returned its thread");
        }
        for (a, b) in sequential.iter().zip(&parallel) {
            assert_eq!((&a.nodes, &a.a, a.agreed, a.skipped), (&b.nodes, &b.a, b.agreed, b.skipped));
        }
        assert!(sequential.iter().all(Thiele::converged));
        assert!(sequential.iter().any(|t| t.points() > 8));
        super::super::HELPER_POOL.set(None);
    }

    #[test]
    fn thiele_skips_poles_and_degenerate_points() {
        let z = Zp { q: q1() };
        // 1 / (x - 2) (x - 3), sampled through its poles: they are left out.
        let d = pmul(z, &[z.neg(2), 1], &[z.neg(3), 1]);
        let (n, dd) = univariate(z, &[1], &d, 1..).rational(z);
        assert_eq!((n, dd), (vec![1], d));
        // x^2 at 1, 2, then -1: its value equals the first node's, a zero
        // difference.
        let xs = [1, 2, z.neg(1), 3, 4, 5, 6, 7, 8, 9, 10];
        let t = univariate(z, &[0, 0, 1], &[1], xs);
        assert!(t.skipped > 0);
        assert_eq!(t.rational(z), (vec![0, 0, 1], vec![1]));
        // A fraction too short for its points never converges.
        let f = |x: u64| ratio(z, &[1, 2, 3, 4, 5, 6, 7], &[1, 0, 1], x).unwrap();
        assert!(thiele(z, (10..16).map(|x| (x, f(x)))).is_none());
    }

    // ---- One slot's image.

    /// A bivariate polynomial: `(exponents by parameter, coefficient)`.
    type Poly2 = Vec<([u16; 2], u64)>;

    fn eval2(z: Zp, p: &Poly2, point: [u64; 2]) -> u64 {
        p.iter().fold(0, |acc, (e, c)| {
            z.add(acc, z.mul(*c, z.mul(z.pow(point[0], u64::from(e[0])), z.pow(point[1], u64::from(e[1])))))
        })
    }

    fn random2(draw: &mut Draw, q: u64, degrees: [u16; 2], density: u64) -> Poly2 {
        let mut out = Vec::new();
        for a in 0..=degrees[0] {
            for b in 0..=degrees[1] {
                let lead = a == degrees[0] && b == degrees[1];
                if lead || draw.fresh(q, &[]) % 100 < density {
                    out.push(([a, b], draw.fresh(q, &[0])));
                }
            }
        }
        out
    }

    /// The image `reconstruct_slot` must give for `n / d` (coprime), whose
    /// denominator's leading term (highest inner degree, then outer) is one.
    fn expected(z: Zp, n: &Poly2, d: &Poly2, outer: usize) -> Vec<(u8, [u16; 2], u64)> {
        let inner = 1 - outer;
        let lead = d.iter().max_by_key(|(e, _)| (e[inner], e[outer])).unwrap().1;
        let scale = z.inv(lead);
        let mut terms: Vec<(u8, [u16; 2], u64)> = n
            .iter()
            .filter(|(_, c)| *c != 0)
            .map(|(e, c)| (0u8, *e, z.mul(*c, scale)))
            .chain(d.iter().filter(|(_, c)| *c != 0).map(|(e, c)| (1u8, *e, z.mul(*c, scale))))
            .collect();
        terms.sort_unstable();
        terms
    }

    fn no_check() -> Result<()> {
        Ok(())
    }

    /// Samples of `functions` at `keys` of `grid`: a point fails where a
    /// denominator vanishes, at a key of `poles`, or everywhere when
    /// `unlucky`.
    fn sample_functions(
        grid: &mut Grid,
        keys: &[[u16; 2]],
        functions: &[(Poly2, Poly2)],
        poles: &[[u16; 2]],
        unlucky: bool,
    ) {
        let z = grid.z;
        for &key in keys {
            let point = grid.point(key);
            let values: Option<Vec<u64>> = functions
                .iter()
                .map(|(n, d)| {
                    let den = eval2(z, d, point);
                    (den != 0 && !poles.contains(&key) && !unlucky).then(|| z.mul(eval2(z, n, point), z.inv(den)))
                })
                .collect();
            match values {
                Some(values) => {
                    grid.samples.insert(key, values);
                }
                None => {
                    grid.failed.insert(key);
                }
            }
        }
    }

    /// A grid of 3 x 3 points (3 for one parameter), as [`fill_functions`]
    /// starts from.
    fn start_grid(q: u64, univariate: bool, draw: &mut Draw) -> Grid {
        let mut grid = Grid::new(q, univariate);
        grid.grow(0, 3, draw);
        if !univariate {
            grid.grow(1, 3, draw);
        }
        grid
    }

    /// The production loop of one prime ([`fill`], on two threads) over
    /// `functions`, from [`start_grid`].
    fn fill_functions(
        q: u64,
        functions: &[(Poly2, Poly2)],
        univariate: bool,
        outer: usize,
        poles: &[[u16; 2]],
        unlucky: bool,
    ) -> std::result::Result<Filled, String> {
        let mut draw = Draw(99);
        let mut grid = start_grid(q, univariate, &mut draw);
        let open: Vec<usize> = (0..functions.len()).collect();
        let mut secs = 0.0;
        fill(&mut grid, &open, univariate, outer, &mut draw, 2, &no_check, &mut secs, &mut |grid, keys| {
            sample_functions(grid, keys, functions, poles, unlucky);
            Ok(Ok(()))
        })
        .unwrap()
    }

    /// The images [`fill`] gives for `functions`.
    fn drive(q: u64, functions: &[(Poly2, Poly2)], univariate: bool, outer: usize, poles: &[[u16; 2]]) -> Vec<Image> {
        match fill_functions(q, functions, univariate, outer, poles, false) {
            Ok(Filled::Images(images)) => images,
            Ok(Filled::Unlucky) => panic!("an unlucky prime"),
            Err(reason) => panic!("{reason}"),
        }
    }

    #[test]
    fn bivariate_images_are_the_normalized_functions_in_either_orientation() {
        let q = q1();
        let z = Zp { q };
        let mut draw = Draw(3);
        let x0 = |p: &[([u16; 2], u64)]| p.to_vec();
        let functions: Vec<(Poly2, Poly2)> = vec![
            // Generic, denser in the first parameter.
            (random2(&mut draw, q, [4, 2], 60), random2(&mut draw, q, [3, 2], 60)),
            // A vanishing constant term above and below.
            (x0(&[([1, 1], 1)]), x0(&[([1, 0], 1), ([0, 1], 1), ([1, 1], 3)])),
            // A non-monic denominator without a constant in the outer one.
            (x0(&[([0, 0], 7)]), x0(&[([2, 2], 5), ([0, 0], 3)])),
            // A polynomial, and zero.
            (random2(&mut draw, q, [2, 3], 50), x0(&[([0, 0], 1)])),
            (Vec::new(), x0(&[([0, 0], 1)])),
            // Replays failing at two grid points (a vanishing lead).
            (x0(&[([0, 1], 2)]), x0(&[([1, 0], 1), ([0, 0], 1)])),
        ];
        for outer in [0, 1] {
            let images = drive(q, &functions, false, outer, &[[0, 1], [2, 0]]);
            for ((n, d), image) in functions.iter().zip(&images) {
                if n.is_empty() {
                    assert_eq!(image.terms, Image::zero().terms);
                } else {
                    assert_eq!(image.terms, expected(z, n, d, outer), "{n:?} / {d:?}, outer {outer}");
                }
            }
        }
    }

    /// One parameter is always the outer one (index 0): the driver takes
    /// `outer = 0` whenever it is univariate, and the grid's second
    /// parameter holds one unused value.
    #[test]
    fn univariate_images_are_monic_in_their_parameter() {
        let q = q1();
        let z = Zp { q };
        let functions: Vec<(Poly2, Poly2)> = vec![
            (vec![([1, 0], 3)], vec![([0, 0], 7), ([2, 0], 5)]),
            (vec![([0, 0], 1), ([3, 0], 4)], vec![([0, 0], 1)]),
            (Vec::new(), vec![([0, 0], 1)]),
        ];
        let images = drive(q, &functions, true, 0, &[[1, 0]]);
        assert_eq!(images[0].terms, expected(z, &functions[0].0, &functions[0].1, 1));
        assert_eq!(images[1].terms, expected(z, &functions[1].0, &functions[1].1, 1));
        assert_eq!(images[2].terms, Image::zero().terms);
        assert_eq!(images[0].inner_points, 1);
        assert_eq!(grid_size(9, 5, true), (11, 1));
    }

    /// `x y + 1` over `(x - a) y^2 + y + 1` with `a` the second outer value
    /// of the grid (in either orientation): at `x = a` the inner fraction
    /// loses its leading denominator term, so that outer value is left out
    /// (the `used` rows) and the image is still the function's.
    #[test]
    fn a_vanishing_inner_leading_coefficient_leaves_out_that_outer_value() {
        let q = q1();
        let z = Zp { q };
        let mut draw = Draw(99);
        let grid = start_grid(q, false, &mut draw);
        for outer in [0usize, 1] {
            let inner = 1 - outer;
            let a = grid.values[outer][1];
            let e = |o: u16, i: u16| {
                let mut e = [0u16; 2];
                e[outer] = o;
                e[inner] = i;
                e
            };
            let n: Poly2 = vec![(e(1, 1), 1), (e(0, 0), 1)];
            let d: Poly2 = vec![(e(1, 2), 1), (e(0, 2), z.neg(a)), (e(0, 1), 1), (e(0, 0), 1)];
            // The special outer value is on the grid: the inner fraction there
            // has a shorter denominator.
            let x = grid.values[outer][1];
            let at = |y: u64| {
                let mut point = [0u64; 2];
                point[outer] = x;
                point[inner] = y;
                z.mul(eval2(z, &n, point), z.inv(eval2(z, &d, point)))
            };
            let special = thiele(z, (1..20).map(|y| (y, at(y)))).unwrap().rational(z);
            assert_eq!(special.1.len(), 2, "{special:?}");
            let images = drive(q, &[(n.clone(), d.clone())], false, outer, &[]);
            assert_eq!(images[0].terms, expected(z, &n, &d, outer), "outer {outer}");
        }
    }

    #[test]
    fn a_grid_beyond_its_caps_declines_and_a_prime_whose_points_fail_is_unlucky() {
        let q = q1();
        // Degree 200 in one parameter: Thiele needs more than MAX_THIELE + 8
        // values.
        let steep: Vec<(Poly2, Poly2)> = vec![(vec![([200, 0], 1), ([0, 0], 3)], vec![([0, 0], 1)])];
        for (univariate, outer) in [(true, 0), (false, 0)] {
            match fill_functions(q, &steep, univariate, outer, &[], false) {
                Err(reason) => assert!(reason.contains("does not reconstruct every function"), "{reason}"),
                Ok(_) => panic!("a grid beyond the caps reconstructed"),
            }
        }
        // Every point fails: the prime is unlucky and the driver moves on.
        let tame: Vec<(Poly2, Poly2)> = vec![(vec![([1, 1], 2)], vec![([0, 0], 1), ([1, 0], 1)])];
        assert!(matches!(fill_functions(q, &tame, false, 1, &[], true), Ok(Filled::Unlucky)));
        // The sizes stay within the caps.
        const { assert!((MAX_THIELE + 8) * (MAX_THIELE + 8) <= MAX_GRID) };
    }

    // ---- Across primes.

    /// The image of `terms` (exact rationals) modulo `q`.
    fn image_of(terms: &[(u8, [u16; 2], rug::Rational)], q: u64) -> Image {
        let z = Zp { q };
        let mut out: Vec<_> = terms.iter().map(|(s, e, r)| (*s, *e, rational_mod(z, r).unwrap())).collect();
        out.sort_unstable();
        Image {
            terms: out,
            outer_points: 5,
            inner_points: 4,
        }
    }

    /// Feeds sampling primes until the lift is done: the primes it took.
    fn lift_all(lift: &mut Lift, terms: &[(u8, [u16; 2], rug::Rational)]) -> usize {
        for (k, q) in sampling_primes().take(MAX_PRIMES * 2).enumerate() {
            lift.feed(&image_of(terms, q), q);
            if lift.done {
                return k + 1;
            }
        }
        panic!("the lift never finished");
    }

    fn big(text: &str) -> rug::Integer {
        text.parse().unwrap()
    }

    #[test]
    fn wang_recovers_small_rationals_and_refuses_large_ones() {
        let q: Vec<u64> = sampling_primes().take(2).collect();
        let m = rug::Integer::from(q[0]) * q[1];
        let r = rug::Rational::from((big("-123456789123"), big("987654323")));
        let a = (r.numer() * rug::Integer::from(r.denom().invert_ref(&m).unwrap())) % &m;
        assert_eq!(wang(&a, &m), Some(r));
        // A numerator beyond sqrt(m / 2).
        let r = rug::Rational::from((rug::Integer::from(1) << 70u32, rug::Integer::from(3)));
        let a = (r.numer() * rug::Integer::from(r.denom().invert_ref(&m).unwrap())) % &m;
        assert_ne!(wang(&a, &m), Some(r));
    }

    #[test]
    fn a_lift_is_taken_only_once_another_prime_confirms_it() {
        let terms = vec![
            (0u8, [0u16, 0u16], rug::Rational::from((3, 7))),
            (1, [1, 0], rug::Rational::from((-5, 11))),
            (1, [2, 0], rug::Rational::from(1)),
        ];
        let mut lift = Lift::default();
        assert_eq!(lift_all(&mut lift, &terms), 2);
        assert_eq!(lift.primes, 2);
        let candidate = lift.candidate.unwrap();
        assert_eq!(candidate, terms.iter().map(|t| t.2.clone()).collect::<Vec<_>>());
    }

    #[test]
    fn large_coefficients_lift_over_several_primes() {
        let huge = rug::Rational::from((big("-170141183460469231731687303715884105727123456789"), big("1180591620717411303424")));
        let terms = vec![
            (0u8, [1u16, 2u16], huge.clone()),
            (0, [0, 0], rug::Rational::from((1, 2))),
            (1, [0, 1], rug::Rational::from(1)),
        ];
        let mut lift = Lift::default();
        let primes = lift_all(&mut lift, &terms);
        assert!(primes >= 4, "{primes}");
        let at = lift.shape.iter().position(|t| *t == (0, [1, 2])).unwrap();
        assert_eq!(lift.candidate.as_ref().unwrap()[at], huge);
        let lifted = Lifted::new(&lift.shape, lift.candidate.as_ref().unwrap());
        // Over Z without a common factor.
        let z = Zp { q: verification_primes().next().unwrap() };
        let point = [12345, 678];
        let value = |r: &rug::Rational| rational_mod(z, r).unwrap();
        let want = z.mul(
            z.add(z.mul(value(&huge), z.mul(point[0], z.mul(point[1], point[1]))), value(&terms[1].2)),
            z.inv(point[1]),
        );
        assert_eq!(lifted.eval(z, &point), Some(want));
        let mut g = rug::Integer::new();
        for (_, c) in lifted.numerator.iter().chain(&lifted.denominator) {
            g.gcd_mut(c);
        }
        assert_eq!(g, 1);
    }

    #[test]
    fn a_premature_lift_is_rejected_by_the_confirming_prime() {
        // v = 1/2 + q1: modulo q1 it is 1/2, which the first lift takes.
        let q = q1();
        let v = rug::Rational::from((rug::Integer::from(1) + rug::Integer::from(q) * 2u32, rug::Integer::from(2)));
        let terms = vec![(0u8, [0u16, 0u16], v.clone()), (1, [0, 0], rug::Rational::from(1))];
        let mut lift = Lift::default();
        lift.feed(&image_of(&terms, q), q);
        assert_eq!(lift.candidate.as_ref().unwrap()[0], rug::Rational::from((1, 2)));
        for q in sampling_primes().skip(1).take(MAX_PRIMES) {
            lift.feed(&image_of(&terms, q), q);
            if lift.done {
                break;
            }
        }
        assert!(lift.done && lift.primes >= 3, "{}", lift.primes);
        assert_eq!(lift.candidate.unwrap()[0], v);
    }

    #[test]
    fn an_unlucky_prime_with_a_smaller_image_is_skipped_and_a_larger_one_restarts() {
        let full = vec![
            (0u8, [1u16, 0u16], rug::Rational::from((2, 3))),
            (0, [0, 0], rug::Rational::from(5)),
            (1, [0, 0], rug::Rational::from(1)),
        ];
        // Modulo the first prime the x term vanished.
        let small = vec![full[1].clone(), full[2].clone()];
        let primes: Vec<u64> = sampling_primes().take(4).collect();
        let mut lift = Lift::default();
        lift.feed(&image_of(&small, primes[0]), primes[0]);
        lift.feed(&image_of(&full, primes[1]), primes[1]);
        assert!(!lift.done);
        assert_eq!(lift.shape.len(), 3);
        // Smaller again: skipped, neither confirming nor combining.
        lift.feed(&image_of(&small, primes[2]), primes[2]);
        assert!(!lift.done);
        assert_eq!(lift.primes, 1);
        lift.feed(&image_of(&full, primes[3]), primes[3]);
        assert!(lift.done);
        // By term order: the constant, then the x term, then the denominator.
        let want = [rug::Rational::from(5), rug::Rational::from((2, 3)), rug::Rational::from(1)];
        assert_eq!(lift.candidate.unwrap(), want);
    }

    #[test]
    fn a_lift_has_a_margin_only_with_bits_to_spare() {
        let q = q1();
        let mut lift = Lift::default();
        assert_eq!(lift.margin(), None);
        let small = vec![
            (0u8, [0u16, 0u16], rug::Rational::from((3, 7))),
            (1, [1, 0], rug::Rational::from((-5, 11))),
            (1, [2, 0], rug::Rational::from(1)),
        ];
        lift.feed(&image_of(&small, q), q);
        // 62 bits less one, less 3 + 4 for -5/11.
        assert_eq!(lift.margin(), Some(54));
        // Thirty bits over thirty bits: the residue of a rational near
        // Wang's bound, as random residues are.
        let wide = vec![
            (0u8, [0u16, 0u16], rug::Rational::from((1_000_000_007, 999_999_937))),
            (1, [0, 0], rug::Rational::from(1)),
        ];
        let mut lift = Lift::default();
        lift.feed(&image_of(&wide, q), q);
        assert!(lift.margin().is_some_and(|m| m < TAIL_MARGIN), "{:?}", lift.margin());
    }

    // ---- End to end: the envelope's rules by reconstruction.

    /// A two-loop sunrise (masses 5, 11, 13; another family than the other
    /// tests' for the kept boxes), with an auxiliary mass when `eta`.
    fn sunrise(eta: Option<Symbol>) -> crate::IntegralFamily {
        let gram = vec![vec![Atom::num(17)]];
        let line = |loops: &[i64], external: &[i64], mass: i64| {
            crate::Propagator::quadratic(loops, external, Atom::num(mass), &gram).unwrap()
        };
        let family = crate::IntegralFamily {
            name: "reconstruct_sunrise".into(),
            loops: vec!["k1".into(), "k2".into()],
            external: vec!["p".into()],
            external_gram: gram.clone(),
            propagators: vec![
                line(&[1, 0], &[0], 5),
                line(&[0, 1], &[0], 11),
                line(&[1, 1], &[-1], 13),
                line(&[1, 0], &[1], 0),
                line(&[0, 1], &[1], 0),
            ],
            physical_propagators: 3,
            epsilon: symbol!("reconstruct::eps"),
            dimension: 4,
        };
        match eta {
            Some(eta) => family.deform(eta, &crate::MassMode::Auto).unwrap().0,
            None => family,
        }
    }

    fn targets() -> Vec<crate::Integral> {
        [[3, 2, 1, 0, 0], [2, 2, 2, 0, 0], [2, 1, 1, -2, 0], [1, 2, 2, -1, -1]]
            .iter()
            .map(|p| crate::Integral(p.to_vec()))
            .collect()
    }

    struct Run {
        reduction: crate::Result<crate::reduction::Reduction>,
        stages: Vec<String>,
        descend: bool,
    }

    /// A symbolic-epsilon `per_sector` `masters` envelope call in `mode`
    /// (with `fault`); `cancel_at` cancels when a stage starts with it.
    fn run(family: &crate::IntegralFamily, mode: Mode, fault: Option<Fault>, cancel_at: Option<&'static str>) -> Run {
        let stages = Arc::new(Mutex::new(Vec::new()));
        let record = Arc::clone(&stages);
        let cancellation = crate::CancellationToken::default();
        let token = cancellation.clone();
        let context = crate::RunContext {
            progress: Some(Arc::new(move |event| {
                if let crate::Progress::Stage { name } = event
                    && name.starts_with("envelope")
                {
                    if cancel_at.is_some_and(|c| name.starts_with(c)) {
                        token.cancel();
                    }
                    record.lock().unwrap().push(name);
                }
            })),
            cancellation,
        };
        let backend = crate::RustRedBackend {
            envelope: Some(EnvelopeOptions {
                dots: 0,
                rank: 0,
                widenings: 2,
                max_equations: 3_000_000,
                masters: true,
                per_sector: true,
                ..Default::default()
            }),
            ..Default::default()
        };
        TEST_MODE.set(Some(mode));
        TEST_FAULT.set(fault);
        super::super::RULES.with_borrow_mut(Vec::clear);
        let reduction = backend.reduce(family, &targets(), &context);
        TEST_MODE.set(None);
        TEST_FAULT.set(None);
        let descend = super::super::RULES.with_borrow(|rules| rules.iter().all(|r| r.2));
        let stages = stages.lock().unwrap().clone();
        Run {
            reduction,
            stages,
            descend,
        }
    }

    fn reconstructed(stages: &[String]) -> bool {
        stages.iter().any(|s| s.contains("by F_p reconstruction in"))
    }

    fn declined(stages: &[String]) -> Option<&String> {
        stages.iter().find(|s| s.contains("by F_p reconstruction declined"))
    }

    /// Both reductions reduce every target onto the same masters with equal
    /// coefficients.
    fn assert_equal_values(exact: &crate::reduction::Reduction, other: &crate::reduction::Reduction) {
        for target in targets() {
            let a = exact.expand(&target).unwrap();
            let b = other.expand(&target).unwrap();
            assert_eq!(a.keys().collect::<Vec<_>>(), b.keys().collect::<Vec<_>>(), "{target:?}");
            for (leaf, c) in &a {
                assert!((c - &b[leaf]).together().cancel().is_zero(), "{target:?} -> {leaf:?}");
            }
        }
    }

    /// [`assert_equal_values`], and the reconstruction's conditions are among
    /// the exact replay's.
    fn assert_alike(exact: &crate::reduction::Reduction, other: &crate::reduction::Reduction) {
        assert_equal_values(exact, other);
        for condition in &other.nonzero_conditions {
            assert!(exact.nonzero_conditions.contains(condition), "{condition} not among {:?}", exact.nonzero_conditions);
        }
    }

    #[test]
    fn forced_reconstruction_reduces_like_the_exact_replay_in_one_and_two_parameters() {
        for eta in [None, Some(symbol!("reconstruct::eta"))] {
            let family = sunrise(eta);
            let exact = run(&family, Mode::Off, None, None);
            let forced = run(&family, Mode::Force, None, None);
            eprintln!("{:#?}", forced.stages);
            // A probe over one target: the first prime samples again.
            TEST_PROBE_TARGETS.set(Some(1));
            let partial = run(&family, Mode::Force, None, None);
            TEST_PROBE_TARGETS.set(None);
            // The probe discovers and forms for its own target; the others'
            // support follows once it is taken.
            assert!(partial.stages.iter().any(|s| s.contains("4 targets, the probe's 1 of them onto")), "{:?}", partial.stages);
            assert!(partial.stages.iter().any(|s| s.contains("over 1 of 4 targets (")), "{:?}", partial.stages);
            assert!(
                partial.stages.iter().any(|s| s.contains("F_p reconstruction support: 4 targets onto") && s.contains("for the other 3 targets")),
                "{:?}",
                partial.stages
            );
            assert!(reconstructed(&partial.stages) && partial.descend, "{:?}", partial.stages);
            assert_alike(exact.reduction.as_ref().unwrap(), partial.reduction.as_ref().unwrap());
            assert!(!reconstructed(&exact.stages) && declined(&exact.stages).is_none(), "{:?}", exact.stages);
            assert!(reconstructed(&forced.stages), "{:?}", forced.stages);
            let parameters = if eta.is_some() { "in 2 parameters" } else { "in 1 parameters" };
            assert!(forced.stages.iter().any(|s| s.contains(parameters)), "{:?}", forced.stages);
            assert!(exact.descend && forced.descend);
            assert_alike(&exact.reduction.unwrap(), &forced.reduction.unwrap());
        }
    }

    #[test]
    fn the_verification_alone_confirms_a_tail_of_lifts_with_bits_to_spare() {
        let family = sunrise(Some(symbol!("reconstruct::eta")));
        let exact = run(&family, Mode::Off, None, None).reduction.unwrap();
        // Every function is the tail: the verification confirms each lift
        // with bits to spare, the small ones after a single prime.
        TEST_TAIL_SHARE.set(Some(1.0));
        let tail = run(&family, Mode::Force, None, None);
        let wrong = run(&family, Mode::Force, Some(Fault::VerifyTail), None);
        TEST_TAIL_SHARE.set(None);
        let line = tail.stages.iter().find(|s| s.contains("by F_p reconstruction in")).unwrap_or_else(|| panic!("{:?}", tail.stages));
        let number_before = |text: &str| -> usize {
            let head = &line[..line.find(text).unwrap_or_else(|| panic!("{line}"))];
            head.rsplit(' ').find(|w| !w.is_empty()).unwrap().parse().unwrap()
        };
        let functions = number_before(" functions zero)");
        assert!(functions > 0 && number_before(" confirmed by the verification alone") == functions, "{line}");
        assert!(line.contains("functions by primes {1: "), "{line}");
        assert!(tail.descend);
        assert_alike(&exact, &tail.reduction.unwrap());
        assert!(line.contains(", 0 reopened by it;"), "{line}");
        // A wrong lift among them fails the verification, which reopens it:
        // another prime confirms the right one (Review E2b L6).
        assert!(declined(&wrong.stages).is_none(), "{:?}", wrong.stages);
        let lines: Vec<&String> = wrong.stages.iter().filter(|s| s.contains("by F_p reconstruction in")).collect();
        assert!(!lines.is_empty(), "{:?}", wrong.stages);
        for line in lines {
            assert!(line.contains(", 1 reopened by it;"), "{line}");
        }
        assert!(wrong.descend);
        assert_alike(&exact, &wrong.reduction.unwrap());
    }

    #[test]
    fn auto_leaves_a_small_box_to_the_exact_replay_silently() {
        let family = sunrise(None);
        let auto = run(&family, Mode::Auto, None, None);
        assert!(!reconstructed(&auto.stages) && declined(&auto.stages).is_none(), "{:?}", auto.stages);
        assert!(auto.reduction.is_ok());
    }

    #[test]
    fn a_failed_verification_degree_cap_or_missed_leaf_falls_back_to_the_exact_replay() {
        let family = sunrise(Some(symbol!("reconstruct::eta")));
        let exact = run(&family, Mode::Off, None, None).reduction.unwrap();
        for (fault, reason) in [
            (Fault::Verify, "verification: function"),
            (Fault::Degree, "Thiele lengths"),
            (Fault::Support, "a target reaches a leaf outside its support"),
            // Missed by the discovery and the primes (lenient): the
            // verification's replay reaches the leaf.
            (Fault::SupportLate, "verification: a target reaches a leaf outside its support"),
            // The independent check against the modular elimination (H1).
            (Fault::Modular, "the modular elimination: function"),
            // Nothing to reconstruct (Review E2b-r2 L4).
            (Fault::Zero, "every target is zero at the discovery points"),
        ] {
            EXACT_REPLAYS.set(0);
            let faulty = run(&family, Mode::Force, Some(fault), None);
            let line = declined(&faulty.stages).unwrap_or_else(|| panic!("{fault:?}: {:?}", faulty.stages));
            assert!(line.contains(reason) && line.contains("the exact replay forms"), "{line}");
            assert!(EXACT_REPLAYS.get() > 0);
            assert!(!reconstructed(&faulty.stages));
            assert!(faulty.descend);
            assert_alike(&exact, &faulty.reduction.unwrap());
        }
        // A leaf missed while the probe covers one target of four.
        TEST_PROBE_TARGETS.set(Some(1));
        let faulty = run(&family, Mode::Force, Some(Fault::Support), None);
        TEST_PROBE_TARGETS.set(None);
        let line = declined(&faulty.stages).unwrap_or_else(|| panic!("{:?}", faulty.stages));
        assert!(line.contains("a target reaches a leaf outside its support"), "{line}");
        assert_alike(&exact, &faulty.reduction.unwrap());
        // Every probed target zero declines before the others' discovery.
        TEST_PROBE_TARGETS.set(Some(1));
        let zero = run(&family, Mode::Force, Some(Fault::Zero), None);
        TEST_PROBE_TARGETS.set(None);
        let line = declined(&zero.stages).unwrap_or_else(|| panic!("{:?}", zero.stages));
        assert!(line.contains("every probed target is zero at the discovery points"), "{line}");
        assert!(!zero.stages.iter().any(|s| s.contains("F_p reconstruction support:")), "{:?}", zero.stages);
        assert_alike(&exact, &zero.reduction.unwrap());
    }

    /// Review E2b-r2 L4: the check against the modular elimination refuses
    /// a lift that differs at its point, one whose denominator vanishes
    /// there, a nonzero lift onto a leaf the expansion does not reach (zero
    /// at the point, so only that branch catches it) and an expansion
    /// reaching a leaf outside the support; it takes zero lifts onto leaves
    /// the expansion does not reach.
    #[test]
    fn the_modular_check_refuses_differing_vanishing_unreached_and_extra_leaves() {
        let point = [7u64, 0];
        // Terms of one parameter `x`: (exponent, coefficient).
        let lift = |numerator: &[(u16, i64)], denominator: &[(u16, i64)]| {
            let side = |terms: &[(u16, i64)]| terms.iter().map(|&(e, c)| ([e, 0], rug::Integer::from(c))).collect();
            Lifted {
                numerator: side(numerator),
                denominator: side(denominator),
            }
        };
        let constant = |c: i64| lift(&[(0, c)], &[(0, 1)]);
        // Target 0 reaches leaf 2 with 3 and leaf 3 with 5; with `extra`
        // also leaf 4.
        let check = |leaves: Vec<u32>, lifted: &[Lifted], extra: bool, perturb: bool| {
            let support = Support::with_leaves(vec![0], vec![leaves]);
            let expand = |_: &mut Accumulator, target: u32| {
                assert_eq!(target, 0);
                let mut out = vec![(2, 3), (3, 5)];
                if extra {
                    out.push((4, 1));
                }
                out
            };
            check_modular(8, &expand, &|c| format!("#{c}"), &support, lifted, point, 2, &|| Ok(()), perturb).unwrap()
        };
        assert_eq!(check(vec![2, 3], &[constant(3), constant(5)], false, false), Ok(2));
        // A zero lift onto a leaf the expansion does not reach is compared.
        let zero = lift(&[], &[(0, 1)]);
        assert_eq!(check(vec![2, 3, 4], &[constant(3), constant(5), zero], false, false), Ok(3));
        let refused = |result: std::result::Result<usize, String>, reason: &str| {
            let error = result.expect_err(reason);
            assert!(error.contains(reason), "{error}");
        };
        refused(check(vec![2, 3], &[constant(4), constant(5)], false, false), "function 0 (target #0, leaf #2) differs");
        refused(check(vec![2, 3], &[constant(3), constant(5)], false, true), "differs from the modular elimination");
        // 5/(x - 7) at x = 7.
        let pole = lift(&[(0, 5)], &[(1, 1), (0, -7)]);
        refused(check(vec![2, 3], &[constant(3), pole], false, false), "denominator of function 1 (target #0, leaf #3) vanishes");
        // x - 7 is zero at x = 7, but not zero.
        let vanishing = lift(&[(1, 1), (0, -7)], &[(0, 1)]);
        refused(
            check(vec![2, 3, 4], &[constant(3), constant(5), vanishing], false, false),
            "function 2 is a nonzero term of #0 onto #4, which the modular elimination does not reach",
        );
        refused(check(vec![2, 3], &[constant(3), constant(5)], true, false), "#0 reaches #4 at the modular point, outside its support");
    }

    /// An empty program: [`Sampler::run`] needs none.
    fn no_program() -> Program {
        Program {
            leads: Vec::new(),
            uses_start: vec![0],
            uses: Vec::new(),
            starts: vec![0],
            cols: Vec::new(),
            levels: Vec::new(),
            level_work: Vec::new(),
            position: Vec::new(),
            sources: Vec::new(),
            terms_start: vec![0],
            terms: Vec::new(),
            route_leads: Vec::new(),
            route_rows: Vec::new(),
            work: 0,
        }
    }

    /// Review E2b-r2 L6: the reconstruction's threads are helpers of the
    /// fit's shared bound (`with_helpers`): a call runs on at most its
    /// admitted workers, so that a sampler holds at most that many lane
    /// accumulators, returns every helper's thread, and runs on its
    /// caller's thread alone while other calls hold every thread of the
    /// bound; every item runs once either way.
    #[test]
    fn passes_run_on_the_admitted_workers_within_the_shared_helper_bound() {
        static COUNT: AtomicUsize = AtomicUsize::new(0);
        const CAP: usize = 64;
        super::super::HELPER_POOL.set(Some((&COUNT, CAP)));
        let active = AtomicUsize::new(0);
        let peak = AtomicUsize::new(0);
        let busy = || {
            let now = active.fetch_add(1, Atomic::AcqRel) + 1;
            peak.fetch_max(now, Atomic::AcqRel);
            let until = Instant::now() + Duration::from_micros(20);
            while Instant::now() < until {
                std::hint::spin_loop();
            }
            active.fetch_sub(1, Atomic::AcqRel);
        };
        for (held, admitted) in [(0, 3), (CAP, 3), (0, 1)] {
            COUNT.store(held, Atomic::Release);
            peak.store(0, Atomic::Release);
            let out = par_map(admitted, 3_000, &|| Ok(()), &|i| {
                busy();
                i
            })
            .unwrap();
            assert_eq!(out, (0..3_000).collect::<Vec<_>>());
            let alone = held == CAP || admitted == 1;
            let most = if alone { 1 } else { admitted };
            assert!((1..=most).contains(&peak.load(Atomic::Acquire)), "{held} held, {admitted} admitted");
            assert_eq!(COUNT.load(Atomic::Acquire), held, "every helper returns its thread");
            // A sampler asked for 16 threads on `admitted` workers.
            let (program, support) = (no_program(), Support::with_leaves(Vec::new(), Vec::new()));
            let helpers = AtomicUsize::new(0);
            let sampler = Sampler::<1> {
                program: &program,
                support: &support,
                seeds: &[],
                unknowns: 4,
                workers: admitted,
                n_params: 1,
                check: &|| Ok(()),
                accs: Mutex::new(Vec::new()),
                helpers: &helpers,
            };
            let ran = AtomicUsize::new(0);
            sampler.run(3_000, 16, &Flags::default(), &|_, _| {
                busy();
                ran.fetch_add(1, Atomic::Relaxed);
            });
            assert_eq!(ran.load(Atomic::Acquire), 3_000);
            let accs = sampler.accs.lock().unwrap().len();
            assert!((1..=most).contains(&accs), "{accs} accumulators on {admitted} admitted workers, {held} held");
            // As many helpers as are free start at once; one more may start
            // where a helper ends while work remains.
            let started = helpers.load(Atomic::Acquire);
            assert!(if alone { started == 0 } else { started >= admitted - 1 }, "{started} started, {held} held, {admitted} admitted");
            assert_eq!(COUNT.load(Atomic::Acquire), held);
        }
        COUNT.store(0, Atomic::Release);
        super::super::HELPER_POOL.set(None);
    }

    /// A sampler over no program on `admitted` workers checking `check`.
    fn bare_sampler<'a>(
        program: &'a Program,
        support: &'a Support,
        admitted: usize,
        check: &'a (dyn Fn() -> Result<()> + Sync),
        helpers: &'a AtomicUsize,
    ) -> Sampler<'a, 1> {
        Sampler::<1> {
            program,
            support,
            seeds: &[],
            unknowns: 4,
            workers: admitted,
            n_params: 1,
            check,
            accs: Mutex::new(Vec::new()),
            helpers,
        }
    }

    /// E6.2: a pass's steps run on one gang of threads. Every item of a step
    /// is done before any item of the next starts, a one-thread step runs on
    /// the leader alone, the helpers (of a private count) start once for all
    /// the steps, within the admitted workers, each holding at most one lane
    /// accumulator, and every helper returns its thread.
    #[test]
    fn a_passes_steps_run_in_order_on_one_gang_within_the_admitted_workers() {
        static COUNT: AtomicUsize = AtomicUsize::new(0);
        super::super::HELPER_POOL.set(Some((&COUNT, 64)));
        let items = [700usize, 3, 1_500, 1, 40, 2_000, 0, 900];
        let threads = [4usize, 1, 16, 1, 16, 16, 16, 3];
        let leader = std::thread::current().id();
        for admitted in [1usize, 2, 5] {
            let (program, support) = (no_program(), Support::with_leaves(Vec::new(), Vec::new()));
            let helpers = AtomicUsize::new(0);
            let sampler = bare_sampler(&program, &support, admitted, &|| Ok(()), &helpers);
            let done: Vec<AtomicUsize> = items.iter().map(|_| AtomicUsize::new(0)).collect();
            let early = AtomicUsize::new(0);
            let off_leader = AtomicUsize::new(0);
            let sum = AtomicUsize::new(0);
            let flags = Flags::default();
            let opened = sampler.steps(&items, &threads, &flags, &|_, s, i| {
                if s > 0 && done[s - 1].load(Atomic::Acquire) != items[s - 1] {
                    early.fetch_add(1, Atomic::Relaxed);
                }
                if threads[s] == 1 && std::thread::current().id() != leader {
                    off_leader.fetch_add(1, Atomic::Relaxed);
                }
                let until = Instant::now() + Duration::from_micros(5);
                while Instant::now() < until {
                    std::hint::spin_loop();
                }
                sum.fetch_add(s * 10_000 + i, Atomic::Relaxed);
                done[s].fetch_add(1, Atomic::AcqRel);
            });
            assert_eq!(opened.len(), items.len());
            let want: usize = items.iter().enumerate().map(|(s, &n)| (0..n).map(|i| s * 10_000 + i).sum::<usize>()).sum();
            assert_eq!(sum.load(Atomic::Acquire), want, "{admitted} admitted");
            for (s, d) in done.iter().enumerate() {
                assert_eq!(d.load(Atomic::Acquire), items[s], "step {s}, {admitted} admitted");
            }
            assert_eq!(early.load(Atomic::Acquire), 0, "an item started before the step before it was done");
            assert_eq!(off_leader.load(Atomic::Acquire), 0, "a one-thread step ran off the leader");
            // One gang: helpers started once for every step, within the
            // admitted workers (a scope per depth would start them per step).
            let started = helpers.load(Atomic::Acquire);
            assert!(started < admitted, "{started} helpers started on {admitted} admitted workers");
            let accs = sampler.accs.lock().unwrap().len();
            assert!((1..=admitted).contains(&accs), "{accs} accumulators on {admitted} admitted workers");
            assert_eq!(COUNT.load(Atomic::Acquire), 0, "every helper returned its thread");
        }
        super::super::HELPER_POOL.set(None);
    }

    /// E6.2: a cancellation between the gang's steps stops them: no later
    /// step runs, the error is the cancellation, and every helper returns.
    #[test]
    fn a_cancelled_gang_stops_its_steps_and_returns_its_helpers() {
        static COUNT: AtomicUsize = AtomicUsize::new(0);
        super::super::HELPER_POOL.set(Some((&COUNT, 64)));
        let items = [400usize, 400, 400, 400];
        let threads = [4usize, 4, 1, 4];
        let (program, support) = (no_program(), Support::with_leaves(Vec::new(), Vec::new()));
        let helpers = AtomicUsize::new(0);
        let checks = AtomicUsize::new(0);
        let check = || {
            // Cancelled from the second step's chunks on.
            if checks.fetch_add(1, Atomic::AcqRel) >= 70 { Err(crate::Error::Cancelled) } else { Ok(()) }
        };
        let sampler = bare_sampler(&program, &support, 4, &check, &helpers);
        let ran: Vec<AtomicUsize> = items.iter().map(|_| AtomicUsize::new(0)).collect();
        let flags = Flags::default();
        let opened = sampler.steps(&items, &threads, &flags, &|_, s, _| {
            ran[s].fetch_add(1, Atomic::Relaxed);
        });
        assert!(flags.stop.load(Atomic::Acquire));
        assert!(matches!(flags.error.lock().unwrap().take(), Some(crate::Error::Cancelled)));
        assert!(opened.len() < items.len(), "{} steps opened", opened.len());
        let last = opened.len() - 1;
        assert!(ran[last].load(Atomic::Acquire) < items[last]);
        for r in &ran[last + 1..] {
            assert_eq!(r.load(Atomic::Acquire), 0, "a step after the cancellation ran");
        }
        assert_eq!(COUNT.load(Atomic::Acquire), 0, "every helper returned its thread");
        super::super::HELPER_POOL.set(None);
    }

    /// E6.2: a panic in one of the gang's helpers, or in its leader, stops
    /// the steps and resumes in the caller with its payload, every helper
    /// returning its thread (nothing waits for the panicked thread's items).
    #[test]
    fn a_panic_in_the_gang_resumes_in_the_caller_with_every_helper_returned() {
        static COUNT: AtomicUsize = AtomicUsize::new(0);
        super::super::HELPER_POOL.set(Some((&COUNT, 64)));
        let items = [64usize, 5_000, 64];
        let threads = [4usize, 4, 4];
        for in_helper in [true, false] {
            let (program, support) = (no_program(), Support::with_leaves(Vec::new(), Vec::new()));
            let helpers = AtomicUsize::new(0);
            let sampler = bare_sampler(&program, &support, 4, &|| Ok(()), &helpers);
            let helper_took = AtomicBool::new(false);
            let leader_took = AtomicBool::new(false);
            let later = AtomicUsize::new(0);
            let flags = Flags::default();
            let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                sampler.steps(&items, &threads, &flags, &|_, s, i| {
                    let on_helper = std::thread::current().name().is_some_and(|n| n.starts_with("envelope-fp"));
                    if s == 2 {
                        later.fetch_add(1, Atomic::Relaxed);
                    }
                    if s != 1 {
                        return;
                    }
                    if on_helper {
                        helper_took.store(true, Atomic::Release);
                        if in_helper {
                            panic!("a helper's item {i} panics");
                        }
                    } else if !leader_took.swap(true, Atomic::AcqRel) {
                        // The leader's first item of this step (a helper may
                        // take item 0) waits, at most a minute, until a
                        // helper takes an item of this step.
                        let deadline = Instant::now() + Duration::from_secs(60);
                        while !helper_took.load(Atomic::Acquire) && Instant::now() < deadline {
                            std::thread::sleep(Duration::from_millis(1));
                        }
                        if !in_helper {
                            panic!("the leader's item panics");
                        }
                    }
                });
            }));
            assert!(helper_took.load(Atomic::Acquire), "no helper took an item");
            let payload = outcome.expect_err("the panic resumes in the caller");
            let message = payload
                .downcast_ref::<String>()
                .cloned()
                .or_else(|| payload.downcast_ref::<&str>().map(|s| s.to_string()))
                .unwrap_or_default();
            let want = if in_helper { "a helper's item" } else { "the leader's item panics" };
            assert!(message.contains(want), "{message}");
            assert_eq!(later.load(Atomic::Acquire), 0, "a step after the panic ran");
            assert_eq!(COUNT.load(Atomic::Acquire), 0, "every helper returned its thread");
        }
        super::super::HELPER_POOL.set(None);
    }

    /// E6.2: the passes on a gang of four workers, every depth a parallel
    /// step, give bit for bit the values of the passes on the calling thread
    /// alone (a digest of every pass's lanes), and the same rules.
    #[test]
    fn passes_on_a_gang_of_workers_are_bit_identical_to_the_passes_on_one_thread() {
        static COUNT: AtomicUsize = AtomicUsize::new(0);
        let family = sunrise(Some(symbol!("reconstruct::eta")));
        let exact = run(&family, Mode::Off, None, None).reduction.unwrap();
        let mut digests = Vec::new();
        for (workers, inline) in [(1usize, None), (4, Some(0u64)), (4, None)] {
            super::super::HELPER_POOL.set(Some((&COUNT, 8)));
            TEST_WORKERS.set(Some(workers));
            TEST_INLINE_WORK.set(inline);
            PASS_DIGEST.set(0);
            let forced = run(&family, Mode::Force, None, None);
            digests.push(PASS_DIGEST.get());
            TEST_WORKERS.set(None);
            TEST_INLINE_WORK.set(None);
            super::super::HELPER_POOL.set(None);
            assert!(reconstructed(&forced.stages), "{workers} workers: {:?}", forced.stages);
            assert!(forced.stages.iter().any(|s| s.contains(&format!("; {workers} workers"))), "{:?}", forced.stages);
            assert_alike(&exact, &forced.reduction.unwrap());
            assert_eq!(COUNT.load(Atomic::Acquire), 0, "every helper returned its thread");
        }
        assert_ne!(digests[0], 0);
        assert!(digests.iter().all(|d| *d == digests[0]), "{digests:?}");
    }

    /// A prime dividing a route row's denominator (`RoutePrime`) and a
    /// prime whose points all fail (`Unlucky`), both the second sampling
    /// prime, are skipped for the next one (Review E2b L5).
    #[test]
    fn a_prime_dividing_a_route_denominator_or_unlucky_is_skipped() {
        let family = sunrise(Some(symbol!("reconstruct::eta")));
        let exact = run(&family, Mode::Off, None, None).reduction.unwrap();
        for fault in [Fault::RoutePrime, Fault::Unlucky] {
            let skipped = run(&family, Mode::Force, Some(fault), None);
            assert!(declined(&skipped.stages).is_none(), "{fault:?}: {:?}", skipped.stages);
            let lines: Vec<&String> = skipped.stages.iter().filter(|s| s.contains("by F_p reconstruction in")).collect();
            assert!(!lines.is_empty(), "{fault:?}: {:?}", skipped.stages);
            for line in lines {
                assert!(line.contains("; 1 primes skipped)"), "{fault:?}: {line}");
            }
            assert!(skipped.descend);
            assert_alike(&exact, &skipped.reduction.unwrap());
        }
    }

    /// When the exact replay would not fit, a declined reconstruction
    /// declines the box and never falls back to it (Review E2b H2): the
    /// closure then reduces the targets. A reconstruction that succeeds
    /// still gives the rules.
    #[test]
    fn a_reconstruction_declined_where_the_exact_replay_would_not_fit_declines_the_box() {
        let family = sunrise(Some(symbol!("reconstruct::eta")));
        let exact = run(&family, Mode::Off, None, None).reduction.unwrap();
        TEST_MEMORY_FORCED.set(true);
        for (fault, reason) in [(Fault::Degree, "Thiele lengths"), (Fault::Held, "beyond the memory ceiling")] {
            EXACT_REPLAYS.set(0);
            let forced = run(&family, Mode::Force, Some(fault), None);
            let line = declined(&forced.stages).unwrap_or_else(|| panic!("{fault:?}: {:?}", forced.stages));
            assert!(
                line.contains(reason) && line.contains("the exact replay would not fit") && line.contains("so the box declines"),
                "{line}"
            );
            assert_eq!(EXACT_REPLAYS.get(), 0, "{:?}", forced.stages);
            assert!(!reconstructed(&forced.stages));
            assert_equal_values(&exact, &forced.reduction.unwrap());
        }
        EXACT_REPLAYS.set(0);
        let taken = run(&family, Mode::Force, None, None);
        TEST_MEMORY_FORCED.set(false);
        assert!(reconstructed(&taken.stages), "{:?}", taken.stages);
        assert!(taken.stages.iter().any(|s| s.contains("(it would not fit)")), "{:?}", taken.stages);
        assert_eq!(EXACT_REPLAYS.get(), 0);
        assert_alike(&exact, &taken.reduction.unwrap());
    }

    /// The limits of `auto` (Review E2b M1): the exact replay's time and
    /// its downstream replays up to the speculative cap, also beyond the cap
    /// (Review E2b-r2 M1), or the forced cap when the exact replay would not
    /// fit; passes priced at the structural workers (Review E2b-r2 L3).
    #[test]
    fn the_cost_model_limits_by_the_exact_replay_its_downstream_replays_and_memory() {
        let cores = 16.0 * EFFICIENCY;
        let small = Cost::new(16, 16, 10_000_000, 1_000_000, 1_000_000_000, 28_000_000_000);
        assert!((small.exact_build - (1e7 * EXACT_CPU_PER_WORK / cores + 1e6 * INSERT_PER_TERM)).abs() < 1e-9);
        assert!(!small.memory_forced);
        let saved = |leaves: f64| REPLAYS * REPLAY_PER_TERM_LEAF * (1e6 * leaves - 1e4);
        assert!((small.limit(1, 1e4) - (small.exact_build + saved(1.0))).abs() < 1e-9);
        assert!(small.exact_build + saved(10.0) < SPECULATIVE_SECS);
        assert!((small.limit(10, 1e4) - (small.exact_build + saved(10.0))).abs() < 1e-6);
        assert!(small.limit_reason(10, 1e4).contains("the exact replay's and its downstream replays'"));
        assert!((small.limit(100_000, 1e4) - (small.exact_build + SPECULATIVE_SECS)).abs() < 1e-9);
        assert!(small.limit_reason(100_000, 1e4).contains("the cap for its downstream savings"));
        // More slots than structural terms onto the leaves save nothing.
        assert_eq!(small.limit(1, 1e9), small.exact_build);
        assert!(small.limit_reason(1, 1e9).ends_with("the exact replay's"));
        // An exact replay beyond the cap still has its downstream savings
        // counted, up to the cap (Review E2b-r2 M1).
        let large = Cost::new(16, 16, 1_000_000_000, 1_000_000, 1_000_000_000, 28_000_000_000);
        assert!(large.exact_build > SPECULATIVE_SECS);
        assert!((large.limit(100_000, 1e4) - (large.exact_build + SPECULATIVE_SECS)).abs() < 1e-9);
        assert!((large.limit(1, 1e4) - (large.exact_build + saved(1.0))).abs() < 1e-9);
        assert!(large.limit_reason(100_000, 1e4).contains("the cap for its downstream savings"));
        assert_eq!(large.limit(1, 1e9), large.exact_build);
        // Beyond 85% of the ceiling the exact replay would not fit.
        let forced = Cost::new(16, 16, 10_000_000, 40_000_000, 1_000_000_000, 28_000_000_000);
        assert!(forced.memory_forced);
        assert_eq!(forced.limit(1, 1.0), FORCED_SECS);
        assert!(forced.limit_reason(1, 1.0).contains("would not fit"));
        // A pass, and the points priced: two primes' grids and the
        // verification's.
        let pass = (1e9 * FORM_CPU_PER_ENTRY + 1e8 * EXPAND_CPU_PER_ENTRY) / cores + 100.0 * PASS_PER_DEPTH;
        assert!((small.pass(1e9, 1e8, 100) - pass).abs() < 1e-9);
        // Passes on fewer structural workers cost more; the exact replay
        // keeps the fit's.
        let narrow = Cost::new(16, 4, 10_000_000, 1_000_000, 1_000_000_000, 28_000_000_000);
        assert_eq!(narrow.exact_build, small.exact_build);
        let pass4 = (1e9 * FORM_CPU_PER_ENTRY + 1e8 * EXPAND_CPU_PER_ENTRY) / (4.0 * EFFICIENCY) + 100.0 * PASS_PER_DEPTH;
        assert!((narrow.pass(1e9, 1e8, 100) - pass4).abs() < 1e-9);
        // The structural workers: what fits beside the fixed bytes, at least
        // one, at most the fit's.
        assert_eq!(structural_workers(16, 100, 10, 1_000), 16);
        assert_eq!(structural_workers(16, 100, 100, 1_000), 9);
        assert_eq!(structural_workers(16, 2_000, 100, 1_000), 1);
        assert_eq!(points_for([10, 4], false), 2 * 12 * 5 + 2 * LANES);
        assert_eq!(points_for([4, 10], false), 2 * 12 * 5 + 2 * LANES);
        assert_eq!(points_for([10, 1], true), 2 * 12 + 2 * LANES);
    }

    /// A target without a nonzero coefficient is the rule `target = 0`; a
    /// term that does not descend declines the rules (Review E2b L5).
    #[test]
    fn rules_of_writes_a_zero_target_and_refuses_a_rule_that_does_not_descend() {
        let variables = Arc::new(vec![symbolica::poly::PolyVariable::Symbol(symbol!("reconstruct_rules_test::x"))]);
        let c = |text: &str| -> Coefficient {
            Atom::parse(text, "reconstruct_rules_test", Default::default())
                .unwrap()
                .try_to_rational_polynomial(&Q, &Z, Some(variables.clone()))
                .unwrap()
        };
        let one = c("1");
        let two = c("2/(x + 1)");
        // Target 3 onto leaves 5 and 7 (zero), target 4 onto leaf 6 (zero).
        let support = Support::with_leaves(vec![3, 4], vec![vec![5, 7], vec![6]]);
        let coefficients = vec![Some(two.clone()), None, None];
        let guards_of: HashMap<&CoefficientPolynomial, Vec<u32>> = [(&two.denominator, vec![9])].into_iter().collect();
        let (pivots, terms, zero) = rules_of(&support, &coefficients, &one, &guards_of, &|_, _| Ok(())).unwrap();
        assert_eq!((pivots.len(), terms, zero), (2, 1, 2));
        assert_eq!(pivots[&3].0, vec![(3, one.clone()), (5, -two.clone())]);
        assert_eq!(pivots[&3].1, vec![9]);
        assert_eq!(pivots[&4].0, vec![(4, one.clone())]);
        assert!(pivots[&4].1.is_empty());
        let descends = |target: u32, leaf: u32| {
            if leaf == 5 { Err(format!("the rule of {target} does not descend to {leaf}")) } else { Ok(()) }
        };
        let reason = rules_of(&support, &coefficients, &one, &guards_of, &descends).unwrap_err();
        assert_eq!(reason, "the rule of 3 does not descend to 5");
    }

    #[test]
    fn a_cancelled_reconstruction_stops_with_the_cancellation() {
        let family = sunrise(None);
        for at in ["envelope: reconstructing target rules", "envelope: F_p reconstruction probe"] {
            let cancelled = run(&family, Mode::Force, None, Some(at));
            assert!(matches!(cancelled.reduction, Err(crate::Error::Cancelled)), "{at}: {:?}", cancelled.stages);
            assert!(!reconstructed(&cancelled.stages));
        }
    }
}
